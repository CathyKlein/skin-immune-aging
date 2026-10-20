#!/usr/bin/env python3
"""
Build the deconvolution reference from the HSCA extended atlas.

Reads the raw counts layer by direct HDF5 row access so that the 8.6 GB
matrix is never loaded whole. Writes plain text for R: MatrixMarket counts
plus tab-delimited gene, cell and metadata tables. Plain text is used in
preference to cross-language object formats.

Decisions implemented here are fixed in Amendment 3 of the analysis protocol.

Run from the repository root:
    python python/07_build_reference.py
"""
import gzip, os, shutil, sys
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmwrite

PATH   = "data/raw/HSCA_extended.h5ad"
OUTDIR = "data/processed/reference"
CAP    = 1500          # cells per group, allocated across donors
SEED   = 42
CUT    = 0.20          # label-transfer uncertainty, the atlas authors' own cut-off

SEX_GENES = ["XIST","TSIX","RPS4Y1","RPS4Y2","DDX3Y","UTY","USP9Y",
             "KDM5D","EIF1AY","NLGN4Y","ZFY","TXLNGY"]

# group -> (hierarchy level the group is defined at, member labels at that level)
IMMUNE = {
    "CD4+ T cell"     : (4, ["CD4+ T cell", "Reg. T cell"]),
    "CD8+ T cell"     : (4, ["CD8+ T cell"]),
    "Other T cell"    : (4, ["GD-T cell", "Prolif. T cell"]),
    "cDC"             : (4, ["cDC", "Mature DC", "Prolif. DC"]),
    "Langerhans cell" : (4, ["LC"]),
    "Macrophage"      : (3, ["Mph"]),
    "Mast cell"       : (3, ["Mast cell"]),
    "NK cell"         : (3, ["NK"]),
    "Monocyte"        : (3, ["Monocyte"]),
    "B lineage"       : (3, ["B cell"]),
}
STRUCTURAL = {
    "Interfollicular Epidermis": ["Interfollicular Epidermis"],
    "Fibroblast"               : ["Fibroblast"],
    "Vascular EC"              : ["Vascular EC"],
    "Muscle"                   : ["Muscle"],
    "Pilosebaceous Unit"       : ["Pilosebaceous Unit"],
    "Eccrine sweat Gland"      : ["Eccrine sweat Gland"],
    "Melanocyte"               : ["Melanocyte"],
    "Lymphatic EC"             : ["Lymphatic EC"],
    "Neural"                   : ["Neuron", "Neural progenitor", "Schwann cell"],
}

os.makedirs(OUTDIR, exist_ok=True)
pd.set_option("display.width", 200)
rng = np.random.default_rng(SEED)

# ------------------------------------------------------------------ metadata
print("reading metadata ...")
a   = ad.read_h5ad(PATH, backed="r")
obs = a.obs.copy()
var = a.var.copy()
n   = len(obs)
core = obs["Core"].astype(str).values == "Yes"
donor = obs["subject_ID"].astype(str).values

lab = {k: obs["inherited_celltype_lvl_{}_extended".format(k)].astype(str).values
       for k in (2, 3, 4)}
unc = {k: pd.to_numeric(obs["inherited_celltype_lvl_{}_transfer_uncert".format(k)],
                        errors="coerce").values
       for k in (2, 3, 4)}
print("cells {:,}   genes {:,}   donors {:,}".format(n, a.shape[1], len(set(donor))))

# ------------------------------------------------------------- group assembly
def passes(level):
    u = unc[level]
    return core | (~np.isnan(u) & (u <= CUT))

def allocate(idx, cap):
    """sample up to cap cells, spread as evenly as possible across donors"""
    if len(idx) <= cap:
        return np.asarray(idx)
    buckets = {}
    for i in idx:
        buckets.setdefault(donor[i], []).append(i)
    keys = sorted(buckets)
    quota = max(1, cap // len(keys))
    chosen, spare = [], []
    for k in keys:
        v = np.asarray(buckets[k]); rng.shuffle(v)
        chosen.extend(v[:quota].tolist()); spare.extend(v[quota:].tolist())
    if len(chosen) < cap and spare:
        spare = np.asarray(spare); rng.shuffle(spare)
        chosen.extend(spare[:cap - len(chosen)].tolist())
    return np.asarray(sorted(chosen[:cap]))

plan, rows = [], []
missing = []
for grp, (lv, members) in IMMUNE.items():
    found = [m for m in members if m in set(lab[lv])]
    if len(found) != len(members):
        missing.append((grp, [m for m in members if m not in found]))
    m = np.isin(lab[lv], members) & passes(lv)
    idx = np.flatnonzero(m)
    sel = allocate(idx, CAP)
    plan.append(dict(group=grp, compartment="immune", level=lv,
                     available=len(idx), sampled=len(sel),
                     donors=len(set(donor[sel]))))
    rows.append(sel)

for grp, members in STRUCTURAL.items():
    found = [m for m in members if m in set(lab[2])]
    if len(found) != len(members):
        missing.append((grp, [m for m in members if m not in found]))
    m = np.isin(lab[2], members) & passes(2)
    idx = np.flatnonzero(m)
    sel = allocate(idx, CAP)
    plan.append(dict(group=grp, compartment="structural", level=2,
                     available=len(idx), sampled=len(sel),
                     donors=len(set(donor[sel]))))
    rows.append(sel)

if missing:
    print()
    print("!! labels not found - fix the map before trusting this reference:")
    for g, ms in missing:
        print("   {}: {}".format(g, ms))
    sys.exit(1)

plan = pd.DataFrame(plan)
print()
print(plan.to_string(index=False))
print()
print("total cells sampled: {:,}".format(int(plan['sampled'].sum())))

keep = np.concatenate(rows)
group_of = np.concatenate([[p] * len(r) for p, r in
                           zip(plan["group"].tolist(), rows)])
order = np.argsort(keep)
keep, group_of = keep[order], group_of[order]

# ---------------------------------------------------------------- count layer
print()
print("reading counts for {:,} cells ...".format(len(keep)))
f = h5py.File(PATH, "r")
g = f["layers/counts"]
enc = str(g.attrs.get("encoding-type", ""))
shape = tuple(int(x) for x in g.attrs["shape"])
if "csr" not in enc:
    sys.exit("counts layer is '{}', not CSR - tell Claude before going further".format(enc))

indptr = g["indptr"][:]
dds, ids = g["data"], g["indices"]
dchunks, ichunks, lens = [], [], []
for j, r in enumerate(keep):
    s, e = int(indptr[r]), int(indptr[r + 1])
    dchunks.append(dds[s:e]); ichunks.append(ids[s:e]); lens.append(e - s)
    if (j + 1) % 5000 == 0:
        print("   {:,} / {:,}".format(j + 1, len(keep)), flush=True)

M = sp.csr_matrix((np.concatenate(dchunks),
                   np.concatenate(ichunks),
                   np.concatenate([[0], np.cumsum(lens)])),
                  shape=(len(keep), shape[1]))
f.close()
print("matrix {} x {}   nonzeros {:,}".format(M.shape[0], M.shape[1], M.nnz))

# ------------------------------------------------------------------- genes
genes = pd.DataFrame({"symbol": var.index.astype(str),
                      "gene_id": var["gene_id"].astype(str)
                                 if "gene_id" in var.columns else ""})
is_sex = genes["symbol"].isin(SEX_GENES).values
print("sex-linked genes removed: {} of {}".format(int(is_sex.sum()), len(SEX_GENES)))

totals = np.asarray(M.sum(axis=0)).ravel()
keepg = (~is_sex) & (totals > 0)
print("genes with zero counts dropped: {:,}".format(int(((totals == 0) & ~is_sex).sum())))
M = M[:, keepg]
genes = genes.loc[keepg].reset_index(drop=True)
print("genes retained: {:,}".format(M.shape[1]))

# ------------------------------------------------------------------- write
meta = pd.DataFrame({
    "cell"       : obs.index.values[keep],
    "group"      : group_of,
    "compartment": np.where(pd.Series(group_of).isin(IMMUNE.keys()), "immune", "structural"),
    "donor"      : donor[keep],
    "core"       : np.where(core[keep], "core", "projected"),
    "dataset"    : obs["Dataset"].astype(str).values[keep],
    "sex"        : obs["sex"].astype(str).values[keep],
    "age_years"  : obs["age_years"].astype(str).values[keep],
    "region"     : obs["anatomical_region_level2"].astype(str).values[keep]
                   if "anatomical_region_level2" in obs.columns else "",
})

tmp = os.path.join(OUTDIR, "matrix.mtx")
print()
print("writing genes x cells matrix ...")
mmwrite(tmp, M.T.tocoo())
with open(tmp, "rb") as fi, gzip.open(tmp + ".gz", "wb", compresslevel=6) as fo:
    shutil.copyfileobj(fi, fo, 1 << 20)
os.remove(tmp)

genes.to_csv(os.path.join(OUTDIR, "genes.tsv"), sep="\t", index=False)
meta.to_csv(os.path.join(OUTDIR, "cell_metadata.csv"), index=False)
plan.to_csv("results/tables/reference_composition.csv", index=False)

print()
for fn in ["matrix.mtx.gz", "genes.tsv", "cell_metadata.csv"]:
    p = os.path.join(OUTDIR, fn)
    print("{:<22} {:>10.1f} MB".format(fn, os.path.getsize(p) / 1e6))
print()
print("reference built with seed {} and threshold {}".format(SEED, CUT))
