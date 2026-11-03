#!/usr/bin/env python3
"""
Build the tier-T2 deconvolution reference (Amendment 9).
Same gene rows, in the same order, as data/processed/reference/genes.tsv,
so data/processed/shared_genes.tsv (ref_rows) remains valid.
Run from the repository root:  python python/46_build_reference_t2.py
"""
import gzip, os, shutil, sys
import anndata as ad, h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.io import mmwrite

PATH   = "data/raw/HSCA_extended.h5ad"
OLDGEN = "data/processed/reference/genes.tsv"
OUTDIR = "data/processed/reference_t2"
CAP, SEED, CUT = 1500, 42, 0.20
CHEM_KEEP   = ["10X 3' v2", "10X 3' v3"]
DATASET_OUT = ["Ganier_Lynch_2024_2", "Cheng_Cho_2018_2"]
SAMPLING_OUT = "blister|micrograft|microdissection"

GROUPS = {
  "T/NK lymphocyte": [(4, ["CD4+ T cell", "Reg. T cell", "CD8+ T cell", "GD-T cell", "Prolif. T cell"]), (3, ["NK"])],
  "Myeloid":         [(3, ["Mph", "Monocyte"]), (4, ["cDC", "Mature DC", "Prolif. DC"])],
  "Langerhans cell": [(4, ["LC"])],
  "Mast cell":       [(3, ["Mast cell"])],
  "B lineage":       [(3, ["B cell"])],
  "Interfollicular Epidermis": [(2, ["Interfollicular Epidermis"])],
  "Fibroblast":      [(2, ["Fibroblast"])],
  "Vascular EC":     [(2, ["Vascular EC"])],
  "Lymphatic EC":    [(2, ["Lymphatic EC"])],
  "Muscle":          [(2, ["Muscle"])],
  "Pilosebaceous Unit":  [(2, ["Pilosebaceous Unit"])],
  "Eccrine sweat Gland": [(2, ["Eccrine sweat Gland"])],
  "Melanocyte":      [(2, ["Melanocyte"])],
  "Schwann cell":    [(2, ["Schwann cell"])],
}
IMMUNE = ["T/NK lymphocyte", "Myeloid", "Langerhans cell", "Mast cell", "B lineage"]

os.makedirs(OUTDIR, exist_ok=True)
pd.set_option("display.width", 200)
rng = np.random.default_rng(SEED)

# ---------------------------------------------------------------- metadata
print("reading metadata ...")
a, obs = None, None
a   = ad.read_h5ad(PATH, backed="r")
obs = a.obs
core  = obs["Core"].astype(str).eq("Yes").values
donor = obs["subject_ID"].astype(str).values
dset  = obs["Dataset"].astype(str).values
chem  = obs["single_cell_platform_specific"].astype(str).values
samp  = obs["tissue_sampling_type"].astype(str).values
lab = {k: obs[f"inherited_celltype_lvl_{k}_extended"].astype(str).values for k in (2, 3, 4)}
unc = {k: pd.to_numeric(obs[f"inherited_celltype_lvl_{k}_transfer_uncert"],
                        errors="coerce").values for k in (2, 3, 4)}
def passes(k): return core | (~np.isnan(unc[k]) & (unc[k] <= CUT))

# tier T2 cell filter
t2 = (np.isin(chem, CHEM_KEEP)
      & ~np.isin(dset, DATASET_OUT)
      & ~pd.Series(samp).str.contains(SAMPLING_OUT, case=False).values)
print("cells passing T2 filters: {:,} of {:,}".format(int(t2.sum()), len(obs)))

# exclusive group assignment, labels checked
grp = np.full(len(obs), "", dtype=object)
for g, parts in GROUPS.items():
    m = np.zeros(len(obs), bool)
    for k, labels in parts:
        absent = [l for l in labels if l not in set(lab[k])]
        if absent: sys.exit(f"label(s) not found for {g}: {absent}")
        m |= np.isin(lab[k], labels) & passes(k)
    if (m & (grp != "")).any(): sys.exit(f"overlap detected for {g}")
    grp[m] = g

def allocate(idx, cap):
    if len(idx) <= cap: return np.asarray(idx)
    buckets = {}
    for i in idx: buckets.setdefault(donor[i], []).append(i)
    keys = sorted(buckets); quota = max(1, cap // len(keys))
    chosen, spare = [], []
    for k in keys:
        v = np.asarray(buckets[k]); rng.shuffle(v)
        chosen.extend(v[:quota].tolist()); spare.extend(v[quota:].tolist())
    if len(chosen) < cap and spare:
        spare = np.asarray(spare); rng.shuffle(spare)
        chosen.extend(spare[:cap - len(chosen)].tolist())
    return np.asarray(sorted(chosen[:cap]))

plan, rows = [], []
for g in GROUPS:
    idx = np.flatnonzero((grp == g) & t2)
    sel = allocate(idx, CAP)
    plan.append(dict(group=g, compartment="immune" if g in IMMUNE else "structural",
                     available=len(idx), sampled=len(sel),
                     donors=len(set(donor[sel])), datasets=len(set(dset[sel]))))
    rows.append(sel)
plan = pd.DataFrame(plan); print(); print(plan.to_string(index=False))
bad = plan[(plan.donors < 5) | (plan.sampled < 100)]
if len(bad): sys.exit("rule of Amendment 9 violated:\n" + bad.to_string())

keep = np.concatenate(rows)
group_of = np.concatenate([[g] * len(r) for g, r in zip(GROUPS, rows)])
order = np.argsort(keep); keep, group_of = keep[order], group_of[order]
assert len(keep) == len(set(keep)), "a cell was selected twice"

# ------------------------------------------------------- gene rows (fixed)
old = pd.read_csv(OLDGEN, sep="\t", dtype=str)
gidx = pd.Index(a.var.index.astype(str)).get_indexer(old["symbol"])
if (gidx < 0).any(): sys.exit("some old reference genes are absent from the atlas")
print("\ngene rows matched to the old reference: {:,}".format(len(gidx)))

# ------------------------------------------------------------- count layer
print("reading counts for {:,} cells ...".format(len(keep)))
f = h5py.File(PATH, "r"); g = f["layers/counts"]
if "csr" not in str(g.attrs.get("encoding-type", "")): sys.exit("counts layer is not CSR")
shape = tuple(int(x) for x in g.attrs["shape"])
indptr = g["indptr"][:]; dds, ids = g["data"], g["indices"]
dch, ich, lens = [], [], []
for j, r in enumerate(keep):
    s, e = int(indptr[r]), int(indptr[r + 1])
    dch.append(dds[s:e]); ich.append(ids[s:e]); lens.append(e - s)
    if (j + 1) % 5000 == 0: print("   {:,} / {:,}".format(j + 1, len(keep)), flush=True)
f.close()
M = sp.csr_matrix((np.concatenate(dch), np.concatenate(ich),
                   np.concatenate([[0], np.cumsum(lens)])), shape=(len(keep), shape[1]))
M = M[:, gidx]
nonint = np.abs(M.data - np.round(M.data)).max() if M.nnz else 0
print("matrix {} x {}   nonzeros {:,}   max non-integer part {:.3g}".format(
      M.shape[0], M.shape[1], M.nnz, nonint))

# ------------------------------------------------------------------- write
meta = pd.DataFrame({
    "cell": obs.index.values[keep], "group": group_of,
    "compartment": np.where(np.isin(group_of, IMMUNE), "immune", "structural"),
    "donor": donor[keep], "core": np.where(core[keep], "core", "projected"),
    "dataset": dset[keep], "chemistry": chem[keep], "sampling": samp[keep],
    "sex": obs["sex"].astype(str).values[keep],
    "age_years": obs["age_years"].astype(str).values[keep],
    "region": obs["anatomical_region_level1"].astype(str).values[keep],
})
tmp = os.path.join(OUTDIR, "matrix.mtx")
print("\nwriting genes x cells matrix ...")
mmwrite(tmp, M.T.tocoo())
with open(tmp, "rb") as fi, gzip.open(tmp + ".gz", "wb", compresslevel=6) as fo:
    shutil.copyfileobj(fi, fo, 1 << 20)
os.remove(tmp)
old.to_csv(os.path.join(OUTDIR, "genes.tsv"), sep="\t", index=False)
meta.to_csv(os.path.join(OUTDIR, "cell_metadata.csv"), index=False)
plan.to_csv("results/tables/reference_t2_composition.csv", index=False)
print("\nchemistry in the reference:"); print(meta["chemistry"].value_counts())
print("\nsampling in the reference:");  print(meta["sampling"].value_counts())
print("\ndone: reference T2 written to", OUTDIR)
