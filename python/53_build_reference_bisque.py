#!/usr/bin/env python3
"""
Amendment 10: Bisque reference (T2 filters + full-thickness rule, 14 groups,
no cap) and marker genes (Amendment 5 rule, check genes held out).
Reads the atlas in contiguous blocks; never loads the full matrix.
Run from the repository root: python python/53_build_reference_bisque.py
"""
import gzip, os, shutil, sys
import anndata as ad, h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.io import mmwrite

PATH, OUT = "data/raw/HSCA_extended.h5ad", "data/processed/bisque"
CUT, DETECT, TOPN, BLOCK = 0.20, 0.25, 50, 2000
SEX = ["XIST","TSIX","RPS4Y1","RPS4Y2","DDX3Y","UTY","USP9Y","KDM5D","EIF1AY","NLGN4Y","ZFY","TXLNGY"]
DISSOC = ["FOS","FOSB","JUN","JUNB","JUND","EGR1","ATF3","IER2","IER3","HSPA1A","HSPA1B","HSPA8",
          "HSPB1","DNAJB1","DUSP1","ZFP36","NR4A1","KLF2","KLF4","KLF6","SOCS3","PPP1R15A"]
HELDOUT = ["TPSAB1","CPA3","CD68","CD163","CD207","CD1A","CD3E","CD2","NKG7","MS4A1","CD79A"]
GROUPS = {
  "T/NK lymphocyte": [(4, ["CD4+ T cell", "Reg. T cell", "CD8+ T cell", "GD-T cell", "Prolif. T cell"]), (3, ["NK"])],
  "Myeloid":         [(3, ["Mph", "Monocyte"]), (4, ["cDC", "Mature DC", "Prolif. DC"])],
  "Langerhans cell": [(4, ["LC"])], "Mast cell": [(3, ["Mast cell"])], "B lineage": [(3, ["B cell"])],
  "Interfollicular Epidermis": [(2, ["Interfollicular Epidermis"])], "Fibroblast": [(2, ["Fibroblast"])],
  "Vascular EC": [(2, ["Vascular EC"])], "Lymphatic EC": [(2, ["Lymphatic EC"])], "Muscle": [(2, ["Muscle"])],
  "Pilosebaceous Unit": [(2, ["Pilosebaceous Unit"])], "Eccrine sweat Gland": [(2, ["Eccrine sweat Gland"])],
  "Melanocyte": [(2, ["Melanocyte"])], "Schwann cell": [(2, ["Schwann cell"])],
}
os.makedirs(OUT, exist_ok=True)

# ------------------------------------------------------------ cell selection
a = ad.read_h5ad(PATH, backed="r"); obs = a.obs; nvar = a.shape[1]
core  = obs["Core"].astype(str).eq("Yes").values
donor = obs["subject_ID"].astype(str).values
dset  = obs["Dataset"].astype(str).values
chem  = obs["single_cell_platform_specific"].astype(str).values
samp  = obs["tissue_sampling_type"].astype(str).values
lvl1  = obs["inherited_celltype_lvl_1_extended"].astype(str).values
lab = {k: obs[f"inherited_celltype_lvl_{k}_extended"].astype(str).values for k in (2, 3, 4)}
unc = {k: pd.to_numeric(obs[f"inherited_celltype_lvl_{k}_transfer_uncert"], errors="coerce").values for k in (2, 3, 4)}
def passes(k): return core | (~np.isnan(unc[k]) & (unc[k] <= CUT))

t2 = (np.isin(chem, ["10X 3' v2", "10X 3' v3"])
      & ~np.isin(dset, ["Ganier_Lynch_2024_2", "Cheng_Cho_2018_2"])
      & ~pd.Series(samp).str.contains("blister|micrograft|microdissection", case=False).values)
comp = pd.crosstab(dset[t2], lvl1[t2], normalize="index") * 100
keep_ds = comp.index[(comp["Cutaneous Epithelial"] >= 10) & (comp["Stroma"] >= 10)]
print("datasets excluded by the full-thickness rule:", sorted(set(comp.index) - set(keep_ds)))

grp = np.full(len(obs), "", dtype=object)
for g, parts in GROUPS.items():
    m = np.zeros(len(obs), bool)
    for k, labels in parts:
        absent = [l for l in labels if l not in set(lab[k])]
        if absent: sys.exit(f"label(s) not found for {g}: {absent}")
        m |= np.isin(lab[k], labels) & passes(k)
    if (m & (grp != "")).any(): sys.exit(f"overlap detected for {g}")
    grp[m] = g
keep = np.flatnonzero(t2 & np.isin(dset, keep_ds) & (grp != ""))
groups = list(GROUPS); gcode = np.array([groups.index(g) for g in grp[keep]])
print("cells: {:,}   donors: {}".format(len(keep), len(set(donor[keep]))))

# ------------------------------------------------- gene map (as in R/13)
shared = pd.read_csv("data/processed/shared_genes.tsv", sep="\t", dtype=str)
old    = pd.read_csv("data/processed/reference/genes.tsv", sep="\t", dtype=str)
gidx = pd.Index(a.var.index.astype(str)).get_indexer(old["symbol"])
if (gidx < 0).any(): sys.exit("old reference genes absent from the atlas")
r_, c_ = [], []
for k, rr in enumerate(shared["ref_rows"]):
    for r in rr.split(","): r_.append(gidx[int(r)]); c_.append(k)
assert len(set(r_)) == len(r_), "an atlas column is used twice"
A = sp.csr_matrix((np.ones(len(r_)), (r_, c_)), shape=(nvar, len(shared)))

f = h5py.File(PATH, "r"); hg = f["layers/counts"]
if "csr" not in str(hg.attrs.get("encoding-type", "")): sys.exit("counts layer is not CSR")
indptr = hg["indptr"][:]; D, I = hg["data"], hg["indices"]
def blocks():
    n = len(obs)
    for r0 in range(0, n, BLOCK):
        r1 = min(n, r0 + BLOCK)
        rows = keep[(keep >= r0) & (keep < r1)]
        if len(rows) == 0: continue
        s, e = int(indptr[r0]), int(indptr[r1])
        blk = sp.csr_matrix((D[s:e], I[s:e], indptr[r0:r1 + 1] - s), shape=(r1 - r0, nvar))
        X = (blk[rows - r0] @ A).tocsr(); X.eliminate_zeros()
        yield np.searchsorted(keep, rows), X

# ------------------------------------------ pass 1: per-group CPM and detection
K, G = len(groups), len(shared)
sums, det, n = np.zeros((K, G)), np.zeros((K, G)), np.zeros(K)
done, zero_lib, nonint = 0, 0, 0.0
for pos, X in blocks():
    codes = gcode[pos]
    if X.nnz: nonint = max(nonint, float(np.abs(X.data - np.round(X.data)).max()))
    lib = np.asarray(X.sum(axis=1)).ravel(); zero_lib += int((lib == 0).sum())
    cpm = sp.diags(np.where(lib > 0, 1e6 / np.maximum(lib, 1), 0)) @ X
    Ind = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(K, len(codes)))
    B = X.copy(); B.data[:] = 1
    sums += (Ind @ cpm).toarray(); det += (Ind @ B).toarray(); n += np.bincount(codes, minlength=K)
    done += len(pos); print("   pass 1: {:,} / {:,}".format(done, len(keep)), flush=True)
print("cells with zero counts over shared genes:", zero_lib, "  max non-integer part:", nonint)

# ------------------------------------------------- markers (Amendment 5 rule)
mean, detr = sums / n[:, None], det / n[:, None]
sym, gid = shared["symbol"].values, shared["gene_id"].values
s = pd.Series(sym)
excl = (np.isin(sym, SEX) | s.str.match(r"^MT-").values | s.str.match(r"^RP[LS]P?[0-9]").values
        | np.isin(sym, DISSOC) | np.isin(sym, HELDOUT))
print("candidate genes excluded:", int(excl.sum()), " held-out check genes present:", int(np.isin(sym, HELDOUT).sum()))
rec = []
for k, g in enumerate(groups):
    m_out = (mean.sum(0) - mean[k]) / (K - 1)
    lfc = np.log2((mean[k] + 1) / (m_out + 1))
    cand = np.flatnonzero((detr[k] >= DETECT) & ~excl)
    cand = cand[np.argsort(-lfc[cand], kind="stable")][:TOPN]
    rec += [(g, r + 1, gid[j], sym[j], round(lfc[j], 3), round(detr[k, j], 3)) for r, j in enumerate(cand)]
mk = pd.DataFrame(rec, columns=["group", "rank", "gene_id", "symbol", "logFC", "detect"])
print("\nmarkers per group:"); print(mk.groupby("group").size().to_string())
midx = np.flatnonzero(np.isin(gid, mk["gene_id"].unique()))
print("union of marker genes:", len(midx))
assert not np.isin(sym[midx], HELDOUT).any()

# ------------------------------------------- pass 2: marker counts, all cells
parts, order, done = [], [], 0
for pos, X in blocks():
    parts.append(X[:, midx]); order.append(pos)
    done += len(pos); print("   pass 2: {:,} / {:,}".format(done, len(keep)), flush=True)
f.close()
M = sp.vstack(parts).tocsr(); order = np.concatenate(order)
assert (order == np.arange(len(keep))).all()

tmp = os.path.join(OUT, "sc_marker_counts.mtx")
mmwrite(tmp, M.T.tocoo())
with open(tmp, "rb") as fi, gzip.open(tmp + ".gz", "wb", compresslevel=6) as fo: shutil.copyfileobj(fi, fo, 1 << 20)
os.remove(tmp)
pd.DataFrame({"gene_id": gid[midx], "symbol": sym[midx]}).to_csv(os.path.join(OUT, "sc_genes.tsv"), sep="\t", index=False)
pd.DataFrame({"cell": obs.index.values[keep], "group": grp[keep], "donor": donor[keep],
              "dataset": dset[keep]}).to_csv(os.path.join(OUT, "sc_cells.csv"), index=False)
mk.to_csv(os.path.join(OUT, "markers.tsv"), sep="\t", index=False)
print("\nmarker matrix {} genes x {:,} cells, nonzeros {:,}".format(M.shape[1], M.shape[0], M.nnz))
print("done: written to", OUT)
