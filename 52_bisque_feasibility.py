# Feasibility for Amendment 10 (Bisque): T2 cells, full-thickness dataset rule,
# no per-group cap. Metadata only.
import anndata as ad, numpy as np, pandas as pd
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 100)

a = ad.read_h5ad("data/raw/HSCA_extended.h5ad", backed="r"); obs = a.obs
CUT = 0.20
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

# ---- full-thickness rule: >= 10% epithelial AND >= 10% stromal (level 1, all T2 cells)
comp = pd.crosstab(dset[t2], lvl1[t2], normalize="index") * 100
keep_ds = comp.index[(comp["Cutaneous Epithelial"] >= 10) & (comp["Stroma"] >= 10)].tolist()
drop_ds = sorted(set(comp.index) - set(keep_ds))
print("datasets retained:", len(keep_ds)); print("  ", sorted(keep_ds))
print("datasets excluded:", len(drop_ds)); print("  ", drop_ds)
ok = t2 & np.isin(dset, keep_ds)

GROUPS = {
  "T/NK lymphocyte": [(4, ["CD4+ T cell", "Reg. T cell", "CD8+ T cell", "GD-T cell", "Prolif. T cell"]), (3, ["NK"])],
  "Myeloid":         [(3, ["Mph", "Monocyte"]), (4, ["cDC", "Mature DC", "Prolif. DC"])],
  "Langerhans cell": [(4, ["LC"])], "Mast cell": [(3, ["Mast cell"])], "B lineage": [(3, ["B cell"])],
  "Interfollicular Epidermis": [(2, ["Interfollicular Epidermis"])], "Fibroblast": [(2, ["Fibroblast"])],
  "Vascular EC": [(2, ["Vascular EC"])], "Lymphatic EC": [(2, ["Lymphatic EC"])], "Muscle": [(2, ["Muscle"])],
  "Pilosebaceous Unit": [(2, ["Pilosebaceous Unit"])], "Eccrine sweat Gland": [(2, ["Eccrine sweat Gland"])],
  "Melanocyte": [(2, ["Melanocyte"])], "Schwann cell": [(2, ["Schwann cell"])],
}
IMMUNE = ["T/NK lymphocyte", "Myeloid", "Langerhans cell", "Mast cell", "B lineage"]
grp = np.full(len(obs), "", dtype=object)
for g, parts in GROUPS.items():
    m = np.zeros(len(obs), bool)
    for k, labels in parts: m |= np.isin(lab[k], labels) & passes(k)
    grp[m & (grp == "")] = g

sel = ok & (grp != "")
df = pd.DataFrame({"group": grp[sel], "donor": donor[sel], "dataset": dset[sel]})
print("\ncells in the 14 groups after the rule: {:,}  donors: {}".format(len(df), df.donor.nunique()))

tab = df.groupby("group").agg(cells=("donor", "size"), donors=("donor", "nunique"), datasets=("dataset", "nunique"))
tab["passes_rule"] = (tab.donors >= 5) & (tab.cells >= 100)
print("\n== per group (Amendment 9 rule: >= 5 donors, >= 100 cells) =="); print(tab.sort_values("cells"))
print("\nall 14 groups pass:", bool(tab.passes_rule.all() and len(tab) == 14))

# ---- the anchor Bisque will use: mean per-donor proportions
pd_ = pd.crosstab(df.donor, df.group, normalize="index")
anchor = pd_.mean().sort_values(ascending=False)
print("\n== anchor: mean proportion across {} reference donors ==".format(len(pd_)))
print((anchor * 100).round(2).to_string())
print("total immune (mean per donor): {:.1f}%".format(100 * pd_[IMMUNE].sum(axis=1).mean()))
print("donors with >= 1 immune cell: {} of {}".format(int((pd_[IMMUNE].sum(axis=1) > 0).sum()), len(pd_)))

genes_dense_gb = len(df) * 700 * 8 / 1e9
print("\napprox. dense size at 700 marker genes: {:.1f} GB".format(genes_dense_gb))
