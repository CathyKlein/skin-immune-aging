import anndata as ad, numpy as np, pandas as pd
pd.set_option("display.width", 250); pd.set_option("display.max_columns", None)
pd.set_option("display.max_rows", 300)

a   = ad.read_h5ad("data/raw/HSCA_extended.h5ad", backed="r")
obs = a.obs
CUT = 0.20
core  = obs["Core"].astype(str).eq("Yes").values
donor = obs["subject_ID"].astype(str).values
dset  = obs["Dataset"].astype(str).values
chem  = obs["single_cell_platform_specific"].astype(str).values
samp  = obs["tissue_sampling_type"].astype(str).values

lab = {k: obs[f"inherited_celltype_lvl_{k}_extended"].astype(str).values for k in (2, 3, 4)}
unc = {k: pd.to_numeric(obs[f"inherited_celltype_lvl_{k}_transfer_uncert"],
                        errors="coerce").values for k in (2, 3, 4)}
def passes(k): return core | (~np.isnan(unc[k]) & (unc[k] <= CUT))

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

# assign each cell to at most one group; report overlaps
grp = np.full(len(obs), "", dtype=object); overlap = 0
for g, parts in GROUPS.items():
    m = np.zeros(len(obs), bool)
    for k, labels in parts:
        m |= np.isin(lab[k], labels) & passes(k)
    overlap += int((m & (grp != "")).sum())
    grp[m & (grp == "")] = g
print("cells matching more than one group:", overlap)

old = pd.read_csv("data/processed/reference/cell_metadata.csv")
print("duplicated cells in the ORIGINAL reference:", int(old["cell"].duplicated().sum()))

print("\n== chemistry, whole atlas ==");      print(pd.Series(chem).value_counts())
print("\n== sampling type, whole atlas ==");  print(pd.Series(samp).value_counts())

assigned = grp != ""
not_tissue = (pd.Series(samp).str.contains("blister", case=False).values
              | np.isin(dset, ["Ganier_Lynch_2024_2", "Cheng_Cho_2018_2"]))
T1 = assigned & ~not_tissue & ~pd.Series(chem).str.contains("5'").values
T2 = T1 & np.isin(chem, ["10X 3' v2", "10X 3' v3"])
T3 = T2 & core

rows = []
for tier, m in [("T1", T1), ("T2", T2), ("T3", T3)]:
    df = pd.DataFrame({"group": grp[m], "donor": donor[m], "dataset": dset[m]})
    s = df.groupby("group").agg(cells=("donor", "size"), donors=("donor", "nunique"),
                                datasets=("dataset", "nunique"))
    s["tier"] = tier; rows.append(s.reset_index())
tab = pd.concat(rows)
tab["passes_rule"] = (tab["donors"] >= 5) & (tab["cells"] >= 100)
print("\n== cells / donors / datasets per group and tier ==")
print(tab.pivot(index="group", columns="tier", values=["cells", "donors", "passes_rule"]))
for t in ["T3", "T2", "T1"]:
    sub = tab[tab["tier"] == t]
    ok = sub["passes_rule"].all() and len(sub) == len(GROUPS)
    print(f"{t}: all {len(GROUPS)} groups pass the rule -> {ok}")
