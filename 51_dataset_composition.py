import anndata as ad, numpy as np, pandas as pd
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 100)
a = ad.read_h5ad("data/raw/HSCA_extended.h5ad", backed="r"); o = a.obs
chem = o["single_cell_platform_specific"].astype(str)
samp = o["tissue_sampling_type"].astype(str)
dset = o["Dataset"].astype(str)
t2 = (chem.isin(["10X 3' v2", "10X 3' v3"])
      & ~dset.isin(["Ganier_Lynch_2024_2", "Cheng_Cho_2018_2"])
      & ~samp.str.contains("blister|micrograft|microdissection", case=False))
lvl1 = o["inherited_celltype_lvl_1_extended"].astype(str)
print("level-1 labels:", sorted(lvl1[t2].unique()))
d = pd.DataFrame({"dataset": dset[t2], "lvl1": lvl1[t2], "donor": o["subject_ID"].astype(str)[t2]})
tab = pd.crosstab(d["dataset"], d["lvl1"], normalize="index").round(3) * 100
tab["cells"] = d["dataset"].value_counts(); tab["donors"] = d.groupby("dataset")["donor"].nunique()
print(tab.sort_values(tab.columns[0], ascending=False).to_string())
