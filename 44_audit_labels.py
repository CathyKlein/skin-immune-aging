import anndata as ad, pandas as pd
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)

a    = ad.read_h5ad("data/raw/HSCA_extended.h5ad", backed="r")
meta = pd.read_csv("data/processed/reference/cell_metadata.csv")
o    = a.obs.loc[meta["cell"]].copy()
o["group"] = meta["group"].values

print("== obs columns ==")
print(list(a.obs.columns))

lvl = [c for c in o.columns if c.startswith("inherited_celltype_lvl_") and c.endswith("_extended")]
fine = lvl[-1]
print("\nfinest label column used:", fine)

neu = o[o["group"] == "Neural"]
print("\n== Neural: fine label x dataset ==")
print(pd.crosstab(neu[fine], neu["Dataset"], margins=True))

keys = ("platform", "chem", "assay", "protocol", "sampl", "cult", "condition", "realign", "tissue")
tech = [c for c in o.columns if any(k in c.lower() for k in keys)]
print("\ntechnical columns found:", tech)
for c in tech:
    print("\n== group x", c, "==")
    print(pd.crosstab(o["group"], o[c].astype(str)))
