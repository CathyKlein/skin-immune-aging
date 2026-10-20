#!/usr/bin/env python3
"""
Question 1: which cell-type annotation column covers the whole atlas?

The HSCA extended holds 818,951 cells. Of these, 293,827 are core cells with
directly assigned labels; the rest were labelled by projection. Several
families of cell-type column exist in obs. A column populated only for core
cells would silently discard the PSU-free datasets, which are the trunk and
abdomen samples anatomically closest to GTEx suprapubic skin.

Run from the repository root:
    python python/01_inspect_atlas.py
"""
import anndata as ad
import pandas as pd

PATH = "data/raw/HSCA_extended.h5ad"
BLANKLIKE = {"", "nan", "NA", "None", "NaN", "unknown", "Unknown", "-"}

pd.set_option("display.width", 220)
pd.set_option("display.max_rows", 200)

a = ad.read_h5ad(PATH, backed="r")
obs = a.obs
n = len(obs)
print("total cells: {:,}".format(n))
print()

print("=== Core flag ===")
print(obs["Core"].value_counts(dropna=False).to_string())
print()

cands = [c for c in obs.columns if "celltype" in c.lower()]
rows = []
for c in cands:
    s = obs[c]
    txt = s.astype(str).str.strip()
    missing = int(s.isna().sum() + txt.isin(BLANKLIKE).sum())
    rows.append({
        "column": c,
        "usable": n - missing,
        "pct": round(100.0 * (n - missing) / n, 1),
        "levels": int(s.nunique(dropna=True)),
    })

df = pd.DataFrame(rows).sort_values(["usable", "column"], ascending=[False, True])
print("=== coverage of every cell-type column ===")
print(df.to_string(index=False))
print()

print("=== labelled or not, split by Core status (level 2 columns only) ===")
for c in [x for x in cands if "lvl_2" in x]:
    s = obs[c]
    has = ~(s.isna() | s.astype(str).str.strip().isin(BLANKLIKE))
    print()
    print(c)
    print(pd.crosstab(obs["Core"], has, dropna=False).to_string())
