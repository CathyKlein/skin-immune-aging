#!/usr/bin/env python3
"""
Question 2: cell counts per cell type, and where Langerhans cells appear.

Uses inherited_celltype_lvl_N_extended, established in Question 1 as the only
family with complete coverage of all 818,951 cells.

Run from the repository root:
    python python/02_celltype_counts.py
"""
import anndata as ad
import pandas as pd

PATH = "data/raw/HSCA_extended.h5ad"
LEVELS = [1, 2, 3, 4, 5]
COL = "inherited_celltype_lvl_{}_extended"

pd.set_option("display.width", 220)
pd.set_option("display.max_rows", 400)

a = ad.read_h5ad(PATH, backed="r")
obs = a.obs
core = obs["Core"].astype(str)

for lv in LEVELS:
    c = COL.format(lv)
    s = obs[c].astype(str)
    tab = (pd.crosstab(s, core)
             .assign(total=lambda d: d.sum(axis=1))
             .sort_values("total", ascending=False))
    tab["pct_of_atlas"] = (100.0 * tab["total"] / len(obs)).round(2)
    print("=" * 70)
    print("LEVEL {}  ({} types)".format(lv, tab.shape[0]))
    print("=" * 70)
    print(tab.to_string())
    print()

print("=" * 70)
print("WHERE LANGERHANS CELLS APPEAR")
print("=" * 70)
for lv in LEVELS:
    c = COL.format(lv)
    s = obs[c].astype(str)
    hits = sorted(set(x for x in s.unique()
                      if "langer" in x.lower() or x.strip().upper().startswith("LC")))
    print("level {}: {}".format(lv, hits if hits else "not resolved separately"))
    for h in hits:
        print("    {} -> {:,} cells".format(h, int((s == h).sum())))
