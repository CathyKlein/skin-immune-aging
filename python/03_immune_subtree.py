#!/usr/bin/env python3
"""
The immune compartment at levels 3 and 4, and what sits inside the
level-2 oddities (Other, Schwann cell (Ex vivo)).

Run from the repository root:
    python python/03_immune_subtree.py
"""
import anndata as ad
import pandas as pd

PATH = "data/raw/HSCA_extended.h5ad"
pd.set_option("display.width", 220)
pd.set_option("display.max_rows", 300)

a = ad.read_h5ad(PATH, backed="r")
obs = a.obs
L = {k: obs["inherited_celltype_lvl_{}_extended".format(k)].astype(str) for k in (1, 2, 3, 4)}
core = obs["Core"].astype(str)

imm = L[1] == "Immune"
print("immune cells: {:,}".format(int(imm.sum())))
print()

for lv in (3, 4):
    tab = (pd.crosstab(L[lv][imm], core[imm])
             .assign(total=lambda d: d.sum(axis=1))
             .sort_values("total", ascending=False))
    print("=" * 70)
    print("IMMUNE at LEVEL {}  ({} types)".format(lv, tab.shape[0]))
    print("=" * 70)
    print(tab.to_string())
    print()

print("=" * 70)
print("level 3 nested inside level 2, immune only")
print("=" * 70)
print(pd.crosstab(L[2][imm], L[3][imm]).loc[lambda d: d.sum(axis=1) > 0].to_string())
print()

for odd in ["Other"]:
    m = L[1] == odd
    print("=" * 70)
    print("LEVEL 1 '{}' = {:,} cells, broken down by level 2 and 3".format(odd, int(m.sum())))
    print("=" * 70)
    print(pd.crosstab(L[2][m], L[3][m]).to_string())
    print()

m = L[2] == "Schwann cell (Ex vivo)"
print("=" * 70)
print("'Schwann cell (Ex vivo)' = {:,} cells, by dataset".format(int(m.sum())))
print("=" * 70)
print(obs.loc[m.values, "Dataset"].astype(str).value_counts().to_string())
