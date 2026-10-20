#!/usr/bin/env python3
"""
Question 3: the label-transfer uncertainty distribution, and what each
candidate threshold would cost in cells per immune type.

Uncertainty is recorded only for projected cells (Core == No). Core cells
were annotated directly and are retained unconditionally.

Run from the repository root:
    python python/04_uncertainty.py
"""
import anndata as ad
import numpy as np
import pandas as pd

PATH = "data/raw/HSCA_extended.h5ad"
UNC = "inherited_celltype_lvl_4_transfer_uncert"
L4 = "inherited_celltype_lvl_4_extended"
L1 = "inherited_celltype_lvl_1_extended"
CUTS = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 300)

a = ad.read_h5ad(PATH, backed="r")
obs = a.obs
core = obs["Core"].astype(str) == "Yes"
u = pd.to_numeric(obs[UNC], errors="coerce")

print("cells total      : {:,}".format(len(obs)))
print("core (no uncert) : {:,}".format(int(core.sum())))
print("projected        : {:,}".format(int((~core).sum())))
print("uncert present   : {:,}".format(int(u.notna().sum())))
print()

print("=== uncertainty distribution, projected cells ===")
print(u[~core].describe(percentiles=[.05,.10,.25,.5,.75,.90,.95,.99]).to_string())
print()

print("=== cells retained at each threshold (whole atlas) ===")
rows = []
for c in CUTS:
    keep = core | (u <= c)
    rows.append({"cut": c,
                 "kept": int(keep.sum()),
                 "pct": round(100.0 * keep.sum() / len(obs), 1),
                 "projected_dropped": int(((~core) & ~(u <= c)).sum())})
print(pd.DataFrame(rows).to_string(index=False))
print()

print("=== immune cells per level-4 type at each threshold ===")
imm = obs[L1].astype(str) == "Immune"
lab = obs[L4].astype(str)
out = pd.DataFrame({"all": lab[imm].value_counts()})
for c in CUTS:
    keep = core | (u <= c)
    out["<=" + str(c)] = lab[imm & keep].value_counts()
out = out.fillna(0).astype(int).sort_values("all", ascending=False)
print(out.to_string())
