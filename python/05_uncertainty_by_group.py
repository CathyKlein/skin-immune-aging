#!/usr/bin/env python3
"""
Question 3, corrected: label-transfer uncertainty at the level each analysis
group is actually defined at.

Filtering on level-4 uncertainty penalises a cell for an ambiguity the collapse
map has already decided to ignore - a cell confidently identified as a
macrophage but ambiguous between three polarisation states should be kept.
Each merged group is therefore evaluated under level-3 uncertainty as well as
level-4, so the cost of keeping a split is visible.

Uncertainty exists only for projected cells. Core cells are retained
unconditionally.

Run from the repository root:
    python python/05_uncertainty_by_group.py
"""
import anndata as ad
import pandas as pd

PATH = "data/raw/HSCA_extended.h5ad"
L4   = "inherited_celltype_lvl_4_extended"
U3   = "inherited_celltype_lvl_3_transfer_uncert"
U4   = "inherited_celltype_lvl_4_transfer_uncert"
CUTS = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]

# provisional collapse map: analysis group -> level-4 members
GROUPS = {
    "CD4+ T cell"     : ["CD4+ T cell", "Reg. T cell"],
    "CD8+ T cell"     : ["CD8+ T cell"],
    "Other T cell"    : ["GD-T cell", "Prolif. T cell"],
    "cDC"             : ["cDC", "Mature DC", "Prolif. DC"],
    "Langerhans cell" : ["LC"],
    "Macrophage"      : ["Inflammatory Mph", "Anti-inflammatory Mph", "TREM2+ Mph"],
    "Mast cell"       : ["Mast cell_3"],
    "NK cell"         : ["FGFBP2+ NK", "XCL2+ NK"],
    "Monocyte"        : ["cMono", "ncMono"],
    "B cell"          : ["Naive B cell"],
    "Plasma cell"     : ["Plasma cell"],
    "Neutrophil"      : ["Neutrophil_3"],
}

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 300)

a = ad.read_h5ad(PATH, backed="r")
obs  = a.obs
core = obs["Core"].astype(str) == "Yes"
lab  = obs[L4].astype(str)
u3   = pd.to_numeric(obs[U3], errors="coerce")
u4   = pd.to_numeric(obs[U4], errors="coerce")

# fail loudly on a mistyped label rather than silently reporting zero
present = set(lab.unique())
missing = {g: [m for m in ms if m not in present] for g, ms in GROUPS.items()}
missing = {g: ms for g, ms in missing.items() if ms}
if missing:
    print("!! labels not found in the atlas - fix before trusting anything below:")
    for g, ms in missing.items():
        print("   {}: {}".format(g, ms))
    print()

print("=== level-3 uncertainty, projected cells ===")
print(u3[~core].describe(percentiles=[.05,.10,.25,.5,.75,.90,.95,.99]).to_string())
print()

print("=== whole atlas retained, level-3 uncertainty ===")
rows = []
for c in CUTS:
    keep = core | (u3 <= c)
    rows.append({"cut": c, "kept": int(keep.sum()),
                 "pct": round(100.0 * keep.sum() / len(obs), 1)})
print(pd.DataFrame(rows).to_string(index=False))
print()

for tag, u in (("LEVEL 3 uncertainty", u3), ("LEVEL 4 uncertainty", u4)):
    out = {}
    for g, members in GROUPS.items():
        m = lab.isin(members)
        row = {"all": int(m.sum()), "core": int((m & core).sum())}
        for c in CUTS:
            row["<=" + str(c)] = int((m & (core | (u <= c))).sum())
        out[g] = row
    df = pd.DataFrame(out).T.sort_values("all", ascending=False)
    print("=" * 100)
    print("CELLS PER ANALYSIS GROUP  -  " + tag)
    print("=" * 100)
    print(df.to_string())
    print()

print("=== difference (level 3 kept minus level 4 kept) ===")
diff = {}
for g, members in GROUPS.items():
    m = lab.isin(members)
    diff[g] = {"<=" + str(c): int((m & (core | (u3 <= c))).sum())
                              - int((m & (core | (u4 <= c))).sum()) for c in CUTS}
print(pd.DataFrame(diff).T.to_string())
