#!/usr/bin/env python3
"""
Two checks before the collapse map is fixed.

A. Did the atlas authors filter their own transferred labels, and at what
   threshold? The '_transferred_label' columns have lower coverage than the
   '_transferred_label_unfiltered' columns. If the difference is exactly the
   cells above an uncertainty cut-off, that cut-off is the atlas's own
   published threshold rather than a number we invented.

B. Is subject_ID populated, and for how many donors per analysis group?
   MuSiC weights genes by cross-subject variance. Without donor identity it
   cannot do that at all, and with only two or three donors contributing a
   cell type the variance estimate is unstable.

Run from the repository root:
    python python/06_validate_threshold.py
"""
import anndata as ad
import numpy as np
import pandas as pd

PATH   = "data/raw/HSCA_extended.h5ad"
LEVELS = [1, 2, 3, 4, 5]
BLANK  = {"", "nan", "NA", "None", "NaN", "unknown", "Unknown", "-"}

GROUPS = {
    "CD4+ T cell"     : (4, ["CD4+ T cell", "Reg. T cell"]),
    "CD8+ T cell"     : (4, ["CD8+ T cell"]),
    "Other T cell"    : (4, ["GD-T cell", "Prolif. T cell"]),
    "cDC"             : (4, ["cDC", "Mature DC", "Prolif. DC"]),
    "Langerhans cell" : (4, ["LC"]),
    "Macrophage"      : (3, ["Inflammatory Mph", "Anti-inflammatory Mph", "TREM2+ Mph"]),
    "Mast cell"       : (3, ["Mast cell_3"]),
    "NK cell"         : (3, ["FGFBP2+ NK", "XCL2+ NK"]),
    "Monocyte"        : (3, ["cMono", "ncMono"]),
    "B lineage"       : (3, ["Naive B cell", "Plasma cell"]),
    "Neutrophil"      : (3, ["Neutrophil_3"]),
}

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 300)

a    = ad.read_h5ad(PATH, backed="r")
obs  = a.obs
n    = len(obs)
core = obs["Core"].astype(str) == "Yes"
proj = ~core

def notblank(series):
    s = series.astype(str).str.strip()
    return ~(series.isna() | s.isin(BLANK))

print("cells {:,}   core {:,}   projected {:,}".format(n, int(core.sum()), int(proj.sum())))
print()

# ---------------------------------------------------------------- CHECK A
print("=" * 86)
print("A. DOES '_transferred_label' EQUAL 'uncertainty BELOW SOME CUT-OFF'?")
print("=" * 86)

for lv in LEVELS:
    tl_c  = "inherited_celltype_lvl_{}_transferred_label".format(lv)
    un_c  = "inherited_celltype_lvl_{}_transfer_uncert".format(lv)
    if tl_c not in obs.columns or un_c not in obs.columns:
        print("level {}: column missing, skipped".format(lv)); continue

    u    = pd.to_numeric(obs[un_c], errors="coerce")
    has  = notblank(obs[tl_c])

    print()
    print("--- level {} ---".format(lv))
    print("transferred_label present : {:,}  ({:.1f}% of all cells)".format(
        int(has.sum()), 100.0 * has.sum() / n))
    print("uncertainty present       : {:,}".format(int(u.notna().sum())))

    # among projected cells only, where uncertainty exists
    m = proj & u.notna()
    with_lab    = u[m & has]
    without_lab = u[m & ~has]
    print("projected with label      : {:,}   uncertainty max {:.6f}".format(
        len(with_lab), with_lab.max() if len(with_lab) else float("nan")))
    print("projected without label   : {:,}   uncertainty min {:.6f}".format(
        len(without_lab), without_lab.min() if len(without_lab) else float("nan")))

    if len(with_lab) and len(without_lab):
        lo, hi = with_lab.max(), without_lab.min()
        if lo < hi:
            print(">>> CLEAN SPLIT: the implied threshold lies between "
                  "{:.4f} and {:.4f}".format(lo, hi))
        else:
            print(">>> NOT a clean split - the two groups overlap, so the label "
                  "is not a simple uncertainty cut")

    print("cross-tab, projected cells (rows: has transferred_label, "
          "cols: uncertainty <= 0.20)")
    print(pd.crosstab(has[m], (u[m] <= 0.20)).to_string())

    print("do core cells carry a transferred_label?  "
          + str(int((core & has).sum())) + " of " + str(int(core.sum())))

# ---------------------------------------------------------------- CHECK B
print()
print("=" * 86)
print("B. DONOR IDENTITY")
print("=" * 86)

sid = obs["subject_ID"].astype(str).str.strip()
ok  = ~(obs["subject_ID"].isna() | sid.isin(BLANK))
print("subject_ID present : {:,} of {:,}  ({:.1f}%)".format(
    int(ok.sum()), n, 100.0 * ok.sum() / n))
print("distinct donors    : {:,}".format(int(sid[ok].nunique())))
print()
print("by core status:")
print(pd.crosstab(obs["Core"].astype(str), ok,
                  rownames=["Core"], colnames=["subject_ID present"]).to_string())
print()

u3 = pd.to_numeric(obs["inherited_celltype_lvl_3_transfer_uncert"], errors="coerce")
u4 = pd.to_numeric(obs["inherited_celltype_lvl_4_transfer_uncert"], errors="coerce")
lab4 = obs["inherited_celltype_lvl_4_extended"].astype(str)

rows = []
for g, (lv, members) in GROUPS.items():
    u    = u3 if lv == 3 else u4
    m    = lab4.isin(members)
    keep = m & (core | (u <= 0.20))
    rows.append({
        "group"            : g,
        "filter_level"     : lv,
        "cells_all"        : int(m.sum()),
        "cells_kept"       : int(keep.sum()),
        "donors_all"       : int(sid[m & ok].nunique()),
        "donors_kept"      : int(sid[keep & ok].nunique()),
        "cells_no_donor"   : int((keep & ~ok).sum()),
    })
df = pd.DataFrame(rows).sort_values("cells_kept", ascending=False)
print("per analysis group, after the 0.20 filter at its own level:")
print(df.to_string(index=False))
print()
print("MuSiC needs several donors per cell type to estimate cross-subject")
print("variance. A group supported by only two or three donors will have an")
print("unstable weight, however many cells it contains.")
