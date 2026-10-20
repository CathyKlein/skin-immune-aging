#!/usr/bin/env python3
"""
Reference composition figure, built from the build script's own output.

Reads results/tables/reference_composition.csv, written by
python/07_build_reference.py. No number in this figure is typed by hand.

Run from the repository root, after script 07:
    python python/08_fig_reference.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

SRC = "results/tables/reference_composition.csv"
OUT = "results/figures/reference_composition.png"
SURF, INK, INK2, MUT = "#fcfcfb", "#0b0b0b", "#52514e", "#8a8a84"
BLUE, AQUA, GREY = "#2a78d6", "#1baf7a", "#c9c8c2"
HILITE = "Langerhans cell"

os.makedirs(os.path.dirname(OUT), exist_ok=True)
d = pd.read_csv(SRC)

imm = d[d.compartment == "immune"].sort_values("available")
std = d[d.compartment == "structural"].sort_values("available")

fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.6), dpi=220,
                         gridspec_kw={"width_ratios": [1.2, 1.0], "wspace": 0.42})
fig.patch.set_facecolor(SURF)

for ax, sub, title, base in (
        (axes[0], imm, "Immune groups", BLUE),
        (axes[1], std, "Structural groups", GREY)):
    ax.set_facecolor(SURF)
    cols = [AQUA if g == HILITE else base for g in sub.group]
    y = range(len(sub))
    ax.barh(list(y), sub.available, color=cols, height=0.62, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(max(300, sub.available.min() * 0.45), sub.available.max() * 2.6)
    ax.set_yticks(list(y))
    ax.set_yticklabels(sub.group, fontsize=8.6, color=INK2)
    for t, g in zip(ax.get_yticklabels(), sub.group):
        if g == HILITE:
            t.set_color(INK); t.set_fontweight("bold")
    for i, r in enumerate(sub.itertuples()):
        ax.text(r.available * 1.13, i, "{:,}".format(r.available),
                va="center", ha="left", fontsize=8.0, color=INK2)
        ax.text(r.available * 1.13, i - 0.33,
                "{:,} sampled  |  {} donors".format(r.sampled, r.donors),
                va="center", ha="left", fontsize=6.8, color=MUT)
    ax.set_xlabel("cells retained after the 0.20 filter  (log scale)",
                  fontsize=8.4, color=INK2)
    ax.tick_params(axis="x", labelsize=7.6, colors=MUT)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#dedcd6")
    ax.grid(axis="x", color="#eeece7", lw=0.7, zorder=0)
    ax.set_title("{}  \u2014  {} kept".format(title, len(sub)),
                 fontsize=10.5, color=INK, fontweight="bold", loc="left", pad=10)

fig.suptitle("The deconvolution reference: {} cell types".format(len(d)),
             fontsize=13, color=INK, fontweight="bold", x=0.055, y=0.99, ha="left")
fig.text(0.055, 0.935,
         "Label-transfer uncertainty \u2264 0.20, applied at the hierarchy level each group "
         "is defined at. Core cells retained unconditionally.",
         fontsize=8.4, color=INK2, ha="left")
fig.text(0.055, 0.018,
         "Bars show cells passing the filter; 'sampled' is the donor-stratified subset "
         "written to the reference. Generated from " + SRC,
         fontsize=7.8, color=MUT, ha="left")

plt.savefig(OUT, facecolor=SURF, bbox_inches="tight", pad_inches=0.22)
print("wrote " + OUT)
