#!/usr/bin/env python3
"""Map the reference gene set onto GTEx and emit a one-to-many gene map.

The atlas merges 34 datasets annotated at different times, so a single
Ensembl ID can appear on more than one reference row under an old and a new
symbol (AARS / AARS1).  Script 07 already dropped genes with zero total
counts, so every surviving row of such a pair carries real counts: the
gene's expression is split across the rows by source dataset.  Keeping one
row and discarding the others would delete counts and make the gene appear
absent in part of the reference.  This script therefore records every
contributing row, and script 13 sums them when it subsets the matrix.

ref_row is the 0-based index into the data rows of genes.tsv, which is the
row order of matrix.mtx.gz (genes x cells).

Output: data/processed/shared_genes.tsv, one row per Ensembl ID.
    gene_id    unversioned Ensembl, unique, the join key
    gtex_name  versioned Ensembl as it appears in the gct Name column
    symbol     representative symbol, preferring the one GTEx also uses
    n_rows     number of reference rows contributing to this gene
    ref_rows   comma-separated row indices, to be summed
"""
import csv
import gzip
import os
from collections import Counter, OrderedDict

REF = "data/processed/reference/genes.tsv"
GCT = "data/raw/gene_reads_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
OUT = "data/processed/shared_genes.tsv"

NULL = {"nan", "", "na", "none", "null"}

MARKERS = {
    "CD4+ T cell":     ["CD3D", "CD3E", "CD4", "IL7R", "FOXP3", "CTLA4"],
    "CD8+ T cell":     ["CD8A", "CD8B", "GZMK", "GZMB"],
    "Other T cell":    ["TRDC", "TRGC1", "MKI67"],
    "cDC":             ["CD1C", "CLEC9A", "LAMP3", "FCER1A"],
    "Langerhans cell": ["CD207", "CD1A", "EPCAM"],
    "Macrophage":      ["CD68", "CD163", "MRC1", "TREM2", "C1QA"],
    "Mast cell":       ["TPSAB1", "TPSB2", "CPA3", "KIT"],
    "NK cell":         ["NKG7", "GNLY", "KLRD1", "FGFBP2", "XCL1"],
    "Monocyte":        ["CD14", "FCN1", "LYZ", "FCGR3A", "S100A8"],
    "B lineage":       ["MS4A1", "CD79A", "JCHAIN", "MZB1"],
    "Keratinocyte":    ["KRT14", "KRT5", "KRT1", "KRT10"],
    "Fibroblast":      ["COL1A1", "COL1A2", "LUM", "DCN", "PDGFRA"],
    "Endothelial":     ["PECAM1", "VWF", "CDH5"],
    "Smooth muscle":   ["ACTA2", "MYH11", "DES"],
    "Melanocyte":      ["TYR", "PMEL", "DCT", "MLANA"],
    "Neural":          ["PLP1", "SOX10", "S100B", "NGFR"],
}

# ---- reference ------------------------------------------------------
rows = []                      # (ref_row, symbol, gene_id)
with open(REF) as f:
    for i, r in enumerate(csv.DictReader(f, delimiter="\t")):
        gid = (r["gene_id"] or "").strip()
        rows.append((i, r["symbol"], "" if gid.lower() in NULL else gid))

n_rows = len(rows)
annotated = [g for _, _, g in rows if g]
print("reference rows          :", n_rows)
print("no Ensembl ID in atlas  :", n_rows - len(annotated))
print("with Ensembl ID         :", len(annotated))
print("distinct Ensembl IDs    :", len(set(annotated)))

depth = Counter(Counter(annotated).values())
print("rows per Ensembl ID     :",
      ", ".join("{} ID(s) x{}".format(c, d) for d, c in sorted(depth.items())))

# ---- GTEx -----------------------------------------------------------
gtex_name, gtex_desc = {}, {}
with gzip.open(GCT, "rt") as g:
    g.readline(); g.readline()
    header = g.readline().rstrip("\n").split("\t")
    low = [h.strip().lower() for h in header]
    ni, di = low.index("name"), low.index("description")
    cut = max(ni, di) + 1
    for line in g:
        p = line.split("\t", cut)
        stem = p[ni].split(".")[0]
        gtex_name[stem] = p[ni]
        gtex_desc[stem] = p[di]

print("GTEx genes              :", len(gtex_name))

# ---- group reference rows by Ensembl ID -----------------------------
groups = OrderedDict()
for i, sym, gid in rows:
    if gid and gid in gtex_name:
        groups.setdefault(gid, []).append((i, sym))

lost_unannotated = n_rows - len(annotated)
lost_not_in_gtex = sum(1 for _, _, g in rows if g and g not in gtex_name)
collapsed = sum(len(v) for v in groups.values()) - len(groups)

print()
print("lost, no Ensembl ID     :", lost_unannotated)
print("lost, ID not in GTEx    :", lost_not_in_gtex)
print("genes in shared set     :", len(groups))
print("reference rows they use :", sum(len(v) for v in groups.values()))
print("rows to be summed       :", collapsed,
      "(across {} multi-row genes)".format(
          sum(1 for v in groups.values() if len(v) > 1)))

multi = [(g, v) for g, v in groups.items() if len(v) > 1]
print()
print("first 8 multi-row genes:")
for gid, v in multi[:8]:
    print("     {}  GTEx '{}'  rows {}".format(
        gid, gtex_desc[gid], ", ".join("{} ({})".format(i, s) for i, s in v)))

# ---- write ----------------------------------------------------------
out = []
for gid, v in groups.items():
    gsym = gtex_desc[gid]
    sym = gsym if any(s == gsym for _, s in v) else v[0][1]
    out.append([gid, gtex_name[gid], sym, len(v),
                ",".join(str(i) for i, _ in v)])

ids = [r[0] for r in out]
assert len(ids) == len(set(ids)), "gene_id not unique in output"
used = [int(x) for r in out for x in r[4].split(",")]
assert len(used) == len(set(used)), "a reference row is used twice"
assert max(used) < n_rows, "row index out of range"

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gene_id", "gtex_name", "symbol", "n_rows", "ref_rows"])
    w.writerows(out)
print()
print("written                 :", OUT, "({} genes)".format(len(out)))

# ---- marker survival ------------------------------------------------
kept = {s for v in groups.values() for _, s in v}
print()
print("marker survival")
total_lost = 0
for grp, ms in MARKERS.items():
    lost = [m for m in ms if m not in kept]
    total_lost += len(lost)
    print("  {:<16} {}/{}{}".format(
        grp, len(ms) - len(lost), len(ms),
        "  LOST: " + ", ".join(lost) if lost else ""))
print("markers lost in total   :", total_lost)
