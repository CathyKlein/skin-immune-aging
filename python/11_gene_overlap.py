#!/usr/bin/env python3
"""Join the reference gene set to the GTEx gene set on Ensembl IDs.

GTEx identifiers carry a version suffix (ENSG00000223972.6); the reference
carries the unversioned stable ID.  Script 10 established that stripping the
suffix produces no collisions in GTEx, so the strip is safe.  The symbol
route is computed alongside for contrast only; the Ensembl join is the one
used.  Writes the shared gene set, in reference order, with both identifier
forms, so the two matrices can be subset deterministically downstream.
"""
import csv
import gzip
import os

REF = "data/processed/reference/genes.tsv"
GCT = "data/raw/gene_reads_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
OUT = "data/processed/shared_genes.tsv"

# ---- reference side -------------------------------------------------
ref = []
with open(REF) as f:
    rdr = csv.DictReader(f, delimiter="\t")
    print("reference columns :", rdr.fieldnames)
    for row in rdr:
        ref.append((row["symbol"], row["gene_id"]))

ref_ids = [g for _, g in ref]
ref_syms = [s for s, _ in ref]
print("reference genes   :", len(ref))
print("unique gene_id    :", len(set(ref_ids)))
print("unique symbol     :", len(set(ref_syms)))
if len(ref_ids) != len(set(ref_ids)):
    print("WARNING duplicate gene_id in reference:",
          len(ref_ids) - len(set(ref_ids)))

# ---- GTEx side ------------------------------------------------------
gtex_by_id = {}      # stripped ENSG -> versioned name
gtex_syms = set()
with gzip.open(GCT, "rt") as g:
    g.readline()
    g.readline()
    header = g.readline().rstrip("\n").split("\t")
    low = [h.strip().lower() for h in header]
    ni = low.index("name")
    di = low.index("description")
    cut = max(ni, di) + 1
    for line in g:
        p = line.split("\t", cut)
        name = p[ni]
        gtex_by_id[name.split(".")[0]] = name
        gtex_syms.add(p[di])

print("GTEx genes        :", len(gtex_by_id))

# ---- the join -------------------------------------------------------
shared = [(s, gid, gtex_by_id[gid]) for s, gid in ref if gid in gtex_by_id]
missing = [(s, gid) for s, gid in ref if gid not in gtex_by_id]

print()
print("shared on Ensembl :", len(shared))
print("reference only    :", len(missing))
print("GTEx only         :", len(gtex_by_id) - len(shared))
print("reference retained: {:.1f}%".format(100 * len(shared) / len(ref)))

sym_shared = set(ref_syms) & gtex_syms
print()
print("shared on symbol  :", len(sym_shared), "(contrast only, not used)")
print("Ensembl gains     :", len(shared) - len(sym_shared), "genes")

print()
print("first 10 reference genes absent from GTEx:")
for s, gid in missing[:10]:
    print("     ", s, gid)
dotted = sum(1 for s, _ in missing if "." in s)
print("of the {} missing, {} have clone-style symbols".format(
    len(missing), dotted))

# ---- write ----------------------------------------------------------
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["symbol", "gene_id", "gtex_name"])
    w.writerows(shared)
print()
print("written           :", OUT, "({} rows)".format(len(shared)))
