#!/usr/bin/env python3
"""Gene identifier inventory on both sides of the join.

Reports the var table of the HSCA atlas and the identifier columns of the
GTEx gct.  No join is attempted here: the purpose is to establish which
identifier system each dataset uses and whether Ensembl IDs carry versions.
"""
import gzip
import h5py

H5 = "data/raw/HSCA_extended.h5ad"
GCT = "data/raw/gene_reads_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"


def as_str(a):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in a]


def column(var, key, n=8):
    """First n values of a var column, categorical or plain."""
    obj = var[key]
    if isinstance(obj, h5py.Group):
        cats = as_str(obj["categories"][:])
        codes = obj["codes"][:n]
        return [cats[c] if c >= 0 else "NA" for c in codes], "categorical"
    return as_str(obj[:n]), str(obj.dtype)


print("=" * 72)
print("ATLAS :", H5)
print("=" * 72)

f = h5py.File(H5, "r")
var = f["var"]

idx = var.attrs.get("_index", "_index")
if isinstance(idx, bytes):
    idx = idx.decode()

keys = list(var.keys())
print("genes        :", var[idx].shape[0])
print("index column :", idx)
print("var columns  :", keys)
print()

for k in keys:
    vals, kind = column(var, k)
    print("{:<30} [{}]".format(k, kind))
    print("     ", vals)

index_vals = as_str(var[idx][:])
print()
print("index unique :", len(set(index_vals)), "of", len(index_vals))
print("index with version suffix :", sum("." in x for x in index_vals))
f.close()

print()
print("=" * 72)
print("GTEx  :", GCT)
print("=" * 72)

names, descs = [], []
with gzip.open(GCT, "rt") as g:
    ver = g.readline().rstrip("\n")
    dims = g.readline().rstrip("\n")
    header = g.readline().rstrip("\n").split("\t")

    low = [h.strip().lower() for h in header]
    ni = low.index("name") if "name" in low else 0
    di = low.index("description") if "description" in low else 1
    cut = max(ni, di) + 1

    print("gct version  :", ver)
    print("declared dims:", dims, "(genes, samples)")
    print("header fields:", header[:cut + 1], "... total", len(header))
    print("using column :", header[ni], "as the identifier")
    print()

    for i, line in enumerate(g):
        parts = line.split("\t", cut)
        names.append(parts[ni])
        descs.append(parts[di])
        if i < 8:
            print("     ", parts[ni], "|", parts[di])

stripped = [x.split(".")[0] for x in names]
print()
print("data rows    :", len(names))
print("with version :", sum("." in x for x in names))
print("unique as-is :", len(set(names)))
print("unique stripped :", len(set(stripped)))
print("collisions after stripping :", len(names) - len(set(stripped)))
