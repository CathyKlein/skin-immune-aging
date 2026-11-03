# Amendment 9, secondary: tier T3 (core datasets only), without B lineage.
# Runs python/46_build_reference_t2.py with exact, checked substitutions.
src = open("python/46_build_reference_t2.py").read()
reps = [
    ('OUTDIR = "data/processed/reference_t2"', 'OUTDIR = "data/processed/reference_t3"'),
    ('.str.contains(SAMPLING_OUT, case=False).values)',
     '.str.contains(SAMPLING_OUT, case=False).values\n      & core)'),
    ('"results/tables/reference_t2_composition.csv"', '"results/tables/reference_t3_composition.csv"'),
    ('cells passing T2 filters', 'cells passing T3 filters'),
    ('reference T2 written', 'reference T3 written'),
]
for old, new in reps:
    n = src.count(old)
    if n != 1: raise SystemExit(f"expected 1 match, found {n}: {old}")
    src = src.replace(old, new)
lines = src.split("\n")
hit = [l for l in lines if '"B lineage":' in l]
if len(hit) != 1: raise SystemExit(f"B lineage group line: expected 1, found {len(hit)}")
src = "\n".join(l for l in lines if '"B lineage":' not in l)
print("T3 substitutions applied: core only, B lineage removed\n")
exec(compile(src, "46b_build_reference_t3", "exec"), {"__name__": "__main__"})
