"""Compare two synth_tune_digest.py outputs field by field (rule 29). For each field: exact (hashes agree) or the
largest relative difference of its float64 sums, across all files; exact-only fields that differ are listed as such.
    python experiments/exploratory/GCAL/diag/synth_tune_digest_compare.py cloud.json laptop.json
"""
import json, re, sys
from collections import defaultdict

A, B = (json.load(open(f)) for f in sys.argv[1:3])
rows = defaultdict(lambda: {"files": 0, "exact": 0, "max_rel": 0.0, "hard": 0})
for f in sorted(set(A) | set(B)):
    if f not in A or f not in B or "fields" not in A[f] or "fields" not in B[f]:
        print("missing on one side:", f); continue
    kind = "npz" if f.endswith(".npz") else "truth"
    fa, fb = A[f]["fields"], B[f]["fields"]
    for k in sorted(set(fa) | set(fb)):
        key = f"{kind}:{re.sub(r'_[0-9.]+(_[0-9]+)?\.', '.', k) if kind == 'npz' else k}"
        r = rows[key]; r["files"] += 1
        a, b = fa.get(k), fb.get(k)
        if a == b:
            r["exact"] += 1; continue
        if not isinstance(a, dict) or not isinstance(b, dict) or "sum" not in a or "sum" not in b \
                or a.get("n") != b.get("n") or a.get("n_nonfinite") != b.get("n_nonfinite"):
            r["hard"] += 1; continue
        for s in ("sum", "sum_abs", "sum_sq"):
            den = max(abs(a[s]), abs(b[s]), 1e-300)
            r["max_rel"] = max(r["max_rel"], abs(a[s] - b[s]) / den)
print(f"{'field':46s} files exact  hard  max_rel(sums)")
for k, r in sorted(rows.items()):
    print(f"{k:46s} {r['files']:5d} {r['exact']:5d} {r['hard']:5d}  {r['max_rel']:.2g}")
