"""V5-COVERAGE O-desc (card, point h; descriptive): the ORIGINAL V4 criterion (rate per band, not reweighted) on the
common blocks (analyst pick on target and donor) of the confirmation picks already read.

    python experiments/exploratory/V5-COVERAGE/odesc.py > experiments/exploratory/V5-COVERAGE/out/odesc.txt
"""
import gzip
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v4run", HERE.parent / "V4-GEN-FIX" / "run.py")
R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
V3 = R.V3

d = json.load(gzip.open(HERE.parent / "V4-GEN-FIX" / "out" / "confirm_picks_ridgecrest.json.gz"))
rows, events = d["rows"], d["events"]
have = {}
for r in rows:
    have.setdefault((r["id"], r["sta"], r["ph"]), set()).add(r["arm"])
common = {k for k, v in have.items() if {"real", "inj"} <= v}
rows_c = [r for r in rows if (r["id"], r["sta"], r["ph"]) in common]
T = V3.table(rows_c, events)
G = R.groups(events)
rng = np.random.default_rng(V3.SEED_BOOT)
st, fa = V3.stats(T, "inj")
bs = [V3.stats(T, "inj", np.concatenate([G[i] for i in rng.integers(0, len(G), len(G))])) for _ in range(V3.NBOOT)]
print(f"O-desc: original criterion (not reweighted) on {len(common)} common blocks of the confirmation picks")
print("phase band   n    rate_real rate_inj  d_rate [95% CI]        ratio [95% CI]")
for k, v in st.items():
    dd = np.array([b[0][k]["d_rate"] for b in bs]); rr = np.array([b[0][k]["ratio"] for b in bs])
    print(f"{k[0]:5} {k[1]:5} {v['n']:5d}  {v['rate_b']:.3f}     {v['rate_a']:.3f}    {v['d_rate']:+.3f} "
          f"[{np.nanquantile(dd, .025):+.3f}, {np.nanquantile(dd, .975):+.3f}]  {v['ratio']:.2f} "
          f"[{np.nanquantile(rr, .025):.2f}, {np.nanquantile(rr, .975):.2f}]")
jud = {k: v for k, v in st.items() if v["n"] >= V3.MIN_CELL}
m1 = {k: abs(v["d_rate"]) / 0.10 for k, v in jud.items()}
m2 = {k: max(0.5 / v["ratio"], v["ratio"] / 2.0) if np.isfinite(v["ratio"]) and v["ratio"] > 0 else np.inf
      for k, v in jud.items()}
m3 = abs(fa["d"]) / 0.10
worst = [max(m1.values()), max(m2.values()), m3]
over = [x for x in worst if x > 1]
zone = "Pasa" if not over else ("Cerca" if len(over) == 1 and over[0] < 1.5 else "Falla")
print(f"measure 1 worst {worst[0]:.2f} x tol at {max(m1, key=m1.get)}; measure 2 worst {worst[1]:.2f} x tol at "
      f"{max(m2, key=m2.get)}; measure 3 {m3:.2f} x tol")
print(f"zone (descriptive, original criterion on common blocks): {zone}")
