"""Rule-39 audit of V-3 (post hoc diagnostic; does not change the registered verdict). Reads the picks file of run.py
(rows carry the registered residual `res`, the sub-sample residual `res_sub` and each arm's own card SNR `own_snr`).
    python experiments/exploratory/V3-GEN-REALISM/audit.py out/picks_ridgecrest.json.gz
"""
import gzip
import json
import sys

import numpy as np

p = sys.argv[1]
b = json.load(gzip.open(p) if p.endswith(".gz") else open(p))
R = b["rows"]
print(f"events {len(b['events'])}, skipped {len(b['skipped'])} {set(s['reason'] for s in b['skipped'])}")


def rsd(x):
    x = np.array([v for v in x if v is not None])
    return 1.4826 * np.median(np.abs(x - np.median(x)))


print("(a) residual robust sd with sub-sample (parabolic) peak")
for ph in "PS":
    for lo, hi, nm in [(-1e9, 5, "<=5"), (5, 15, "5-15"), (15, 1e9, ">15")]:
        def g(arm):
            return [r["res_sub"] for r in R if r["arm"] == arm and r["ph"] == ph and lo < r["snr"] <= hi and r["picked"]]
        s0 = rsd(g("real"))
        print(f"  {ph} {nm:5} real {s0:.4f}  pos {rsd(g('pos')):.4f} ratio {rsd(g('pos')) / s0:.2f}  inj "
              f"{rsd(g('inj')):.4f} ratio {rsd(g('inj')) / s0:.2f}  neg ratio {rsd(g('neg')) / s0:.2f}")
print("(b) own-arm card SNR, inj / real, per (event, station)")
d = {}
for r in R:
    if r["ph"] == "P":
        d.setdefault((r["id"], r["sta"]), {})[r["arm"]] = r["own_snr"]
q = np.array([v["inj"] / v["real"] for v in d.values() if v.get("inj") and v.get("real")])
print(f"  median {np.median(q):.3f} [q25 {np.quantile(q, .25):.3f}, q75 {np.quantile(q, .75):.3f}], n {len(q)}")
print("(c) pick rate binned by each arm's own SNR")
own = {}
for r in R:
    if r["own_snr"] is not None:
        own.setdefault((r["arm"], r["ph"], int(np.digitize(r["own_snr"], [5, 15], right=True))), []).append(r["picked"])
for ph in "PS":
    for k, nm in enumerate(["<=5", "5-15", ">15"]):
        x, y = own[("real", ph, k)], own[("inj", ph, k)]
        print(f"  {ph} {nm:5} real {np.mean(x):.3f} (n {len(x)})  inj {np.mean(y):.3f} (n {len(y)})  diff "
              f"{np.mean(y) - np.mean(x):+.3f}")
