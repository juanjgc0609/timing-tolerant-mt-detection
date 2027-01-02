"""p1_cal_card §8: R1's lag estimator on the 550 GCAL confirmation events (2 Hz LEGACY filter) and the energy cost
of reading at pick + 0.25 s. Run from experiments/exploratory/GCAL: python diag/lag_r1_ridgecrest.py <work dir>"""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
E, names, STA, model = P.load(a[0])
rows = []                                         # per event: {(k, b): (reading - pick, Eg array, j_pick)}
for e in E:
    R, _sd = P.front(e["seg"], 2.0, e["have"])
    Eg = (R * R).sum(1)
    tt = P.G._tt(model, e["x"], STA)
    r = {}
    for k in range(len(names)):
        half = min(2.0, 0.5 * (tt[1, k] - tt[0, k]))
        for b in range(2):
            t = e["arr"][k, b]
            if not np.isfinite(t):
                continue
            j0, j1 = int(np.floor((t - half - e["a0"]) * 16)), int(np.ceil((t + half - e["a0"]) * 16))
            if j0 < 0 or j1 > Eg.shape[-1]:
                continue
            j = j0 + int(np.argmax(Eg[k, j0:j1]))
            if np.sqrt(Eg[k, j]) >= 3.0:
                r[(k, b)] = (e["a0"] + j / 16.0 - t, Eg[k], t - e["a0"])
    rows.append(r)

def lag_of(rr):
    out = []
    for b in range(2):
        per = {}
        for r in rr:
            for (k, bb), (d, _E, _t) in r.items():
                if bb == b:
                    per.setdefault(k, []).append(d)
        out.append(float(np.median([np.median(v) for v in per.values() if len(v) >= 3])))
    return out

L = lag_of(rows)
rng = np.random.default_rng(20261231)
bs = np.array([lag_of([rows[i] for i in rng.integers(0, len(rows), len(rows))]) for _ in range(2000)])

def cost(r):
    num = den = 0.0
    for (k, b), (_d, Eg, tp) in r.items():
        for lag, acc in ((0.25, "n"), (L[b], "d")):
            j = int(round((tp + lag) * 16))
            if 0 <= j < len(Eg):
                if acc == "n":
                    num += Eg[j]
                else:
                    den += Eg[j]
    return num / den if den > 0 else np.nan

c = np.array([cost(r) for r in rows]); c = c[np.isfinite(c)]
cb = [np.median(rng.choice(c, len(c))) for _ in range(2000)]
res = {"lag_P": L[0], "lag_S": L[1], "ci95_P": np.quantile(bs[:, 0], [0.025, 0.975]).tolist(),
       "ci95_S": np.quantile(bs[:, 1], [0.025, 0.975]).tolist(), "n_events": len(rows),
       "energy_ratio_at_0p25_vs_measured_median": float(np.median(c)), "ci95": np.quantile(cb, [0.025, 0.975]).tolist(),
       "n_ratio": int(len(c))}
print(json.dumps(res, indent=1))
json.dump(res, open("diag/lag_r1_ridgecrest.json", "w"), indent=1)
