"""p1_cal_card §17.2 (exploratory, declared before running): per-station sign agreement of the real read vectors
with the per-event least-squares fit (the §17 statistic), with candidate sign changes applied to one station's
data at a time: all 3 components, Z only, horizontals only, E only, N only. A change that lifts a station from
below 0.5 to the synthetic baseline (~0.55-0.9) points to a polarity or orientation error at that station
(rule 35; hypothesis until checked against metadata). Run from experiments/exploratory/GCAL with both TTMT_*_ROOT:
    python diag/polarity_probe.py <work dir>"""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
from ttmt import gcal as GC
E, names, STA, model = P.load(a[0])
ns = len(names)
P.NAMES[:] = names; P.EXCL[:] = []
rc = P.rows_for(E, 2.0, STA, model)
Gs = [r["w"][:, None] * GC.base("ray_fs", r["x"], STA, model) for r in rc]
D = [np.linalg.norm(STA - r["x"], axis=1) for r in rc]; T = [r["tt"] for r in rc]
V = [r["v"] / max(np.linalg.norm(r["v"]), 1e-300) for r in rc]
p = GC.fit_attenuation(Gs, V, D, T)
A = [GC.attenuation_rows(d, t, p)[:, None] * G for G, d, t in zip(Gs, D, T)]

def agree(sign):
    pos = np.zeros(2 * ns); cnt = np.zeros(2 * ns)
    for G, v in zip(A, V):
        v = v * sign
        m = np.linalg.lstsq(G, v, rcond=None)[0]; u = G @ m
        num = (v * u).reshape(2 * ns, 3).sum(1); den = (u * u).reshape(2 * ns, 3).sum(1)
        ok = den > 1e-12
        pos += (num > 0) & ok; cnt += ok
    return pos / np.maximum(cnt, 1), float(np.mean([GC.frac(GC.basis(G), v * sign) for G, v in zip(A, V)]))

base, f0 = agree(np.ones(6 * ns))
out = {"law": list(p), "base_frac": f0, "base": {f"{ph}_{s}": round(float(base[b * ns + i]), 3)
                                                  for b, ph in enumerate("PS") for i, s in enumerate(names)}}
comps = {"all": [0, 1, 2], "Z": [2], "H": [0, 1], "E": [0], "N": [1]}       # rows are E, N, Z per station
for i, s in enumerate(names):
    for nm, cc in comps.items():
        sg = np.ones(6 * ns)
        for b in range(2):
            for c in cc:
                sg[3 * ns * b + 3 * i + c] = -1.0
        ag, f = agree(sg)
        out.setdefault("flips", {})[f"{s}:{nm}"] = {"P": round(float(ag[i]), 3), "S": round(float(ag[ns + i]), 3),
                                                     "mean_frac": round(f, 4)}
print(json.dumps(out["base"]), "base frac", round(f0, 4))
for s in names:
    best = max(((nm, out["flips"][f"{s}:{nm}"]) for nm in comps), key=lambda x: x[1]["mean_frac"])
    print(s, "base P/S", out["base"][f"P_{s}"], out["base"][f"S_{s}"], "| best flip", best[0], best[1])
json.dump(out, open("diag/polarity_probe.json", "w"), indent=1)
