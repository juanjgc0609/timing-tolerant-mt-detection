"""p1_cal_card §17.15 (used data; P1 risk, nothing changed in arm D): per-station P and S reading lags at 2 Hz on the
550 confirm_ext events (same picks and estimator as diag/lag_s_45_station.py), against the registered Ridgecrest
lags (P 0.125 s, S 0.19 s). Per station-phase: median lag with bootstrap 95 % CI (2000, seed 20270103), out of
tolerance if |median - registered| > 0.05 s, and the amplitude kept when reading at the registered lag and at the
station's own median, as a share of the amplitude at the event's own peak (median over events; sqrt of the 2 Hz
energy). Power of the §17.12-style confirmation at n 150 for a per-station table (1000 draws, seed 20270104)."""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
src = open("diag/lag_picker_ridgecrest.py").read()
ns = dict(globals())
exec(src[src.index("import obspy, torch"):src.index("E, names, STA, model = P.load(a[0])")], ns)
ns["E"], ns["names"], ns["STA"], ns["model"] = P.load(a[0]); ns["DROP"] = set()
exec(src[src.index("off = [[], []]"):src.index("rng = np.random.default_rng(20261231)")], ns)
est = open("diag/lag_r1_ridgecrest.py").read()
exec(est[est.index("rows = []"):est.index("def lag_of")], ns)          # 2 Hz, as registered
names, rows = ns["names"], ns["rows"]
REG = (0.125, 0.19)
rng = np.random.default_rng(20270103)
amp = lambda Eg, t: float(np.sqrt(Eg[min(len(Eg) - 1, max(0, int(round(t * 16))))]))
per, res = {}, {}
for ei, r in enumerate(rows):
    for (k, b), (d, Eg, tp) in r.items():
        if names[k] == "TOW2" and b == 1:
            continue
        per.setdefault((names[k], b), []).append((ei, float(d), Eg, tp))
for (s, b), v in sorted(per.items()):
    d = np.array([x[1] for x in v]); med = float(np.median(d))
    lo, hi = np.quantile([np.median(rng.choice(d, d.size)) for _ in range(2000)], [0.025, 0.975])
    peak = np.array([amp(Eg, tp + dd) for _, dd, Eg, tp in v])
    k_reg = np.median(np.array([amp(Eg, tp + REG[b]) for _, _, Eg, tp in v]) / peak)
    k_own = np.median(np.array([amp(Eg, tp + med) for _, _, Eg, tp in v]) / peak)
    out = abs(med - REG[b]) > 0.05
    res[f"{s}:{'PS'[b]}"] = {"median": med, "ci95": [float(lo), float(hi)], "n": len(v), "out_of_tol": bool(out),
                             "kept_registered": float(k_reg), "kept_own": float(k_own)}
    print(f"{s:5s} {'PS'[b]} lag {med:+.3f} [{lo:+.3f}, {hi:+.3f}] n {len(v):3d} kept reg {k_reg:.2f} own {k_own:.2f}"
          f"{'  OUT' if out else ''}")
for b in (0, 1):
    ks = [v for k, v in res.items() if k.endswith("PS"[b])]
    w = np.array([v["n"] for v in ks], float)
    print("PS"[b], "out of tolerance:", [k for k, v in res.items() if k.endswith("PS"[b]) and v["out_of_tol"]],
          f"| kept (n-weighted) registered {np.average([v['kept_registered'] for v in ks], weights=w):.3f}"
          f" own {np.average([v['kept_own'] for v in ks], weights=w):.3f}")
prng = np.random.default_rng(20270104); nev = len(rows); ok_tab = 0
ok = {k: 0 for k in res}
for _ in range(1000):
    pick = set(prng.choice(nev, 150, replace=False).tolist()); fails = 0
    for key in res:
        s, ph = key.split(":"); b = "PS".index(ph)
        d = np.array([x[1] for x in per[(s, b)] if x[0] in pick])
        if d.size < 5:
            fails += 1; continue
        lo, hi = np.quantile([np.median(prng.choice(d, d.size)) for _ in range(200)], [0.025, 0.975])
        f = round(res[key]["median"], 2); g = abs(np.median(d) - f) <= 0.05 and f - 0.10 <= lo and hi <= f + 0.10
        ok[key] += g; fails += (not g)
    ok_tab += fails <= 2
print("power at n 150 (subsampled, optimistic): table (<= 2 failures of", len(res), ")", ok_tab / 1000)
print({k: v / 1000 for k, v in ok.items()})
for k in res:
    res[k]["power150"] = ok[k] / 1000
json.dump({"registered": REG, "stations": res, "power_table": ok_tab / 1000}, open("diag/lag_2hz_station.json", "w"), indent=1)
