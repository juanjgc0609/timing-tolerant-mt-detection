"""p1_cal_card §17.12 (used data only): per-station S reading lag at 4.5 Hz on the 550 confirm_ext events, with a
bootstrap 95 % CI over events (2000 resamples, seed 20270101), the 'not fixable' flag written in the card, and the
power of the draft confirmation rule by subsampling 150 of the 550 (1000 draws, seed 20270102; optimistic, §12.3).
Same picks and estimator as diag/lag_s_45_shape.py. Run from experiments/exploratory/GCAL with
SEISBENCH_CACHE_ROOT: python diag/lag_s_45_station.py <work dir>"""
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
body = est[est.index("rows = []"):est.index("def lag_of")]
exec(body.replace('P.front(e["seg"], 2.0, e["have"])', 'P.front(e["seg"], 4.5, e["have"])'), ns)
names = ns["names"]
per = {}                                           # station -> list of (event index, S reading - pick)
for ei, r in enumerate(ns["rows"]):
    for (k, b), (d, _E, _t) in r.items():
        if b == 1 and names[k] != "TOW2":
            per.setdefault(names[k], []).append((ei, float(d)))
rng = np.random.default_rng(20270101)
table, flagged = {}, []
for s, v in sorted(per.items()):
    d = np.array([x for _, x in v])
    bs = [np.median(rng.choice(d, d.size)) for _ in range(2000)]
    lo, hi = np.quantile(bs, [0.025, 0.975])
    med = float(np.median(d))
    flag = d.size < 30 or (hi - lo) > 0.30 or abs(med) > 1.0
    table[s] = {"median": med, "fixed": round(med, 2), "ci95": [float(lo), float(hi)], "n": int(d.size), "flag": bool(flag)}
    if flag:
        flagged.append(s)
    print(f"{s:5s} S lag {med:+.3f} s [{lo:+.3f}, {hi:+.3f}] n {d.size}{'  NOT FIXABLE' if flag else ''}")
# power of the draft rule by subsampling 150 events of the 550 (no new event)
prng = np.random.default_rng(20270102)
nev = len(ns["rows"])
ok_tab, ok_sta = 0, {s: 0 for s in table if not table[s]["flag"]}
for _ in range(1000):
    pick = set(prng.choice(nev, 150, replace=False).tolist())
    fails = 0
    for s in ok_sta:
        d = np.array([x for ei, x in per[s] if ei in pick])
        if d.size < 5:
            fails += 1; continue
        bs = [np.median(prng.choice(d, d.size)) for _ in range(200)]
        lo, hi = np.quantile(bs, [0.025, 0.975]); m = np.median(d); f = table[s]["fixed"]
        good = abs(m - f) <= 0.05 and f - 0.10 <= lo and hi <= f + 0.10
        ok_sta[s] += good; fails += (not good)
    ok_tab += fails <= (1 if len(ok_sta) >= 10 else 0)
print("flagged:", flagged)
print("power of the draft rule at n 150 (subsampled, optimistic): table", ok_tab / 1000,
      {s: v / 1000 for s, v in ok_sta.items()})
json.dump({"fc": 4.5, "table": table, "flagged": flagged, "power_table": ok_tab / 1000,
           "power_station": {s: v / 1000 for s, v in ok_sta.items()}}, open("diag/lag_s_45_station.json", "w"), indent=1)
