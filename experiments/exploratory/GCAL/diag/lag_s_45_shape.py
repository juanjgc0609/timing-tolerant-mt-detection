"""p1_cal_card §15.1 (diagnostic, review request 2026-12-26): why the S lag at 4.5 Hz has a wide CI that does not
shrink with n. Same picks and estimator as diag/lag_picker_ridgecrest.py (550 events), at 2 and 4.5 Hz: the
per-station S medians (the estimator takes the median over stations of per-station medians), and the histogram of
the individual S reading - pick values (0.0625 s bins). Run from experiments/exploratory/GCAL with
SEISBENCH_CACHE_ROOT: python diag/lag_s_45_shape.py <work dir>"""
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
out = {}
for fc in (2.0, 4.5):
    exec(body.replace('P.front(e["seg"], 2.0, e["have"])', f'P.front(e["seg"], {fc}, e["have"])'), ns)
    per = {}
    for r in ns["rows"]:
        for (k, b), (d, _E, _t) in r.items():
            if b == 1:
                per.setdefault(ns["names"][k], []).append(d)
    allv = np.concatenate([np.asarray(v) for v in per.values()])
    h, edges = np.histogram(allv, bins=np.arange(-2.03125, 2.0313, 0.0625))
    out[str(fc)] = {"station_S_median": {s: [float(np.median(v)), len(v)] for s, v in sorted(per.items())},
                    "hist_counts": h.tolist(), "hist_left_edges": edges[:-1].round(5).tolist(),
                    "frac_beyond_0.5": float(np.mean(np.abs(allv) > 0.5))}
    print(fc, {s: round(m, 3) for s, (m, n) in out[str(fc)]["station_S_median"].items()},
          "beyond 0.5 s:", round(out[str(fc)]["frac_beyond_0.5"], 3))
json.dump(out, open("diag/lag_s_45_shape.json", "w"), indent=1)
