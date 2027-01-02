"""p1_cal_card §17.14 (used data, descriptive): why SLA (+1.26 s) and LRL (+0.59 s) have large S reading lags at
4.5 Hz. Per station, on the same 550 events and estimator as diag/lag_s_45_station.py: P and S lag medians at 4.5 Hz,
PhaseNet S pick minus analyst S (median), median distance, Spearman correlation of the S lag with distance inside the
station, and the S lag at 2 Hz. Complements diag/tow2_srt_check.py (analyst S-P ratio and horizontal maximum)."""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
from scipy.stats import spearmanr
warnings.filterwarnings("ignore")
import p1_cal as P
src = open("diag/lag_picker_ridgecrest.py").read()
ns = dict(globals())
exec(src[src.index("import obspy, torch"):src.index("E, names, STA, model = P.load(a[0])")], ns)
ns["E"], ns["names"], ns["STA"], ns["model"] = P.load(a[0]); ns["DROP"] = set()
analyst = [e["arr"].copy() for e in ns["E"]]
exec(src[src.index("off = [[], []]"):src.index("rng = np.random.default_rng(20261231)")], ns)
est = open("diag/lag_r1_ridgecrest.py").read()
body = est[est.index("rows = []"):est.index("def lag_of")]
out = {}
for fc in (4.5, 2.0):
    exec(body.replace('P.front(e["seg"], 2.0, e["have"])', f'P.front(e["seg"], {fc}, e["have"])'), ns)
    out[fc] = ns["rows"]
names, E, STA = ns["names"], ns["E"], ns["STA"]
res = {}
for k, s in enumerate(names):
    r = {"P45": [], "S45": [], "S2": [], "dist": [], "pn_minus_analyst_S": []}
    for ei, e in enumerate(E):
        if np.isfinite(e["arr"][k, 1]) and np.isfinite(analyst[ei][k, 1]):
            r["pn_minus_analyst_S"].append(e["arr"][k, 1] - analyst[ei][k, 1])
        if (k, 1) in out[4.5][ei]:
            r["S45"].append(out[4.5][ei][(k, 1)][0]); r["dist"].append(float(np.linalg.norm(STA[k] - e["x"])))
        if (k, 0) in out[4.5][ei]:
            r["P45"].append(out[4.5][ei][(k, 0)][0])
        if (k, 1) in out[2.0][ei]:
            r["S2"].append(out[2.0][ei][(k, 1)][0])
    m = lambda v: float(np.median(v)) if len(v) else None
    rho = spearmanr(r["S45"], r["dist"])[0] if len(r["S45"]) > 10 else None
    res[s] = {"P45": m(r["P45"]), "S45": m(r["S45"]), "S2": m(r["S2"]), "n_S45": len(r["S45"]),
              "dist_med": m(r["dist"]), "rho_S45_dist": None if rho is None else float(rho),
              "pn_minus_analyst_S": m(r["pn_minus_analyst_S"])}
    print(s, {k2: (round(v, 3) if isinstance(v, float) else v) for k2, v in res[s].items()})
json.dump(res, open("diag/slow_s_lag_check.json", "w"), indent=1)
