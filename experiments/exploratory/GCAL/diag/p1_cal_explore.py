"""p1_cal_card §7 (exploratory, declared before running; no calibration file is written; attempts counted there).
H2: lag estimator on synthetic arrivals (Ricker centred at onset + 0.25 s: must return 0.25; negative: centred at the
onset: must return ~0). H1: the fit with ATT_GRID_WIDE (law, TOW2 S gain, sanity, split-half). Data checks of TOW2 and
SRT event by event. Frozen +73 % fit: its law against the grid edges. Run from experiments/exploratory/GCAL:
    python diag/p1_cal_explore.py <confirm_ext work dir>"""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
from ttmt import gcal as GC
from ttmt.kernel import ricker

out = {}
# ---------------------------------------------------------------- H2: synthetic known-lag control
rng = np.random.default_rng(20261230)
for fc in (2.0, 4.5):
    for L in (0.25, 0.0):
        E = []
        for k in range(60):
            n = 9000; t = np.arange(n) / 100.0
            seg = rng.normal(size=(3, 3, n)) * 0.05
            on = 30.0 + rng.uniform(1.0, 8.0, (3, 2))
            for i in range(3):
                for b in range(2):
                    seg[i] += rng.normal(size=3)[:, None] * ricker(t - on[i, b] - L, fc)[None]
            E.append(dict(seg=seg, have=np.ones(3, bool), arr=on.copy(), a0=0.0))
        out[f"synthetic_fc{fc}_lag{L}"] = P.lag(E, fc)
print(json.dumps({k: v for k, v in out.items()}, indent=1))
# ---------------------------------------------------------------- data
E, names, STA, model = P.load(a[0])
ns = len(names)
rc, rr = P.rows_for(E, P.FC, STA, model), P.rows_for(E, P.FC_RAY, STA, model)
# H1: wide grid
_fit = P.fit
def fit_wide(rows, ns_, STA_, model_):
    Gs = [r["w"][:, None] * GC.base("ray_fs", r["x"], STA_, model_) for r in rows]
    vs = [r["v"] / max(np.linalg.norm(r["v"]), 1e-300) for r in rows]
    D = [np.linalg.norm(STA_ - r["x"], axis=1) for r in rows]; T = [r["tt"] for r in rows]
    p3 = GC.fit_attenuation(Gs, vs, D, T, grid=GC.ATT_GRID_WIDE)
    A = [GC.attenuation_rows(d, t_, p3)[:, None] * g for g, d, t_ in zip(Gs, D, T)]
    c4 = GC.fit_gains(A, vs, ns_, ridge=P.G.RIDGE); c4b = GC.fit_gains(A, vs, ns_, ridge=P.G.RIDGE, iters=201)
    with np.errstate(all="ignore"):
        dl = np.nan_to_num(np.nanmedian(np.stack([r["d"] for r in rows]), axis=0))
    return {"c4": c4, "p3": p3, "delays": dl, "converged": bool(np.max(np.abs(c4 - c4b)) < 1e-8)}
P.fit = fit_wide
Fw = fit_wide(rc, ns, STA, model)
gw = Fw["c4"].reshape(2, ns, 3)[:, :, 0]
out["wide_grid"] = {"p3": list(Fw["p3"]), "gain_range": [float(gw.min()), float(gw.max())],
                    "TOW2_S": float(gw[1, names.index("TOW2")]), "SRT_S": float(gw[1, names.index("SRT")]),
                    "split": P.split_check(rc, rr, ns, STA, model)}
P.fit = _fit
print(json.dumps(out["wide_grid"], indent=1, default=float))
# ---------------------------------------------------------------- TOW2 / SRT, event by event
chk = {}
for s in names:
    k = names.index(s)
    dS = np.array([r["d"][k, 1] for r in rc]); dP = np.array([r["d"][k, 0] for r in rc])
    sp_obs = np.array([r["arr"][k, 1] - r["arr"][k, 0] for r in rc])
    sp_pred = np.array([r["tt"][1, k] - r["tt"][0, k] for r in rc])
    hz, peak = [], []
    for r in rc:
        if not r["have"][k] or not np.isfinite(r["arr"][k, 1]):
            continue
        j = int((r["arr"][k, 1] - r["a0"]) * 100); x = r["seg"][k][:, j:j + 200]
        if x.shape[-1] == 200:
            hz.append(float(np.sqrt((x[:2] ** 2).mean()) / max(np.sqrt((x[2] ** 2).mean()), 1e-300)))
        peak.append(float(np.abs(r["seg"][k]).max()))
    chk[s] = {"dist_km_median": float(np.median([np.linalg.norm(STA[k] - r["x"]) for r in rc])),
              "S_delay_median": float(np.nanmedian(dS)), "S_delay_iqr": np.nanquantile(dS, [0.25, 0.75]).tolist(),
              "P_delay_median": float(np.nanmedian(dP)),
              "SminusP_obs_minus_pred_median": float(np.nanmedian(sp_obs - sp_pred)),
              "S_window_H_over_Z_median": float(np.median(hz)) if hz else None,
              "peak_abs_velocity_max": float(max(peak)) if peak else None, "n_S": int(np.isfinite(dS).sum())}
out["stations"] = chk
for s in ("TOW2", "SRT", "WRC2", "JRC2"):
    print(s, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in chk[s].items()})
# ---------------------------------------------------------------- frozen +73 % fit (tune calibration, 4.5 Hz)
st = P.G._kstate(4.5, "C4t")
Ft = st["F"]["t"]
gt = Ft["c4"].reshape(2, ns, 3)[:, :, 0]
out["frozen_fit_4p5"] = {"p3": list(Ft["p3"]), "gain_range": [float(gt.min()), float(gt.max())],
                         "TOW2_S": float(gt[1, names.index("TOW2")]), "SRT_S": float(gt[1, names.index("SRT")]),
                         "max_abs_delay": float(np.abs(st["F"]["terms_t"]).max())}
print(json.dumps(out["frozen_fit_4p5"], indent=1, default=float))
json.dump(out, open("diag/p1_cal_explore.json", "w"), indent=1, default=float)
