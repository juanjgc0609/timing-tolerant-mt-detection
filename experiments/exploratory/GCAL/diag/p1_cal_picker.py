"""p1_cal_card §13 (exploratory, declared before running; no calibration file written): the §6 builder with the
picker as reference instead of SCSN analyst picks. PhaseNet "original" v2 onsets (prob >= 0.3) searched within
+/-1.0 s of the 1-D predicted arrival; then p1_cal's fit, split-half check, sanity numbers and lag (2 and 4.5 Hz).
Run from experiments/exploratory/GCAL with SEISBENCH_CACHE_ROOT: python diag/p1_cal_picker.py <work dir>
CAL_FC=<Hz> (candidate filter, default p1_cal.FC) and R_FIX=1 (wide grid restricted to r = 1) for §13.4;
PICK_WIN=<s> (default 1.0) and WIDE=1 (attenuation grid GC.ATT_GRID_WIDE) for §13.2; output "_w<s>_wide"."""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import obspy, torch
import seisbench.models as sbm
import p1_cal as P
torch.set_num_threads(4)
pn = sbm.PhaseNet.from_pretrained("original", version_str="2", update=False)
E, names, STA, model = P.load(a[0])
ns = len(names)
import os
PW = float(os.environ.get("PICK_WIN", "1.0")); WIDE = os.environ.get("WIDE") == "1"
RFIX = os.environ.get("R_FIX") == "1"
if "CAL_FC" in os.environ:
    P.FC = float(os.environ["CAL_FC"])
TAG = "" if (PW == 1.0 and not WIDE and not RFIX) else f"_w{PW:g}" + ("_wide" if WIDE else "") + ("_r1" if RFIX else "") + ("" if "CAL_FC" not in os.environ else f"_fc{P.FC:g}")
if RFIX:
    from ttmt import gcal as GC
    _fa1 = GC.fit_attenuation
    GC.fit_attenuation = lambda *x, **k: _fa1(*x, **(k | {"grid": tuple(g for g in GC.ATT_GRID_WIDE if g[3] == 1.0)}))
elif WIDE:
    from ttmt import gcal as GC
    _fa = GC.fit_attenuation
    GC.fit_attenuation = lambda *x, **k: _fa(*x, **(k | {"grid": GC.ATT_GRID_WIDE}))
n_an = n_pk = 0
for e in E:
    tt = P.G._tt(model, e["x"], STA)
    pick = np.full((ns, 2), np.nan)
    for k in range(ns):
        if not e["have"][k]:
            continue
        st = obspy.Stream([obspy.Trace(e["seg"][k, c].astype(np.float32),
                                       header=dict(network="CI", station="X", channel="HH" + ch, sampling_rate=100.0,
                                                   starttime=obspy.UTCDateTime(e["a0"]))) for c, ch in enumerate("ENZ")])
        ann = pn.annotate(st)
        for b, ph in enumerate("PS"):
            tr = ann.select(channel=f"PhaseNet_{ph}")
            if not tr:
                continue
            tr = tr[0]; d = tr.data; t0 = tr.stats.starttime.timestamp; fs = tr.stats.sampling_rate
            tp = e["te"] + tt[b, k]
            j0, j1 = int((tp - PW - t0) * fs), int((tp + PW - t0) * fs) + 1
            if j0 < 0 or j1 > len(d):
                continue
            j = j0 + int(np.argmax(d[j0:j1]))
            if d[j] >= 0.3:
                pick[k, b] = t0 + j / fs
    n_an += int(np.isfinite(e["arr"]).sum()); n_pk += int(np.isfinite(pick).sum())
    e["arr"] = pick
out = {"picks_analyst": n_an, "picks_picker": n_pk, "lag_2hz": P.lag(E, 2.0), "lag_cand_fc": P.lag(E, P.FC), "cand_fc": P.FC}
rc, rr = P.rows_for(E, P.FC, STA, model), P.rows_for(E, P.FC_RAY, STA, model)
F = P.fit(rc, ns, STA, model)
g = F["c4"].reshape(2, ns, 3)[:, :, 0]
out |= {"p3": [float(x) for x in F["p3"]], "gain_range": [float(g.min()), float(g.max())],
        "gains_S": {s: float(g[1, i]) for i, s in enumerate(names)}, "gains_P": {s: float(g[0, i]) for i, s in enumerate(names)},
        "delays": {s: [float(x) for x in F["delays"][i]] for i, s in enumerate(names)},
        "max_abs_delay": float(np.abs(F["delays"]).max()), "converged": F["converged"],
        "sane_registered": bool(P.GAIN_BOUNDS[0] <= g.min() and g.max() <= P.GAIN_BOUNDS[1]
                                and np.all(np.abs(F["delays"]) < P.DELAY_MAX) and F["converged"]),
        "split": P.split_check(rc, rr, ns, STA, model)}
print(json.dumps(out, indent=1, default=float))
json.dump(out, open(f"diag/p1_cal_picker{TAG}.json", "w"), indent=1, default=float)
