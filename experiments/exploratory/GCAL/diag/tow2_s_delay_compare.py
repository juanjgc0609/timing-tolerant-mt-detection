"""p1_cal_card §13.6 (review request): why TOW2's S delay is +1.29 s in §13.3-13.5 (PhaseNet within +/-2 s of the
1-D prediction) and +0.66 to +0.80 s in PR #98 (plausible SCSN analyst S picks, ratio window). Same model
(p1_cal: realdata.pred_model, the Hadley-Kanamori 1-D) and same 550 events. Per event at TOW2: the picker S delay
(+/-2 s and +/-1 s searches), the analyst S delay, and, where the analyst S is plausible (observed S-P within
[0.8, 1.6] x predicted, #98's rule), picker - analyst; plus the second-highest PhaseNet S peak in the window.
Run from experiments/exploratory/GCAL with SEISBENCH_CACHE_ROOT: python diag/tow2_s_delay_compare.py <work dir>"""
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
k = names.index("TOW2")
rows = []
for e in E:
    if not e["have"][k]:
        continue
    tt = P.G._tt(model, e["x"], STA)
    tpS, tpP = e["te"] + tt[1, k], e["te"] + tt[0, k]
    st = obspy.Stream([obspy.Trace(e["seg"][k, c].astype(np.float32), header=dict(
        network="CI", station="X", channel="HH" + ch, sampling_rate=100.0, starttime=obspy.UTCDateTime(e["a0"])))
        for c, ch in enumerate("ENZ")])
    tr = pn.annotate(st).select(channel="PhaseNet_S")[0]
    d = tr.data; t0 = tr.stats.starttime.timestamp; fs = tr.stats.sampling_rate
    r = {"id": e["id"], "dist_km": float(np.linalg.norm(STA[k] - e["x"])), "pred_SmP": float(tt[1, k] - tt[0, k])}
    for w in (1.0, 2.0):
        j0, j1 = int((tpS - w - t0) * fs), int((tpS + w - t0) * fs) + 1
        seg = d[j0:j1]; j = int(np.argmax(seg))
        r[f"picker_d_{w:g}"] = float(t0 + (j0 + j) / fs - tpS) if seg[j] >= 0.3 else None
        r[f"picker_p_{w:g}"] = float(seg[j])
    aS, aP = e["arr"][k, 1], e["arr"][k, 0]
    r["analyst_d"] = float(aS - tpS) if np.isfinite(aS) else None
    ok = np.isfinite(aS) and np.isfinite(aP) and 0.8 <= (aS - aP) / (tt[1, k] - tt[0, k]) <= 1.6
    r["analyst_plausible"] = bool(ok)
    rows.append(r)
def med(v):
    v = [x for x in v if x is not None]
    return (float(np.median(v)), len(v)) if v else (None, 0)
pl = [r for r in rows if r["analyst_plausible"]]
out = {"n_events_with_TOW2": len(rows),
       "picker_d_2": med([r["picker_d_2"] for r in rows]), "picker_d_1": med([r["picker_d_1"] for r in rows]),
       "analyst_d_all": med([r["analyst_d"] for r in rows]), "analyst_d_plausible": med([r["analyst_d"] for r in pl]),
       "picker_d_2_on_plausible": med([r["picker_d_2"] for r in pl]),
       "picker_minus_analyst_plausible": med([r["picker_d_2"] - r["analyst_d"] for r in pl if r["picker_d_2"] is not None]),
       "hist_picker_d_2": np.histogram([r["picker_d_2"] for r in rows if r["picker_d_2"] is not None],
                                       bins=np.arange(-2.0, 2.01, 0.25))[0].tolist()}
print(json.dumps(out, indent=1))
json.dump({"summary": out, "rows": rows}, open("diag/tow2_s_delay_compare.json", "w"), indent=1)
