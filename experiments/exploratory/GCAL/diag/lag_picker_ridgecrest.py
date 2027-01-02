"""p1_cal_card §11 (declared before running): R1's lag estimator (as in diag/lag_r1_ridgecrest.py) with the picker
onset in place of the analyst pick. Picker: seisbench PhaseNet "original" (v2 weights, the comparators' / P1 picker),
run on each station's 90 s window (E, N, Z at 100 Hz). Picker onset = time of the phase-probability maximum within
±0.5 s of the analyst pick, kept when >= 0.3. Also: median picker - analyst offset per phase with 95 % bootstrap CI.
Run from experiments/exploratory/GCAL with SEISBENCH_CACHE_ROOT holding the weights:
    python diag/lag_picker_ridgecrest.py <work dir> [STATION ...]
LAG_FC=<Hz> (default 2.0) sets the matched filter of the estimator (output name gets "_fc<Hz>" when not 2).
Stations named after the work dir are left out (review of 316da57: S lag without TOW2); the output name gets
"_without_<stations>"."""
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
import os
FC = float(os.environ.get("LAG_FC", "2.0"))
DROP = set(a[1:]); TAG = ("" if not DROP else "_without_" + "_".join(sorted(DROP))) + ("" if FC == 2.0 else f"_fc{FC:g}")
off = [[], []]
for e in E:
    pick = np.full_like(e["arr"], np.nan)
    for k in range(len(names)):
        if names[k] in DROP or not e["have"][k] or not np.isfinite(e["arr"][k]).any():
            continue
        st = obspy.Stream([obspy.Trace(e["seg"][k, c].astype(np.float32),
                                       header=dict(network="CI", station="X", channel="HH" + ch, sampling_rate=100.0,
                                                   starttime=obspy.UTCDateTime(e["a0"])))
                           for c, ch in enumerate("ENZ")])
        ann = pn.annotate(st)
        for b, ph in enumerate("PS"):
            t = e["arr"][k, b]
            tr = ann.select(channel=f"PhaseNet_{ph}")
            if not np.isfinite(t) or not tr:
                continue
            tr = tr[0]; d = tr.data; t0 = tr.stats.starttime.timestamp; fs = tr.stats.sampling_rate
            j0, j1 = int((t - 0.5 - t0) * fs), int((t + 0.5 - t0) * fs) + 1
            if j0 < 0 or j1 > len(d):
                continue
            j = j0 + int(np.argmax(d[j0:j1]))
            if d[j] >= 0.3:
                pick[k, b] = t0 + j / fs
                off[b].append(pick[k, b] - t)
    e["arr"] = pick
rng = np.random.default_rng(20261231)
offs = {ph: {"median_s": float(np.median(off[b])), "n": len(off[b]),
             "ci95": np.quantile([np.median(rng.choice(off[b], len(off[b]))) for _ in range(2000)], [0.025, 0.975]).tolist()}
        for b, ph in enumerate("PS")}
src = open("diag/lag_r1_ridgecrest.py").read()
body = src[src.index("rows = []"):src.index("print(json.dumps(res")].replace('P.front(e["seg"], 2.0, e["have"])', 'P.front(e["seg"], FC, e["have"])')
assert FC == 2.0 or "P.front(e[\"seg\"], FC" in body
ns = dict(globals()); exec(body, ns)
res = ns["res"]; res["picker_minus_analyst"] = offs; res["reference"] = "PhaseNet original v2 onset"; res["left_out"] = sorted(DROP); res["fc"] = FC
print(json.dumps(res, indent=1))
json.dump(res, open(f"diag/lag_picker_ridgecrest{TAG}.json", "w"), indent=1)
