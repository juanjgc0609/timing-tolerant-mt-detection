"""p1_cal_card §12.3 (review of 013af77, point A): probability that lag_confirm's rule passes with n events when the
true lag equals the fixed value, by subsampling the 550 already measured (PhaseNet onsets, R1 estimator as
diag/lag_r1_ridgecrest.py). 400 subsamples per n, 400 bootstrap draws each, default_rng(20261232).
Run from experiments/exploratory/GCAL with SEISBENCH_CACHE_ROOT: python diag/lag_power.py <work dir>
LAG_FC=<Hz> LAG_FIX=P,S for another filter (output "_fc<Hz>"); default 2.0 and 0.125,0.19."""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
src = open("diag/lag_picker_ridgecrest.py").read()
ns = dict(globals())
exec(src[src.index("import obspy, torch"):src.index("E, names, STA, model = P.load(a[0])")], ns)
import os
FC = float(os.environ.get("LAG_FC", "2.0")); TAG = "" if FC == 2.0 else f"_fc{FC:g}"
ns["E"], ns["names"], ns["STA"], ns["model"] = P.load(a[0]); ns["DROP"] = set()
exec(src[src.index("off = [[], []]"):src.index("rng = np.random.default_rng(20261231)")], ns)
est = open("diag/lag_r1_ridgecrest.py").read()
exec(est[est.index("rows = []"):est.index("def lag_of")].replace('P.front(e["seg"], 2.0, e["have"])', f'P.front(e["seg"], {FC}, e["have"])'), ns)            # per-event {(k, b): (d, Eg, t)}
ev = [[(k, b, r[(k, b)][0]) for (k, b) in r] for r in ns["rows"]]
nst = len(ns["names"])

def lag(sel):
    out = []
    for b in range(2):
        per = [[] for _ in range(nst)]
        for i in sel:
            for k, bb, d in ev[i]:
                if bb == b:
                    per[k].append(d)
        out.append(float(np.median([np.median(v) for v in per if len(v) >= 3])))
    return out

FIX = tuple(float(x) for x in os.environ.get("LAG_FIX", "0.125,0.19").split(","))
full = lag(range(len(ev)))
rng = np.random.default_rng(20261232)
res = {"full": full, "fixed": FIX, "by_n": {}}
for n in [int(x) for x in os.environ.get("LAG_NS", "150,250,350,450,550").split(",")]:
    ok = np.zeros((400, 2), bool)
    for s in range(400):
        sub = rng.choice(len(ev), n, replace=False)
        m = lag(sub)
        bs = np.array([lag(rng.choice(sub, n)) for _ in range(400)])
        lo, hi = np.quantile(bs, 0.025, 0), np.quantile(bs, 0.975, 0)
        ok[s] = [abs(m[b] - FIX[b]) <= 0.03 and lo[b] >= FIX[b] - 0.05 and hi[b] <= FIX[b] + 0.05 for b in range(2)]
    res["by_n"][n] = {"P": float(ok[:, 0].mean()), "S": float(ok[:, 1].mean()), "both": float(ok.all(1).mean())}
    print(n, res["by_n"][n], flush=True)
json.dump(res, open(f"diag/lag_power{TAG}.json", "w"), indent=1)
