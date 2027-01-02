"""Draft P1 amendment 2, lag-sensitivity control (declared in p1_cal_card §12 before running): the Ridgecrest-lag
known-truth record of tests/test_p1_arm_d.py (P at onset + 0.125 s, S at onset + 0.19 s) read by arm D with
lag_ps = true, true - 0.06 s and true + 0.06 s. Criterion: every read hits >= 0.9 of the 3 sources; reported: the
lowest true-hit score of each read. Run from the repository root:
    python experiments/exploratory/GCAL/diag/armd_lag_sensitivity.py"""
import json, sys
from dataclasses import replace
from pathlib import Path
sys.path.insert(0, "tests")
import numpy as np
import test_p1_arm_d as T
from ttmt.p1.arm_d import ArmD
TRUE = (0.125, 0.19)
rng = np.random.default_rng(T.SEED); STA = T._network(rng); model = T.pred_model("ridgecrest_2019")
src = T._sources(rng); raw, prob = T._record(rng, STA, model, src, lags=TRUE)
res = {}
for name, d in (("true", 0.0), ("minus_0.06", -0.06), ("plus_0.06", 0.06)):
    lp = (TRUE[0] + d, TRUE[1] + d)
    det = ArmD(STA, model, cfg=replace(T.CFG, lag_ps=lp)).run(raw, 0.0, prob, 1.0 / T.FS, 0.0)
    lab, hit = T._hits(det, src)
    res[name] = {"lag_ps": lp, "hits": sorted(hit), "lowest_true_hit": float(det.s[lab >= 0].min()) if (lab >= 0).any() else None,
                 "passes": len(hit) >= 0.9 * len(src)}
res["passes"] = all(v["passes"] for v in res.values() if isinstance(v, dict))
print(json.dumps(res, indent=1))
json.dump(res, open(Path(__file__).with_suffix(".json"), "w"), indent=1)
