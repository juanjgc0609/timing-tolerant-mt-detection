"""Arm D with default configuration: old (origin/main) vs new (GCAL operator option, off) on the known-truth record of
tests/test_p1_arm_d.py. Run from the repository root: python experiments/exploratory/GCAL/diag/armd_default_equivalence.py
<old src dir> <new src dir>. Writes armd_default_equivalence.json next to this script."""
import importlib, json, subprocess, sys
from pathlib import Path
code = r'''
import sys, json, numpy as np
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, "tests")
import test_p1_arm_d as T
from ttmt.p1.arm_d import ArmD
rng = np.random.default_rng(T.SEED); STA = T._network(rng); model = T.pred_model("ridgecrest_2019")
src = T._sources(rng); raw, prob = T._record(rng, STA, model, src)
d = ArmD(STA, model, cfg=T.CFG).run(raw, 0.0, prob, 1.0 / T.FS, 0.0)
print(json.dumps({"t": d.t.tolist(), "x": d.xyz.tolist(), "s": d.s.tolist()}))
'''
out = [json.loads(subprocess.run([sys.executable, "-c", code, p], capture_output=True, text=True, check=True).stdout)
       for p in sys.argv[1:3]]
res = {"n_det": [len(o["t"]) for o in out], "identical": out[0] == out[1]}
print(res)
json.dump(res, open(Path(__file__).with_suffix(".json"), "w"), indent=1)
