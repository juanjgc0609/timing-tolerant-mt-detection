"""p1_cal_card §10 (descriptive): the registered confirm_ext statistic (C4t 4.5 Hz vs best 1-D ray 4 Hz, n 550, same
sample, seeds and controls) with the S rows of TOW2 and SRT removed from BOTH methods' operators (so from S_mt of the
events and of the noise reference alike). Run from experiments/exploratory/GCAL with both TTMT_*_ROOT:
    python diag/confirm_ext_drop_ts.py <work dir> <out json>"""
import sys, types, json
work, out = sys.argv[1], sys.argv[2]
sys.argv = ["x"]; sys.path.insert(0, ".")
import numpy as np
import run as G
import os
DROP = tuple(os.environ.get("DROP_S", "TOW2,SRT").split(","))
man = json.load(open(G.ROOT / "data/manifests/synth" / f"{G.RC_SET}.json"))
names = list(man["stations"]); ns = len(names)
rows = [6 * 0 + 3 * ns + 3 * names.index(s) + c for s in DROP for c in range(3)]   # S block: rows 3 ns + 3 i + c
_m = G._margins
def _margins(ops, *a, **k):
    o = {key: np.where(np.isin(np.arange(g.shape[0]), rows)[:, None], 0.0, g) for key, g in ops.items()}
    return _m(o, *a, **k)
G._margins = _margins
import os
a = types.SimpleNamespace(select2="select2.json", confirm="confirm.json", work=work, out=out, n=550, cand_fc=float(os.environ.get("CAND_FC", "4.5")),
                          ray_fc=4.0)
G.confirm_ext_stage(a)
