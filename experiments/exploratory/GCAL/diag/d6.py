import sys, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from d1lib import *
for sid in SETS:
    man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA); S = list(src)
    Gs = [OP["ray_fs"](src[s][0][0], STA, model) for s in S]; gs = [src[s][0][1] for s in S]
    c = fit_gains(Gs, gs, ns)[::3].reshape(2, ns)
    print(sid, "stations", man["stations"]); print("  P gains", np.round(c[0], 2)); print("  S gains", np.round(c[1], 2))
    print("  median |S|/|P| gain ratio", round(float(np.median(np.abs(c[1]) / np.maximum(np.abs(c[0]), 1e-9))), 2), "negatives:", int((c < 0).sum()), "of", c.size)
