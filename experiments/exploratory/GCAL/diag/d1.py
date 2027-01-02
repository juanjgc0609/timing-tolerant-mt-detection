"""per source: f of straight / ray / ray_fs and the polarisation ceiling with the 1-D ray directions (any amplitude per
arrival: P along the arriving ray, S in the plane perpendicular to it); unweighted g, 2-20 Hz peak vectors."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from d1lib import *
for sid in SETS:
    man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA)
    print(sid, "sources", len(src), "instances", sum(len(v) for v in src.values()), "ns", ns)
    ceil = []
    for s, L in src.items():
        x, g = L[0][:2]
        fs_ = {k: f(basis(OP[k](x, STA, model)), g) for k in OP}
        dirs = ray_directions(x, STA, model); gp = g.reshape(2, ns, 3)
        nrP, nrS = dirs["P"][2], dirs["S"][2]
        eP, eS = (gp[0] ** 2).sum(), (gp[1] ** 2).sum()
        aP = sum(float(gp[0, i] @ nrP[i]) ** 2 for i in range(ns))
        pS = sum(float(gp[1, i] @ gp[1, i] - (gp[1, i] @ nrS[i]) ** 2) for i in range(ns))
        ceil.append(aP + pS)
        print(f"  {s:26s} f s/r/fs {fs_['straight']:.2f}/{fs_['ray']:.2f}/{fs_['ray_fs']:.2f} | P energy {eP:.2f} | P along ray "
              f"{aP/max(eP,1e-12):.2f} | S perp ray {pS/max(eS,1e-12):.2f} | polarisation ceiling {aP+pS:.2f}")
    print(f"  median polarisation ceiling {np.median(ceil):.2f}")
