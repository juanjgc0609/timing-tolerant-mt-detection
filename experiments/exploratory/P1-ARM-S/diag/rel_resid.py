# P1-ARM-S-AUDIT step 2 follow-up (descriptive): relative residual of the lattice fit of the true sources seeded at
# the truth, sources snapped to nodes, matched pulses, SNR 1e4 (C1 and C3, scenes 0-4). Run from P1-ARM-S/:
# python diag/rel_resid.py > diag/rel_resid_out.txt
import sys; sys.path.insert(0, '.')
import numpy as np, run_audit2 as A
from ttmt.p1 import arm_s
from ttmt.v2 import m6
C = A.C
def scene(kind, c):
    key = (A.SEED, {"C1": 7, "C3": 8}[kind], c)
    r = np.random.default_rng(key)
    C.MODE["mismatch"], C.MODE["rng"] = False, np.random.default_rng(list(key) + [99])
    srcs = C.MB.null_scene(r, kind)
    srcs = [[C.E.XN[int(np.argmin(np.linalg.norm(C.E.XN - np.asarray(s[0])[None], axis=1)))].copy()] + list(s[1:]) for s in srcs]
    Y, q, _F = C.J.scene(r, C.STA, srcs, C.ZSD)
    return srcs, Y, q
for kind in ("C1", "C3"):
    for c in range(5):
        srcs, Y, q = A.RA._with(1e4, lambda: scene(kind, c))
        cfg = A.RC.CFG
        r = arm_s.split_one(C.E, Y, q, C.LAG, [(np.asarray(s[0], float), float(s[1])) for s in srcs], 0,
                            arm_s.ArmSConfig(thr=np.inf, moves=0))
        # joint fit of the seeds alone, as split_one does first
        import ttmt.p1.arm_s as S
        res = []
        orig = S.joint_refit
        def jr(Y_, atoms, *a, **k):
            out = orig(Y_, atoms, *a, **k); res.append((len(atoms), out[2])); return out
        S.joint_refit = jr
        S.split_one(C.E, Y, q, C.LAG, [(np.asarray(s[0], float), float(s[1])) for s in srcs], 0, arm_s.ArmSConfig(thr=np.inf, moves=0))
        S.joint_refit = orig
        print(f"{kind} scene {c}: seeds-only lattice fit relative RSS {res[0][1] / float((Y ** 2).sum()):.2e} (RSS {res[0][1]:.3g}); gain of seed 0 {r['gain']}")
