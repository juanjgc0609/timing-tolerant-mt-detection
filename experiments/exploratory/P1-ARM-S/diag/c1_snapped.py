# P1-ARM-S-AUDIT step 2 follow-up (descriptive): C1 scenes (seed 20261207, key 7), matched pulses, SNR 1e4, sources
# snapped to nodes, arm S as configured (moves 2). Separates pulse-shape residuals of the generator (any scene) from
# overlap effects (C3 only). Run from P1-ARM-S/: python diag/c1_snapped.py > diag/c1_snapped_out.txt
import sys; sys.path.insert(0, '.')
import multiprocessing as mp
import numpy as np, run_audit2 as A
import ttmt.p1.arm_s as S
C = A.C
def scene(c):
    key = (A.SEED, 7, c)
    r = np.random.default_rng(key)
    C.MODE["mismatch"], C.MODE["rng"] = False, np.random.default_rng(list(key) + [99])
    srcs = C.MB.null_scene(r, "C1")
    srcs = [[C.E.XN[int(np.argmin(np.linalg.norm(C.E.XN - np.asarray(s[0])[None], axis=1)))].copy()] + list(s[1:]) for s in srcs]
    Y, q, _F = C.J.scene(r, C.STA, srcs, C.ZSD)
    return srcs, Y, q
def job(c):
    srcs, Y, q = A.RA._with(1e4, lambda: scene(c))
    r = S.split_one(C.E, Y, q, C.LAG, [(np.asarray(s[0], float), float(s[1])) for s in srcs], 0, A.RC.CFG)
    return r["split"], r["gain"]
if __name__ == "__main__":
    with mp.Pool(4) as p:
        out = p.map(job, range(20))
    g = np.array([o[1] for o in out])
    print(f"C1 snapped clean, moves 2: split {sum(o[0] for o in out)}/20; gains median {np.median(g):.1f}, min {g.min():.1f}, max {g.max():.1f}")
