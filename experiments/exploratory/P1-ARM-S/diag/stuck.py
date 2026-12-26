# P1-ARM-S-AUDIT step 2 follow-up (descriptive): for the 40 clean C3 scenes as run (not snapped), relative RSS of the
# seeds-only lattice fit (the first joint_refit of split_one) against the split scenes of audit2_out.txt.
# Run from P1-ARM-S/: python diag/stuck.py > diag/stuck_out.txt
import sys; sys.path.insert(0, '.')
import multiprocessing as mp
import numpy as np, run_audit2 as A
import ttmt.p1.arm_s as S
C = A.C
SPLIT = {0, 1, 4, 7, 15, 17, 19, 20, 28, 31, 39}          # audit2_out.txt, "as run"
def job(c):
    srcs, Y, q = A.RA._with(1e4, lambda: A.scene(c, False))
    res = []
    orig = S.joint_refit
    def jr(Y_, atoms, *a, **k):
        out = orig(Y_, atoms, *a, **k); res.append(out[2]); return out
    S.joint_refit = jr
    S.split_one(C.E, Y, q, C.LAG, [(np.asarray(s[0], float), float(s[1])) for s in srcs], 0, S.ArmSConfig(thr=np.inf, moves=0))
    return res[0] / float((Y ** 2).sum())
if __name__ == "__main__":
    with mp.Pool(4) as p:
        rel = np.array(p.map(job, range(40)))
    sp = np.array([c in SPLIT for c in range(40)])
    for c in range(40):
        print(f"scene {c:2d} split {int(sp[c])} seeds-only relative RSS {rel[c]:.2e}")
    for lim in (1e-5, 1e-4):
        st = rel > lim
        print(f"stuck (rel > {lim:g}): {st.sum()}/40; split scenes stuck {np.sum(st & sp)}/{sp.sum()}; "
              f"non-split scenes stuck {np.sum(st & ~sp)}/{(~sp).sum()}")
