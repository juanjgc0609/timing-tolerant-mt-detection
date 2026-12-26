"""P1-ARM-S-AUDIT step 3 (audit.md): seeds started at their true block times (oracle), same scenes.
  clean-snapped C3 (40 scenes, matched, SNR 1e4, sources on nodes): as run 35/40 (step 2)
  base C3 (200 scenes, mismatched, SNR 12, control 3's scenes): as run 27/200
  base C1 (200 scenes): as run 14/200
Oracle: the seed atoms (not the second atom) get anchor = T = the generator's block times (``S.field``), bound 2.
Also the seeds-only joint-fit RSS (first ``joint_refit`` of ``split_one``) as run and with the oracle.

    python run_audit3.py > audit3_out.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import multiprocessing as mp  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import run_audit2 as A2  # noqa: E402
from ttmt.p1 import arm_s  # noqa: E402

RA, C, RC, SEED = A2.RA, A2.C, A2.RC, A2.SEED
_ATOM, _JR = arm_s._atom, arm_s.joint_refit


def run(srcs, Y, q, oracle):
    seeds = [(np.asarray(s[0], float), float(s[1])) for s in srcs]
    tr = [np.asarray(C.S.field(C.STA, *s)[2], float) / C.S.DT for s in srcs]
    first = []
    out = []
    for j in range(len(seeds)):
        cnt = [0]

        def atom(*a, **k):
            at = _ATOM(*a, **k)
            if oracle and cnt[0] < len(seeds):
                at["T"], at["anchor"] = tr[cnt[0]].copy(), tr[cnt[0]].copy()
                at["bound"] = np.full(at["T"].shape, 2.0)
            cnt[0] += 1
            return at

        def jr(Y_, atoms, *a, **k):
            r = _JR(Y_, atoms, *a, **k)
            if len(first) == 0:
                first.append(r[2])
            return r
        arm_s._atom, arm_s.joint_refit = atom, jr
        try:
            out.append(arm_s.split_one(C.E, Y, q, C.LAG, seeds, j, RC.CFG))
        finally:
            arm_s._atom, arm_s.joint_refit = _ATOM, _JR
    return any(r["split"] for r in out), first[0] / float((Y ** 2).sum())


def job(args):
    block, oracle, c = args
    if block == "clean-snapped C3":
        srcs, Y, q = RA._with(1e4, lambda: A2.scene(c, True))
    else:
        kind = block.split()[1]
        srcs, Y, q = C._scene((SEED, {"C1": 7, "C3": 8}[kind], c), kind, True)
    return run(srcs, Y, q, oracle)


def main():
    t0 = time.time()
    print(f"P1-ARM-S-AUDIT step 3; seed {SEED}; thr {RC.CFG.thr}", flush=True)
    with mp.Pool(4) as pool:
        for block, n in (("clean-snapped C3", 40), ("base C3", 200), ("base C1", 200)):
            for oracle in (False, True):
                out = pool.map(job, [(block, oracle, c) for c in range(n)], chunksize=1)
                k = sum(o[0] for o in out)
                lo, hi = C.cp(k, n)
                rel = np.array([o[1] for o in out])
                print(f"{block:16s} {'oracle seed times' if oracle else 'as run           '}: false-split scenes {k}/{n} "
                      f"[{lo:.3f}, {hi:.3f}]; seeds-only relative RSS median {np.median(rel):.2e}, max {rel.max():.2e}",
                      flush=True)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
