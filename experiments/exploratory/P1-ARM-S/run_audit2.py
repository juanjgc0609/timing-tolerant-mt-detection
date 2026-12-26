"""P1-ARM-S-AUDIT step 2 (audit.md): diagnosis of the clean C3 splits (11/40, matched pulses, SNR 1e4), same 40
scenes. Per scene, the gain of arm S's test for each seed:
  as run   : split_one as in step 1 (must reproduce 11/40)
  conv     : the one-event alternative alternated 30 rounds instead of 3 (convergence of the null)
  snapped  : the scene regenerated with every true source moved to its nearest lattice node (same random stream),
             as run. The neighbours then fit exactly in both hypotheses.

    python run_audit2.py > audit2_out.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import multiprocessing as mp  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import run_audit as RA  # noqa: E402
from ttmt.p1 import arm_s  # noqa: E402
from ttmt.v2 import m6  # noqa: E402

C, RC, SEED = RA.C, RA.RC, RA.SEED
N = RA.NCLEAN
_F1 = m6.free_one_event_joint


def scene(c, snap):
    key = (SEED, 8, c)
    r = np.random.default_rng(key)
    C.MODE["mismatch"], C.MODE["rng"] = False, np.random.default_rng(list(key) + [99])
    srcs = C.MB.null_scene(r, "C3")
    if snap:
        srcs = [[C.E.XN[int(np.argmin(np.linalg.norm(C.E.XN - np.asarray(s[0])[None], axis=1)))].copy()] + list(s[1:])
                for s in srcs]
    Y, q, _F = C.J.scene(r, C.STA, srcs, C.ZSD)
    return srcs, Y, q


def job(args):
    var, c = args
    arm_s.free_one_event_joint = (lambda *a, **k: _F1(*a, **dict(k, rounds=30))) if var == "conv" else _F1
    srcs, Y, q = RA._with(1e4, lambda: scene(c, var == "snapped"))
    seeds = [(np.asarray(s[0], float), float(s[1])) for s in srcs]
    rs = [arm_s.split_one(C.E, Y, q, C.LAG, seeds, j, RC.CFG) for j in range(len(seeds))]
    return any(r["split"] for r in rs), [r["gain"] for r in rs]


def main():
    t0 = time.time()
    print(f"P1-ARM-S-AUDIT step 2; seed {SEED}, clean C3 (matched, SNR 1e4), {N} scenes", flush=True)
    with mp.Pool(4) as pool:
        for var in ("as run", "conv", "snapped"):
            out = pool.map(job, [(var, c) for c in range(N)], chunksize=1)
            k = sum(o[0] for o in out)
            g = np.array([max([x for x in o[1] if x is not None] or [-np.inf]) for o in out])
            print(f"{var:8s}: split scenes {k}/{N}; largest gain per scene median {np.median(g):.1f}, "
                  f"max {np.max(g):.1f}; scenes split: {[c for c, o in enumerate(out) if o[0]]}", flush=True)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
