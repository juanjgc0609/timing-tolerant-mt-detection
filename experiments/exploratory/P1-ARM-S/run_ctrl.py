"""P1-ARM-S control 3 of the P1 card (card.md here): arm S's M6 test (``ttmt.p1.arm_s.split_one``) on known-truth
generator pairs in the configuration of M6-CAL step 3 (its generator, engine and lattice; near stratum, SNR 12,
mismatched pulses, thr 23.8, near_km 10), seeded with one merged detection per pair (midpoint of the two sources in
epicentre and origin time, as a comparator that merged the pair). Pair recall per separation = the test passes and
the two atoms hit both sources under LOC+T-V (``m6.hits_loctv``). Negative: one-source scenes (C1) seeded at the
true source, and scenes with neighbours (C3: target + overlapping neighbour + isolated source, M6-BIAS) seeded at
the three true sources; a scene with any split is a false-split scene (criterion: card.md, pending the owner).

    python run_ctrl.py > ctrl_out.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import importlib.util  # noqa: E402
import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
_argv, sys.argv = sys.argv, [sys.argv[0]]
spec = importlib.util.spec_from_file_location("m6cal", HERE.parent / "M6-CAL" / "run.py")
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
sys.argv = _argv
from ttmt.p1.arm_s import ArmSConfig, split_one  # noqa: E402
from ttmt.v2 import m6  # noqa: E402

SEED = 20261207                      # new seed (M6-CAL step 3 used 20261110)
NPAIR, NNEG = 20, 200
DTAUS = (0.1, 0.25, 0.5, 1.0)
M6CAL = {0.1: 0.65, 0.25: 0.80, 0.5: 1.00, 1.0: 1.00}      # m6 near-pair recall, run_op10_out.txt
CFG = ArmSConfig(thr=23.8, near_km=10.0)


def job_pair(args):
    c, dtau = args
    srcs, Y, q = C._scene((SEED, int(100 * dtau), c), "pair", True, dtau, C.J.STRATA["near"])
    seed = ((np.asarray(srcs[0][0]) + np.asarray(srcs[1][0])) / 2, (srcs[0][1] + srcs[1][1]) / 2)
    r = split_one(C.E, Y, q, C.LAG, [seed], 0, CFG)
    return r["split"], (r["split"] and len(m6.hits_loctv(r["atoms"], srcs)) == 2), r["gain"]


def job_neg(args):
    kind, c = args
    srcs, Y, q = C._scene((SEED, {"C1": 7, "C3": 8, "C1s": 9}[kind], c), "C3" if kind == "C3" else "C1", True)
    seeds = [(np.asarray(s[0], float), float(s[1])) for s in srcs]
    if kind == "C1s":                    # seed displaced inside LOC+T: radius U[0, 3] km, time N(0, 0.2 s) clipped to +-0.5 s
        r = np.random.default_rng([SEED, 9, c, 1])
        ang, rad = r.uniform(0, 2 * np.pi), r.uniform(0.0, 3.0)
        seeds = [(x + rad * np.array([np.cos(ang), np.sin(ang), 0.0]), t + float(np.clip(r.normal(0.0, 0.2), -0.5, 0.5)))
                 for x, t in seeds]
    rs = [split_one(C.E, Y, q, C.LAG, seeds, j, CFG) for j in range(len(seeds))]
    return any(r["split"] for r in rs)


def main():
    t0 = time.time()
    print(f"P1-ARM-S control 3; seed {SEED}; {NPAIR} near pairs per separation; thr {CFG.thr}, near_km {CFG.near_km}",
          flush=True)
    ok_all = True
    with mp.Pool(4) as pool:
        for d in DTAUS:
            out = pool.map(job_pair, [(c, d) for c in range(NPAIR)], chunksize=1)
            rec = np.mean([o[1] for o in out])
            need = M6CAL[d] - 0.10
            ok_all &= rec >= need - 1e-12
            print(f"dtau {d:.2f} s: split {np.mean([o[0] for o in out]):.2f}, pair recall {rec:.2f} (pass >= {need:.2f}: "
                  f"{'PASSES' if rec >= need - 1e-12 else 'FAILS'}); median gain "
                  f"{np.median([o[2] for o in out if o[2] is not None]):.1f}", flush=True)
        print(f"CONTROL 3, generator part (pair recall): {'PASSES' if ok_all else 'FAILS'}", flush=True)
        ok_neg = True
        for kind, ref in (("C1", "6/200"), ("C3", "10/200"), ("C1s", "none")):
            k = sum(pool.map(job_neg, [(kind, c) for c in range(NNEG)], chunksize=1))
            hi = C.cp(k, NNEG)[1]
            ok_neg &= hi <= 0.10
            print(f"false splits {kind} (seeded at the truth): {k}/{NNEG} scenes, 95 % CP upper bound {hi:.3f} "
                  f"(pass <= 0.10: {'PASSES' if hi <= 0.10 else 'FAILS'}; M6-CAL step 3 fresh {ref})", flush=True)
    print(f"FALSE-SPLIT CRITERION: {'PASSES' if ok_neg else 'FAILS'}")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
