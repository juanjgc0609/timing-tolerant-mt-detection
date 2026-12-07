"""P1-ARM-S control 3 of the P1 card (card.md here): arm S's M6 test (``ttmt.p1.arm_s.split_one``) on known-truth
generator pairs in the configuration of M6-CAL step 3 (its generator, engine and lattice; near stratum, SNR 12,
mismatched pulses, thr 23.8, near_km 10), seeded with one merged detection per pair (midpoint of the two sources in
epicentre and origin time, as a comparator that merged the pair). Pair recall per separation = the test passes and
the two atoms hit both sources under LOC+T-V (``m6.hits_loctv``). Negative: one-source scenes (C1) seeded at the
true source; a split is a false split.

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
NPAIR, NNEG = 20, 60
DTAUS = (0.1, 0.25, 0.5, 1.0)
M6CAL = {0.1: 0.65, 0.25: 0.80, 0.5: 1.00, 1.0: 1.00}      # m6 near-pair recall, run_op10_out.txt
CFG = ArmSConfig(thr=23.8, near_km=10.0)


def job_pair(args):
    c, dtau = args
    srcs, Y, q = C._scene((SEED, int(100 * dtau), c), "pair", True, dtau, C.J.STRATA["near"])
    seed = ((np.asarray(srcs[0][0]) + np.asarray(srcs[1][0])) / 2, (srcs[0][1] + srcs[1][1]) / 2)
    r = split_one(C.E, Y, q, C.LAG, [seed], 0, CFG)
    return r["split"], (r["split"] and len(m6.hits_loctv(r["atoms"], srcs)) == 2), r["gain"]


def job_neg(c):
    srcs, Y, q = C._scene((SEED, 7, c), "C1", True)
    r = split_one(C.E, Y, q, C.LAG, [(np.asarray(srcs[0][0]), srcs[0][1])], 0, CFG)
    return r["split"], r["gain"]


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
        neg = pool.map(job_neg, range(NNEG), chunksize=1)
    k = sum(o[0] for o in neg)
    print(f"negative (one source, seeded at the truth): {k}/{NNEG} split (descriptive; M6-CAL step 3 fresh C1 6/200)")
    print(f"CONTROL 3, generator part: {'PASSES' if ok_all else 'FAILS'}")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
