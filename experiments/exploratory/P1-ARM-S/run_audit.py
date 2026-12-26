"""P1-ARM-S-AUDIT (audit.md here): known-truth audit of the false splits of control 3 (rule 39), on the spent seed of
control 3 (20261207, same scene keys), descriptive. Variants of arm S's test on the same scenes:
  base   : as control 3 (moves 2, mismatched pulses)            -> must reproduce 14 / 27 / pair recall
  nomove : moves 0                                               -> the move step's share
  match  : matched pulses (data pulse = model pulse), moves 2    -> the pulse-mismatch share
  clean  : matched pulses, SNR 1e4 (noise ~0), moves 2           -> implementation check: no gain above thr
Per scene: the largest gain over the tests, and for split scenes the distances of both atoms to the true source.

    python run_audit.py > audit_out.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import dataclasses  # noqa: E402
import multiprocessing as mp  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import run_ctrl as RC  # noqa: E402
from ttmt.p1.arm_s import split_one  # noqa: E402
from ttmt.v2 import m6  # noqa: E402

C, SEED = RC.C, RC.SEED
VARIANTS = {"base": (2, True, None), "nomove": (0, True, None), "match": (2, False, None), "clean": (2, False, 1e4)}
NNEG, NCLEAN = 200, 40


def _with(snr, f):
    s0 = C.J.SNR
    if snr is not None:
        C.J.SNR = snr
    try:
        return f()
    finally:
        C.J.SNR = s0


def job_neg(args):
    var, kind, c = args
    moves, mism, snr = VARIANTS[var]
    cfg = dataclasses.replace(RC.CFG, moves=moves)
    srcs, Y, q = _with(snr, lambda: C._scene((SEED, {"C1": 7, "C3": 8}[kind], c), kind, mism))
    seeds = [(np.asarray(s[0], float), float(s[1])) for s in srcs]
    rs = [split_one(C.E, Y, q, C.LAG, seeds, j, cfg) for j in range(len(seeds))]
    g = [r["gain"] for r in rs if r["gain"] is not None]
    d = []
    for j, r in enumerate(rs):
        if r["split"]:
            x0, t0 = np.asarray(srcs[j][0], float), float(srcs[j][1])
            d += [(float(np.linalg.norm(np.asarray(a["x"]) - x0)), abs(float(a["tau"]) - t0)) for a in r["atoms"]]
    return any(r["split"] for r in rs), (max(g) if g else -np.inf), d


def job_pair(args):
    var, c, dtau = args
    moves, mism, snr = VARIANTS[var]
    cfg = dataclasses.replace(RC.CFG, moves=moves)
    srcs, Y, q = _with(snr, lambda: C._scene((SEED, int(100 * dtau), c), "pair", mism, dtau, C.J.STRATA["near"]))
    seed = ((np.asarray(srcs[0][0]) + np.asarray(srcs[1][0])) / 2, (srcs[0][1] + srcs[1][1]) / 2)
    r = split_one(C.E, Y, q, C.LAG, [seed], 0, cfg)
    return r["split"] and len(m6.hits_loctv(r["atoms"], srcs)) == 2


def main():
    t0 = time.time()
    print(f"P1-ARM-S-AUDIT; seed {SEED} (spent, descriptive); thr {RC.CFG.thr}", flush=True)
    with mp.Pool(4) as pool:
        for var in VARIANTS:
            n = NCLEAN if var == "clean" else NNEG
            for kind in ("C1", "C3"):
                out = pool.map(job_neg, [(var, kind, c) for c in range(n)], chunksize=1)
                k = sum(o[0] for o in out)
                lo, hi = C.cp(k, n)
                g = np.array([o[1] for o in out])
                d = np.array([x for o in out for x in o[2]]).reshape(-1, 2)
                dd = (f"; split atoms: median distance to the true source {np.median(d[:, 0]):.1f} km, "
                      f"|dtau| {np.median(d[:, 1]):.2f} s, both within 5 km in "
                      f"{np.mean(d[:, 0] <= 5.0):.2f} of atoms") if len(d) else ""
                print(f"{var:6s} {kind}: false-split scenes {k}/{n} = {k / n:.3f} [{lo:.3f}, {hi:.3f}]; largest gain "
                      f"per scene median {np.median(g):.1f}, 90th pct {np.percentile(g, 90):.1f}, 97.5th pct "
                      f"{np.percentile(g, 97.5):.1f}{dd}", flush=True)
            if var in ("nomove", "match"):
                rec = []
                for dtau in RC.DTAUS:
                    out = pool.map(job_pair, [(var, c, dtau) for c in range(RC.NPAIR)], chunksize=1)
                    rec.append(np.mean(out))
                print(f"{var:6s} pair recall (positive control): " +
                      ", ".join(f"{d:.2f} s {r:.2f}" for d, r in zip(RC.DTAUS, rec)), flush=True)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
