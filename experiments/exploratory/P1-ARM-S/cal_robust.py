"""ARM-S-CAL stage A2-robustness (cal_card.md), exploration seeds 980-989 only. Thresholds fixed from stage A
(A0 144.9, A2 -430.4: the thr giving <= 0.05 per block at the generator's mismatch on seeds 990-999). The pulse
mismatch is scaled by a level s: centre frequency x exp(s * U[ln 0.7, ln 1.4]), phase rotation U[-45 s, 45 s] deg
(s = 1 is the generator of M6-CAL and control 3; s = 0 matched). Per variant and level: false-split scenes in C1
and C3 (20 per seed, 200 per block) and pair recall (2 pairs per seed and dtau, 20 per dtau).

    python cal_robust.py > cal_robust_out.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import dataclasses  # noqa: E402
import multiprocessing as mp  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy.signal import hilbert  # noqa: E402

import cal_stageA as SA  # noqa: E402
from ttmt.p1.arm_s import split_one  # noqa: E402
from ttmt.v2 import m6  # noqa: E402

C, RC = SA.C, SA.RC
SEEDS = tuple(range(980, 990))
NSC, NPR = 20, 2
LEVELS = (0.5, 1.0, 1.5, 2.0)
THR = {"A0": 144.9, "A2": -430.4}
LEVEL = [1.0]
_RIC0 = C._RIC0


def ricker(t, fc):
    if not C.MODE["mismatch"]:
        return _RIC0(t, fc)
    r, s = C.MODE["rng"], LEVEL[0]
    w = _RIC0(t, fc * np.exp(s * r.uniform(np.log(0.7), np.log(1.4))))
    ph = np.deg2rad(r.uniform(-45.0 * s, 45.0 * s))
    return np.cos(ph) * w + np.sin(ph) * np.imag(hilbert(w))


C.S.ricker = ricker


def cfg(v):
    return dataclasses.replace(SA.cfg(v), thr=THR[v])


def job_neg(args):
    v, s, kind, sd, c = args
    LEVEL[0] = s
    srcs, Y, q = C._scene((sd, {"C1": 7, "C3": 8}[kind], c), kind, True)
    seeds = [(np.asarray(x[0], float), float(x[1])) for x in srcs]
    return any(split_one(C.E, Y, q, C.LAG, seeds, j, cfg(v))["split"] for j in range(len(seeds)))


def job_pair(args):
    v, s, sd, c, d = args
    LEVEL[0] = s
    srcs, Y, q = C._scene((sd, int(100 * d), c), "pair", True, d, C.J.STRATA["near"])
    seed = ((np.asarray(srcs[0][0]) + np.asarray(srcs[1][0])) / 2, (srcs[0][1] + srcs[1][1]) / 2)
    r = split_one(C.E, Y, q, C.LAG, [seed], 0, cfg(v))
    return bool(r["split"] and len(m6.hits_loctv(r["atoms"], srcs)) == 2)


def main():
    t0 = time.time()
    print(f"ARM-S-CAL robustness; exploration seeds {SEEDS[0]}-{SEEDS[-1]}; thr {THR}; levels {LEVELS}", flush=True)
    with mp.Pool(4) as pool:
        for s in LEVELS:
            for v in ("A0", "A2"):
                rates = []
                for kind in ("C1", "C3"):
                    out = pool.map(job_neg, [(v, s, kind, sd, c) for sd in SEEDS for c in range(NSC)], chunksize=2)
                    k, n = sum(out), len(out)
                    lo, hi = C.cp(k, n)
                    rates.append(k / n)
                    print(f"s {s} {v} {kind}: false-split scenes {k}/{n} = {k / n:.3f} [{lo:.3f}, {hi:.3f}]", flush=True)
                rec = []
                for d in RC.DTAUS:
                    rec.append(pool.map(job_pair, [(v, s, sd, c, d) for sd in SEEDS for c in range(NPR)], chunksize=1))
                tot = sum(sum(x) for x in rec)
                print(f"s {s} {v} pairs: recall " + " / ".join(f"{np.mean(x):.2f}" for x in rec)
                      + f"; pooled {tot}/{sum(len(x) for x in rec)}; max(C1, C3) {max(rates):.3f}; {time.time() - t0:.0f} s",
                      flush=True)


if __name__ == "__main__":
    main()
