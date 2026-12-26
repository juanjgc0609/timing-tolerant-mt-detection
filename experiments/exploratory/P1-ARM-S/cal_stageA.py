"""ARM-S-CAL stage A (cal_card.md): variant selection on exploration seeds 990-999 only (outside every declared seed).
Mismatched pulses, SNR 12, near stratum, thr 23.8, near_km 10, as control 3. Per variant: false-split scenes in C1
and C3 (40 per seed, 400 per block) and pair recall (2 pairs per seed and dtau, 20 per dtau).

    VARIANTS=A0,A2 python cal_stageA.py > cal_stageA_out.txt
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

C = RC.C
SEEDS = tuple(range(990, 1000))
NSC, NPR = 40, 2
CFGS = {"A0": dict(), "A1": dict(reacquire=6.0), "A2": dict(shape_null=True), "A3": dict(reacquire=6.0, shape_null=True),
        "A1p": dict(reacquire=6.0, polish=3), "A3p": dict(reacquire=6.0, polish=3, shape_null=True),
        "A4": dict(multistart=True), "A4p": dict(multistart=True, reacquire=6.0, polish=3),
        "A5": dict(free_others=True), "A6": dict(varpro=True), "A6p": dict(varpro=True, reacquire=6.0, polish=3)}
VARIANTS = os.environ.get("VARIANTS", "A0,A2").split(",")


def cfg(v):
    return dataclasses.replace(RC.CFG, **CFGS[v])


def job_neg(args):
    v, kind, s, c = args
    srcs, Y, q = C._scene((s, {"C1": 7, "C3": 8}[kind], c), kind, True)
    seeds = [(np.asarray(x[0], float), float(x[1])) for x in srcs]
    rs = [split_one(C.E, Y, q, C.LAG, seeds, j, cfg(v)) for j in range(len(seeds))]
    g = [r["gain"] for r in rs if r["gain"] is not None]
    return any(r["split"] for r in rs), (max(g) if g else -np.inf)


def job_pair(args):
    v, s, c, dtau = args
    srcs, Y, q = C._scene((s, int(100 * dtau), c), "pair", True, dtau, C.J.STRATA["near"])
    seed = ((np.asarray(srcs[0][0]) + np.asarray(srcs[1][0])) / 2, (srcs[0][1] + srcs[1][1]) / 2)
    r = split_one(C.E, Y, q, C.LAG, [seed], 0, cfg(v))
    return bool(r["split"] and len(m6.hits_loctv(r["atoms"], srcs)) == 2), r["gain"]


def main():
    t0 = time.time()
    print(f"ARM-S-CAL stage A; exploration seeds {SEEDS[0]}-{SEEDS[-1]}; thr {RC.CFG.thr}; variants {VARIANTS}", flush=True)
    with mp.Pool(4) as pool:
        for v in VARIANTS:
            row = []
            for kind in ("C1", "C3"):
                out = pool.map(job_neg, [(v, kind, s, c) for s in SEEDS for c in range(NSC)], chunksize=2)
                k, n = sum(o[0] for o in out), len(out)
                g = np.array([o[1] for o in out])
                lo, hi = C.cp(k, n)
                row.append(k / n)
                print(f"{v} {kind}: false-split scenes {k}/{n} = {k / n:.3f} [{lo:.3f}, {hi:.3f}]; largest gain per scene "
                      f"p90 {np.percentile(g, 90):.1f}, p95 {np.percentile(g, 95):.1f}, p97.5 {np.percentile(g, 97.5):.1f}",
                      flush=True)
            rec, tot = [], 0
            for d in RC.DTAUS:
                out = pool.map(job_pair, [(v, s, c, d) for s in SEEDS for c in range(NPR)], chunksize=1)
                rec.append(np.mean([o[0] for o in out]))
                tot += sum(o[0] for o in out)
                gs = [o[1] for o in out if o[1] is not None]
                print(f"{v} pairs dtau {d:.2f} s: recall {rec[-1]:.2f} (n {len(out)}); median gain {np.median(gs):.1f}",
                      flush=True)
            print(f"{v} SUMMARY: max(C1, C3) false-split rate {max(row):.3f}; pooled pair recall {tot}/{len(RC.DTAUS) * len(SEEDS) * NPR}"
                  f"; {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
