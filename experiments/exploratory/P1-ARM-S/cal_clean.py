"""ARM-S-CAL known-truth checks of every candidate (cal_card.md, rules 39-40): clean C1 (matched pulses, SNR 1e4,
seeds at the truth) and clean-snapped C3 (the same, sources on lattice nodes), 40 scenes each (exploration seeds
990-993, 10 scenes per seed), at thr 23.8. Pass: no scene split. Also the largest gain per scene.

    VARIANTS=A0,A1,A2,A3 python cal_clean.py > cal_clean_out.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import multiprocessing as mp  # noqa: E402

import numpy as np  # noqa: E402

import cal_stageA as SA  # noqa: E402
import run_audit as RA  # noqa: E402
from ttmt.p1.arm_s import split_one  # noqa: E402

C = SA.C
SEEDS, NSC = (990, 991, 992, 993), 10


def scene(kind, sd, c):
    key = (sd, {"C1": 7, "C3": 8}[kind], c)
    r = np.random.default_rng(key)
    C.MODE["mismatch"], C.MODE["rng"] = False, np.random.default_rng(list(key) + [99])
    srcs = C.MB.null_scene(r, kind)
    if kind == "C3":
        srcs = [[C.E.XN[int(np.argmin(np.linalg.norm(C.E.XN - np.asarray(s[0])[None], axis=1)))].copy()] + list(s[1:])
                for s in srcs]
    Y, q, _F = C.J.scene(r, C.STA, srcs, C.ZSD)
    return srcs, Y, q


def job(args):
    v, kind, sd, c = args
    srcs, Y, q = RA._with(1e4, lambda: scene(kind, sd, c))
    seeds = [(np.asarray(s[0], float), float(s[1])) for s in srcs]
    rs = [split_one(C.E, Y, q, C.LAG, seeds, j, SA.cfg(v)) for j in range(len(seeds))]
    g = [r["gain"] for r in rs if r["gain"] is not None]
    return any(r["split"] for r in rs), (max(g) if g else -np.inf)


if __name__ == "__main__":
    with mp.Pool(4) as pool:
        for v in os.environ.get("VARIANTS", "A0,A1,A2,A3").split(","):
            res = []
            for kind in ("C1", "C3"):
                out = pool.map(job, [(v, kind, sd, c) for sd in SEEDS for c in range(NSC)], chunksize=1)
                k = sum(o[0] for o in out)
                res.append(k)
                g = np.array([o[1] for o in out])
                print(f"{v} clean {kind}{'-snapped' if kind == 'C3' else ''}: split {k}/{len(out)}; largest gain median "
                      f"{np.median(g):.1f}, max {g.max():.1f}", flush=True)
            print(f"{v} KNOWN-TRUTH CHECK: {'PASSES' if sum(res) == 0 else 'FAILS'}", flush=True)
