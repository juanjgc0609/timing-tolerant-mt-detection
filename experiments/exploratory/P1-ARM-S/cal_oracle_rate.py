"""ARM-S-CAL: false-split rate of the test itself when the seeds start at their TRUE block times (oracle), clean
scenes (matched pulses, SNR 1e4, unit noise), exploration seeds 970-979, 20 scenes per seed (200 per block):
clean C1 and clean-snapped C3. A0 configuration (thr 23.8, moves 2). Descriptive: decides whether the clean check
"no split in any scene" is reachable at all.

    python cal_oracle_rate.py > cal_oracle_rate_out.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import multiprocessing as mp  # noqa: E402

import numpy as np  # noqa: E402

import cal_clean as CC  # noqa: E402
import cal_stageA as SA  # noqa: E402
import run_audit as RA  # noqa: E402
import run_audit3 as R3  # noqa: E402

C = SA.C
SEEDS, NSC = tuple(range(970, 980)), 20


def job(args):
    kind, sd, c = args
    srcs, Y, q = RA._with(1e4, lambda: CC.scene(kind, sd, c))
    return R3.run(srcs, Y, q, True)


if __name__ == "__main__":
    with mp.Pool(4) as pool:
        for kind in ("C1", "C3"):
            out = pool.map(job, [(kind, sd, c) for sd in SEEDS for c in range(NSC)], chunksize=2)
            k, n = sum(o[0] for o in out), len(out)
            lo, hi = C.cp(k, n)
            rel = np.array([o[1] for o in out])
            print(f"oracle clean {kind}{'-snapped' if kind == 'C3' else ''}: split {k}/{n} = {k / n:.3f} [{lo:.3f}, {hi:.3f}];"
                  f" seeds-only relative RSS median {np.median(rel):.2e}, max {rel.max():.2e}", flush=True)
