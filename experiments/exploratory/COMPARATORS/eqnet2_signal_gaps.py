"""Why eqnet2_signal_check.py finds no noise window in a set: per tune record, the true origins, the largest gap
between consecutive origins, the origin-free stretches at the record's start and end, and the number of 10 s windows
the check accepts as noise (same grid and rule as `record_maxima`: non-overlapping windows on the EQNet2 score times,
every sample more than 30 s from every true origin; record edges are not origins).
Usage: python eqnet2_signal_gaps.py tune_eqnet2.json [...]   (needs TTMT_WORK_ROOT; tune partition, fingerprint check)
"""
import json, os, sys
import numpy as np
from ttmt.synth.sets import SetReader

FAR_S, WIN_S = 30.0, 10.0   # as in eqnet2_signal_check.py


def main(paths):
    for path in paths:
        man = json.load(open(path))
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        root = os.path.dirname(os.path.abspath(path))
        tot = 0
        recs = {r["label"]: r for r in man["records"]}             # the manifest repeats a label per picker
        for r in (recs[k] for k in sorted(recs)):
            z = np.load(os.path.join(root, r["eqnet2"]))
            dt, t0, m = float(z["dt"]), float(z["t0"]), z["score"].shape[-1]
            t = t0 + dt * np.arange(m)
            o = np.sort(np.asarray([x for x in rd.truth(r["label"]).t if np.isfinite(x)], float))
            d = np.abs(t[:, None] - o[None, :]).min(axis=1)
            w = max(1, int(round(WIN_S / dt)))
            n = sum((d[a:a + w] > FAR_S).all() for a in range(0, m - w + 1, w))
            tot += n
            gap = float(np.diff(o).max()) if o.size > 1 else float("nan")
            print(f"{r['label']}: {o.size} origins, scores {t[0]:.1f}..{t[-1]:.1f} s, largest inner gap {gap:.1f} s, "
                  f"edge stretches {o[0] - t[0]:.1f} / {t[-1] - o[-1]:.1f} s, noise windows {n}")
        print(f"{man['set_id']}: {tot} noise windows in {len(recs)} records")


if __name__ == "__main__":
    main(sys.argv[1:])
