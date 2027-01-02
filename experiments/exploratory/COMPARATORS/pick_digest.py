"""Digest of the PhaseNet picks of the tuning records, to compare two environments (rule 29) without moving any
waveform or probability file: per realisation, the number of P and S picks at a given threshold and peak distance,
and a SHA-256 of the pick list rounded to the probability sample (station, phase, sample index). Written 2 January
2027 to test whether a cloud/laptop difference comes from the picker's probabilities.

    python pick_digest.py <tune dir> --threshold T --peak-distance D [--weights original] --out PATH
"""
import argparse
import hashlib
import json
import os
import pathlib
import sys

import numpy as np

SETS = ("ss_ridgecrest_2019_egf_v1", "ss_hinet_2012_egf_v1")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tune")
    ap.add_argument("--threshold", type=float, required=True)
    ap.add_argument("--peak-distance", type=float, required=True)
    ap.add_argument("--weights", default="original")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    from ttmt.associate import pickers
    out = {}
    for s in SETS:
        man = json.load(open(os.path.join(a.tune, s, "tune_phasenet.json")))
        seen = set()
        for r in man["records"]:
            f = r["prob"][a.weights]
            if f in seen:
                continue
            seen.add(f)
            codes = list(r["stations"]["code"])
            prob, dt, t0, _ = pickers.load_probabilities(os.path.join(a.tune, s, f), codes)
            pk = pickers.picks_from_probabilities(prob, dt, a.threshold, a.peak_distance, t0)
            idx = np.rint((np.asarray(pk.t) - t0) / dt).astype(np.int64)
            key = np.stack([np.asarray(pk.sta, np.int64), np.asarray(pk.phase, np.int64), idx], 1)
            key = key[np.lexsort(key.T[::-1])]
            out[r["label"]] = {"P": int((np.asarray(pk.phase) == 0).sum()), "S": int((np.asarray(pk.phase) == 1).sum()),
                               "digest": hashlib.sha256(key.tobytes()).hexdigest()[:16],
                               "prob_sum": float(np.asarray(prob, float).sum())}
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
