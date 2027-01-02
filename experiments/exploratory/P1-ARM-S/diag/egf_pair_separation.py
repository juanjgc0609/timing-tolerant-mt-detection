"""Hypocentral separation of D2b's development pairs (07-29, seed 20270101), far draw and near draw.

    python diag/egf_pair_separation.py W [near] > diag/egf_pair_separation_out.txt

Repeats D2b's pair draw exactly (same rng sequence as diag/egf_d2b.py) and prints the separation per stratum.
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import egf_d2b as B  # noqa: E402

ES, D = B.ES, B.D


def main():
    near = "near" in sys.argv
    ES.DAY = datetime(2019, 7, 29, tzinfo=timezone.utc)
    src = [e for e in ES.sources() if ES.egf(B.W, e, D.CODES) is not None]
    orig = B.day_catalogue()
    quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + ES.DAY.timestamp()
             if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
    quiet = [q for q in quiet if all(ES.RI.load_station(B.W, ES.DAY, s, q, q + ES.LEN) is not None for s in D.CODES)]
    rng = np.random.default_rng(B.SEED)
    rng.shuffle(quiet)
    En = {e["scsn_id"]: B.sig_energy(e) for e in src}
    pairs, use = {s: [] for s in B.STRATA}, {}
    for it in range(40000 if near else 20000):
        a, b = rng.choice(len(src), 2, replace=False)
        e1, e2 = src[a], src[b]
        if near and float(np.linalg.norm(D.xyz(e1) - D.xyz(e2))) > (3.0 if it < 20000 else 5.0):
            continue
        if En[e1["scsn_id"]] < En[e2["scsn_id"]]:
            e1, e2 = e2, e1
        if use.get(e1["scsn_id"], 0) >= 2 or use.get(e2["scsn_id"], 0) >= 2 or En[e1["scsn_id"]] <= 0.0:
            continue
        r = En[e2["scsn_id"]] / En[e1["scsn_id"]]
        st = next(s for s in B.STRATA if s[0] <= r < s[1])
        if len(pairs[st]) >= 8:
            continue
        pairs[st].append(float(np.linalg.norm(D.xyz(e1) - D.xyz(e2))))
        use[e1["scsn_id"]] = use.get(e1["scsn_id"], 0) + 1
        use[e2["scsn_id"]] = use.get(e2["scsn_id"], 0) + 1
        if all(len(v) >= 8 for v in pairs.values()):
            break
    print(f"D2b pairs ({'near' if near else 'as run first'}), 07-29, seed {B.SEED}: hypocentral separation")
    for st, s in pairs.items():
        print(f"[{st[0]}, {min(st[1], 1)}]: n {len(s)}, median {np.median(s):.1f} km, min {min(s):.1f}, "
              f"max {max(s):.1f}, <= 3 km {sum(x <= 3 for x in s)}")


if __name__ == "__main__":
    main()
