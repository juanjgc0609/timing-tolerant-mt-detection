"""P1 power before P-1 (rule 30): exact target counts per network, counted from the truth of the tuning manifests (no
method is run, no detection is read), and the power of the paired endpoint written with them.

    python count_power.py <tune>/ss_ridgecrest_2019_egf_v1/tune_phasenet.json \
        <tune>/ss_hinet_2012_egf_v1/tune_phasenet.json --out experiments/exploratory/P1/count_power_out.json

Counts: regimes T, C (C + iso) and iso of every pooled event, exactly as the scoring assigns them
(``ttmt.atlas.froc.score_record`` through ``ttmt.p1.pilot.build_pool`` with empty detections), per dataset, per k and
in total; records and blocks per dataset.

Power: the card's approximation (card, "Power"; ADR-0011 item 3, ADR-0013 item 5): the paired difference of two
recalls on n_T targets with a discordant fraction p_d has standard error se = sqrt(p_d / n_T) times a design effect
deff (block inflation, unknown before P-2). For each (p_d, deff) it reports se, the smallest true gain the one-sided
0.025 test detects with 80 % power ((1.96 + 0.84) se), and P(estimate >= 0.05 | true 0.10) and P(estimate > 0.02 |
true 0.05) under a normal estimate. Declared values: p_d 0.2, 0.3 (the card's), 0.4;
deff 1.0, 1.2, 1.5. These are planning numbers, not measurements; P-2 reports the measured discordance and deff.
"""
import argparse
import json
import math
import sys

import numpy as np

from ttmt.atlas.schema import Detections
from ttmt.p1 import pilot as P

P_D = (0.2, 0.3, 0.4)
DEFF = (1.0, 1.2, 1.5)
Z_A, Z_B = 1.959964, 0.841621          # one-sided 0.025; 80 % power


def phi(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def counts(records):
    empty = {r.name: Detections(np.zeros(0), np.zeros((0, 3)), np.zeros(0)) for _a, _m, r in records}
    pool, index = P.build_pool(records, {"none": empty})
    ds_of = {r.name: a["dataset"] for a, _m, r in records}
    k_of = {r.name: int(r.k) for _a, _m, r in records}
    out = {}
    for j, (name, _e) in enumerate(index):
        reg = pool.ev_regime[j]
        for key in (("all",), (ds_of[name],), (ds_of[name], f"k{k_of[name]}")):
            c = out.setdefault("/".join(key), {"T": 0, "C": 0, "iso": 0, "none": 0})
            if reg == "T":
                c["T"] += 1
            elif reg in ("C", "iso"):
                c["C"] += 1
                c["iso"] += reg == "iso"
            else:
                c["none"] += 1
    for ds in sorted(set(ds_of.values())):
        rs = [r for a, _m, r in records if a["dataset"] == ds]
        out[ds].update(records=len(rs), blocks=int(sum(len(r.block_hours) for r in rs)),
                       hours=round(float(sum(r.block_hours.sum() for r in rs)), 4))
    return out


def power(n):
    rows = []
    for pd_ in P_D:
        for de in DEFF:
            se = math.sqrt(pd_ / n) * de
            rows.append({"p_d": pd_, "deff": de, "se": round(se, 4), "mde_80": round((Z_A + Z_B) * se, 4),
                         "P(est>=0.05|0.10)": round(1 - phi((0.05 - 0.10) / se), 3),
                         "P(est>0.02|0.05)": round(1 - phi((0.02 - 0.05) / se), 3)})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("manifests", nargs="+")
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    recs = P.load_records(a.manifests)
    part = P.TU.partition_hash([r for _a, _m, r in recs])
    c = counts(recs)
    res = {"partition": part, "is_card_partition": part == P.PARTITION, "counts": c,
           "power": {key: {"n_T": c[key]["T"], "rows": power(c[key]["T"])}
                     for key in c if "/" not in key and c[key]["T"] > 0}}
    print(json.dumps(res, indent=1))
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    return 0 if res["is_card_partition"] else 1


if __name__ == "__main__":
    sys.exit(main())
