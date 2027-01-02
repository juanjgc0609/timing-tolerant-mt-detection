"""P1 amendment 4 counts (rule 30): what the owner needs to decide A1 (exclude SNR_rec <= 5 from the primary Δ_T) and
A5 (interval clustered by EGF source), counted from the tuning manifests and the records themselves. No method is run
and no detection is read.

    python count_amend4.py <tune>/ss_ridgecrest_2019_egf_v1/tune_phasenet.json \
        <tune>/ss_hinet_2012_egf_v1/tune_phasenet.json --out experiments/exploratory/P1/count_amend4_out.json

For every T target of the primary's dataset (Ridgecrest; regime as the scoring assigns it, ``pilot.build_pool`` with
empty detections):
- SNR_rec: amendment 2 part E, the record SNR. Per station ``ttmt.synth.inject.card_snr(record, record, ...)`` on the
  record the arms read (``SetReader.data``: signal plus noise), P window [tP, tP + 2] s over the noise window
  [tP - 5, tP - 0.5] s; network value = median over the record's subset stations (``atlas.cells.network_snr``). SNR_lab
  (the truth's label SNR) is given next to it.
- EGF source: ``truth.meta["targets"][i]["source"]`` (the source the generator reinjected).
- the noise block and the event identity across k subsets (whether k = 4, 6, 8 reuse the same events).

Power (planning, not measured): the card's approximation se = sqrt(p_d / n) * deff with deff multiplying the
STANDARD ERROR. Unclustered: deff 1. Clustered by source: deff = sqrt(1 + (m_w - 1) rho), m_w = sum m^2 / sum m
(m = targets per source), for declared intra-source correlations rho 0.05, 0.1, 0.2, 0.3; with G sources the
critical value is Student t with G - 1 degrees of freedom (one-sided 0.025) instead of 1.96. rho is not measured;
P-2 measures it.
"""
import argparse
import json
import math
import sys
from collections import Counter

import numpy as np
from scipy import stats

from ttmt.atlas import cells as C
from ttmt.atlas.schema import Detections
from ttmt.p1 import pilot as P
from ttmt.synth import inject as INJ
from ttmt.synth.sets import SetReader

P_D = (0.2, 0.3, 0.4)
RHO = (0.05, 0.1, 0.2, 0.3)
Z_B = 0.841621
SNR_CUT = 5.0


def record_snr(reader, raw, truth, subsets):
    """(m,) network SNR_rec of every event of one record (nan where no station has a value)."""
    x = reader.data(raw["label"])
    fs = float(reader.man["fs"])
    per = np.full(truth.arr_t.shape[:2], np.nan)
    for e in range(truth.n_events):
        per[e] = INJ.card_snr(x, x, fs, truth.arr_t[e, :, 0], truth.t0)
    return C.network_snr(per, [s if s is not None else np.arange(per.shape[1]) for s in subsets])


def table(records, dataset):
    recs = [x for x in records if x[0]["dataset"] == dataset]
    empty = {r.name: Detections(np.zeros(0), np.zeros((0, 3)), np.zeros(0)) for _a, _m, r in recs}
    pool, index = P.build_pool(recs, {"none": empty})
    by = {r.name: (a, r) for a, _m, r in recs}
    readers, rows, cache = {}, [], {}
    for j, (name, e) in enumerate(index):
        if pool.ev_regime[j] != "T":
            continue
        a, r = by[name]
        rd = readers.setdefault(a["set_id"], SetReader(a["set_id"], "tune", verify="none"))
        if name not in cache:
            cache[name] = (record_snr(rd, a, r.truth, r.subsets),
                           C.network_snr(r.truth.snr, [s if s is not None else np.zeros(0, int) for s in r.subsets]))
        meta = rd.truth(a["label"]).meta          # the pilot's Truth carries no meta; the set's truth does
        tm = meta.get("targets", [])
        rows.append({"record": name, "k": int(r.k), "event": int(e), "id": str(r.truth.id[e]),
                     "source": str(tm[e]["source"]) if e < len(tm) else None,
                     "block": int(r.block(r.truth.t[e])), "noise_block": str(meta.get("block")),
                     "t": round(float(r.truth.t[e]), 3),
                     "snr_rec": float(cache[name][0][e]), "snr_lab": float(cache[name][1][e])})
    missing = sum(1 for x in rows if x["source"] is None or x["noise_block"] == "None")
    if missing:
        raise RuntimeError(f"{missing} targets without EGF source or noise block: the clustering would be wrong")
    return rows


def power(n, sizes=None):
    out = []
    for pd_ in P_D:
        se0 = math.sqrt(pd_ / n)
        row = {"p_d": pd_, "unclustered": {"se": round(se0, 4), "mde_80": round((1.959964 + Z_B) * se0, 4)}}
        if sizes:
            g, mw = len(sizes), sum(m * m for m in sizes) / sum(sizes)
            tc = float(stats.t.ppf(0.975, g - 1))
            for rho in RHO:
                se = se0 * math.sqrt(1 + (mw - 1) * rho)
                row[f"clustered_rho{rho}"] = {"deff_se": round(se / se0, 3), "se": round(se, 4), "t_crit": round(tc, 3),
                                              "mde_80": round((tc + Z_B) * se, 4)}
        out.append(row)
    return out


def summarise(rows):
    n = len(rows)
    low = [x for x in rows if not (x["snr_rec"] > SNR_CUT)]          # nan counts as low (no measurable SNR)
    keep = [x for x in rows if x["snr_rec"] > SNR_CUT]
    src_all = Counter(x["source"] for x in rows)
    src_keep = Counter(x["source"] for x in keep)
    ids = Counter((x["noise_block"], x["source"], x["t"]) for x in rows)
    return {"n_T": n, "snr_rec_le5": len(low), "snr_rec_nan": sum(1 for x in rows if not np.isfinite(x["snr_rec"])),
            "snr_lab_le5": sum(1 for x in rows if not (x["snr_lab"] > SNR_CUT)),
            "n_T_without_band": len(keep),
            "sources_all": {"G": len(src_all), "sizes": sorted(src_all.values(), reverse=True),
                            "m_w": round(sum(m * m for m in src_all.values()) / n, 2)},
            "sources_without_band": {"G": len(src_keep), "sizes": sorted(src_keep.values(), reverse=True),
                                     "m_w": round(sum(m * m for m in src_keep.values()) / max(len(keep), 1), 2)},
            "same_event_across_k": {"distinct": len(ids), "max_repeats": max(ids.values()) if ids else 0},
            "by_k": dict(Counter(x["k"] for x in rows)),
            "power_all": power(n, list(src_all.values())),
            "power_without_band": power(len(keep), list(src_keep.values())) if keep else None}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("manifests", nargs="+")
    ap.add_argument("--dataset", default="ridgecrest_2019")
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    recs = P.load_records(a.manifests)
    part = P.TU.partition_hash([r for _a, _m, r in recs])
    rows = table(recs, a.dataset)
    res = {"partition": part, "is_card_partition": part == P.PARTITION, "dataset": a.dataset,
           "summary": summarise(rows), "targets": rows}
    txt = json.dumps(res, indent=1)
    if a.out:
        open(a.out, "w").write(txt)
    json.dump(res["summary"], sys.stdout, indent=1)
    if not res["is_card_partition"]:
        sys.exit(f"partition {part} is not the card's {P.PARTITION}")


if __name__ == "__main__":
    main()
