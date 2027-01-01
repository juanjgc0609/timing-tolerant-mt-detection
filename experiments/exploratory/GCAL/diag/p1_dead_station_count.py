"""p1_cal_card §17.17 item 3 (laptop, read-only, scores nothing): in the frozen P1 tuning records, how many records
have a station that the DRAFT dead-station guard would drop (live < 50 % of the record) or that has dead samples
(zeros on all components, or non-finite) but is kept. Reads each record's waveforms exactly as arm D would
(ttmt.synth.sets.SetReader(set_id, "tune").data(label)[subset]); writes counts only.
    python experiments/exploratory/GCAL/diag/p1_dead_station_count.py <manifest.json> [<manifest.json> ...]
    python experiments/exploratory/GCAL/diag/p1_dead_station_count.py --fake      (cloud dry run)"""
import json, sys
from collections import Counter
import numpy as np
from ttmt.p1.arm_d import LIVE_MIN, dead_kinds, live_mask


def classify(raw):
    live = live_mask(raw); frac = live.mean(1); zr, bad = dead_kinds(raw)
    return {"by_zero_runs": np.flatnonzero(zr.any(1)).tolist(), "by_nonfinite": np.flatnonzero(bad.any(1)).tolist(),"dropped": np.flatnonzero(frac < LIVE_MIN).tolist(),
            "gaps_kept": np.flatnonzero((frac >= LIVE_MIN) & (frac < 1)).tolist(), "live_fraction": np.round(frac, 4).tolist()}


def records(paths):
    from ttmt.synth.sets import SetReader
    readers = {}
    for p in paths:
        for r in json.load(open(p))["records"]:
            sub = list(next(iter({tuple(s) for s in r["subsets"] if s is not None})))
            rd = readers.setdefault(r["set_id"], SetReader(r["set_id"], "tune", verify="fingerprint"))   # as the comparators (tune_cli)
            yield r["name"], r["set_id"], int(r["k"]), rd.data(r["label"])[sub]


def fake():
    g = np.random.default_rng(1)
    a = g.normal(size=(6, 3, 4800)); yield "clean", "fake", 6, a
    b = a.copy(); b[0] = 0; yield "dead", "fake", 6, b
    c = a.copy(); c[1, :, :500] = 0; yield "gap", "fake", 6, c
    d = a.copy(); d[2, :, :3000] = np.nan; yield "mostly_dead", "fake", 6, d


rows = []
for name, sid, k, raw in (fake() if sys.argv[1:] == ["--fake"] else records(sys.argv[1:])):
    c = classify(raw); c.update(name=name, set_id=sid, k=k); rows.append(c)
    print(name, sid, k, "dropped", c["dropped"], "gaps_kept", c["gaps_kept"], "zero runs", c["by_zero_runs"],
          "non-finite", c["by_nonfinite"])
tot = Counter((r["set_id"], "dropped" if r["dropped"] else "gaps" if r["gaps_kept"] else "clean") for r in rows)
kind = Counter((r["set_id"], ("zero_runs" if r["by_zero_runs"] else "") + ("+" if r["by_zero_runs"] and r["by_nonfinite"]
               else "") + ("nonfinite" if r["by_nonfinite"] else "") or "none") for r in rows)
print("records by set and cause:", dict(kind))
print("records by set and class:", dict(tot), "of", len(rows))
json.dump({"records": rows, "summary": {f"{a}|{b}": n for (a, b), n in tot.items()},
           "cause": {f"{a}|{b}": n for (a, b), n in kind.items()}}, sys.stdout if False else
          open("experiments/exploratory/GCAL/diag/p1_dead_station_count.json", "w"), indent=1)
