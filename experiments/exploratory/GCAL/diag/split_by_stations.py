"""p1_cal_card §5 (descriptive): the registered confirm_ext ratio split by events with all stations vs 1-2 missing.
Run from the repository root; writes split_by_stations.json next to this script."""
import collections, json
from pathlib import Path
import numpy as np
r = json.load(open("experiments/exploratory/GCAL/confirm_ext.json"))["rows"]
c = collections.Counter(x["n_sta"] for x in r)
out = {"n_sta_counts": dict(sorted(c.items()))}
for name, g in (("all_stations", [x for x in r if x["n_sta"] == max(c)]), ("missing_1_2", [x for x in r if x["n_sta"] < max(c)])):
    den = max(np.median([x["ray"] for x in g]), np.median([x["ray_d"] for x in g]))
    out[name] = {"n": len(g), "gain_vs_best_ray": float(np.median([x["cand"] for x in g]) / den - 1)}
print(json.dumps(out, indent=1))
json.dump(out, open(Path(__file__).with_suffix(".json"), "w"), indent=1)
