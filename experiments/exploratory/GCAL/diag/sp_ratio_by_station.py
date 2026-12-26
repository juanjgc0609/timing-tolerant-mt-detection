"""p1_cal_card §9: per station, observed analyst S-P over 0.73 x analyst P travel time (Vp/Vs ~1.73) on the whole
D-3 isolated list; fraction below 0.6. Run from the repository root; writes sp_ratio_by_station.json."""
import csv, collections, json
p = list(csv.DictReader(open("data/manifests/d3_ridgecrest_2019/isolated_picks.tsv"), delimiter="\t"))
by = collections.defaultdict(dict)
for r in p:
    by[r["scsn_id"]][(r["station"], r["phase"])] = float(r["travel_time_s"])
out = {}
for s in sorted({r["station"] for r in p}):
    rr = [(v[(s, "S")] - v[(s, "P")]) / (0.73 * v[(s, "P")]) for v in by.values()
          if (s, "P") in v and (s, "S") in v and v[(s, "P")] > 0.5]
    out[s] = {"n": len(rr), "frac_below_0.6": sum(x < 0.6 for x in rr) / len(rr), "median_ratio": sorted(rr)[len(rr) // 2]}
print(json.dumps(out, indent=1))
json.dump(out, open("experiments/exploratory/GCAL/diag/sp_ratio_by_station.json", "w"), indent=1)
