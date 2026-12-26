"""V4-GEN-FIX: descriptive diagnosis of the <= 5 pick-rate gap (rule 1; does not change the card's reading).
Reads only the run's picks. python experiments/exploratory/V4-GEN-FIX/diag.py WORK > out/diag_ridgecrest.txt"""
import json, sys
import numpy as np

d = json.load(open(sys.argv[1] + "/v4_picks_ridgecrest.json"))
ev = {e["id"]: e for e in d["events"]}
capped = {k for k, e in ev.items() if e["scale"] >= 0.2499 and e["label_med"] < 0.98 * e["snr_med"]}
FINE = [(0, 2), (2, 3), (3, 4), (4, 5), (5, 7), (7, 10), (10, 15)]
for ph in "PS":
    for tag, keep in (("all events", lambda r: True), ("without the capped events", lambda r: r["id"] not in capped)):
        R = [r for r in d["rows"] if r["ph"] == ph and keep(r) and r["snr"] == r["snr"]]
        print(f"\n{ph}, {tag}")
        for arm in ("real", "inj"):
            x = [r["snr"] for r in R if r["arm"] == arm and r["snr"] <= 5]
            print(f"  {arm}: <=5 blocks {len(x)}, mean SNR {np.mean(x):.2f}")
        mix, rr, ri = [], [], []
        for lo, hi in FINE:
            a = [r["picked"] for r in R if r["arm"] == "real" and lo < r["snr"] <= hi]
            b = [r["picked"] for r in R if r["arm"] == "inj" and lo < r["snr"] <= hi]
            ra = np.mean(a) if a else np.nan; rb = np.mean(b) if b else np.nan
            print(f"  ({lo},{hi}] real {ra:.3f} n{len(a)}  inj {rb:.3f} n{len(b)}  diff {rb - ra:+.3f}")
            if hi <= 5:
                mix.append(len(a)); rr.append(ra); ri.append(rb)
        w = np.array(mix) / sum(mix); ok = ~np.isnan(ri)
        rw = float(np.sum(w[ok] * np.array(ri)[ok]) / w[ok].sum())
        real5 = np.mean([r["picked"] for r in R if r["arm"] == "real" and r["snr"] <= 5])
        print(f"  <=5 inj reweighted to the real fine-bin mix {rw:.3f} vs real {real5:.3f}: gap {rw - real5:+.3f}")
# per block: label versus the real SNR of the same station (same event), and the donor's own station SNR
lab, rea = [], []
B = {}
for r in d["rows"]:
    if r["arm"] in ("real", "inj"):
        B.setdefault((r["id"], r["sta"], r["ph"]), {})[r["arm"]] = r["snr"]
q = [v["inj"] / v["real"] for v in B.values() if "inj" in v and "real" in v and v["real"] > 0 and v["inj"] == v["inj"]]
print(f"\nper block label / real SNR (same event, station, phase): median {np.median(q):.3f}, "
      f"q25 {np.quantile(q, .25):.3f}, q75 {np.quantile(q, .75):.3f}; capped events {len(capped)}")
