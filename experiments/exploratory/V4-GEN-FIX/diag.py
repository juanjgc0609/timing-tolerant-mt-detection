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
# review of 48fdedc: the two arms do not hold the same blocks (real: analyst picks of e; inj: picks of the donor)
FINE5 = [(0, 2), (2, 3), (3, 4), (4, 5)]
for ph in "PS":
    B = {}
    for r in d["rows"]:
        if r["ph"] == ph and r["arm"] in ("real", "inj"):
            B.setdefault((r["id"], r["sta"]), {})[r["arm"]] = r
    com = [v for v in B.values() if len(v) == 2]
    oi = [v["inj"] for v in B.values() if list(v) == ["inj"]]
    print(f"\n{ph} blocks: common {len(com)}, inj only {len(oi)}, real only {sum(list(v) == ['real'] for v in B.values())}")
    oi5 = [r for r in oi if r["snr"] == r["snr"] and r["snr"] <= 5]
    print(f"  inj-only <= 5: {len(oi5)}, mean SNR {np.mean([r['snr'] for r in oi5]):.2f}, rate {np.mean([r['picked'] for r in oi5]):.3f}")
    r5 = [v["real"] for v in com if v["real"]["snr"] <= 5]
    i5 = [v["inj"] for v in com if v["inj"]["snr"] == v["inj"]["snr"] and v["inj"]["snr"] <= 5]
    mix, ri = [], []
    for lo, hi in FINE5:
        a = [r["picked"] for r in r5 if lo < r["snr"] <= hi]; b = [r["picked"] for r in i5 if lo < r["snr"] <= hi]
        mix.append(len(a)); ri.append(np.mean(b) if b else np.nan)
    w = np.array(mix) / sum(mix); ri = np.array(ri); ok = ~np.isnan(ri)
    rr = np.mean([r["picked"] for r in r5])
    print(f"  common <= 5: real {rr:.3f} n{len(r5)} (mean SNR {np.mean([r['snr'] for r in r5]):.2f}); inj "
          f"{np.mean([r['picked'] for r in i5]):.3f} n{len(i5)} (mean SNR {np.mean([r['snr'] for r in i5]):.2f}); "
          f"inj reweighted {np.sum(w[ok] * ri[ok]) / w[ok].sum():.3f} (gap {np.sum(w[ok] * ri[ok]) / w[ok].sum() - rr:+.3f})")
