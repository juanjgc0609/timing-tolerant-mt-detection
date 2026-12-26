"""V4-GEN-FIX card, planning numbers (rule 17): donor coverage and power, before any new waveform is read.

Uses only committed D-3 metadata (isolated_events.tsv) and the committed V-3 repeat picks; no new data.
- Coverage: the gcal half of D-3 stands in for the new events (targets), the v3 half is the donor pool; a target has
  a donor when a v3 event lies <= 3 km away horizontally and in depth with SNR_med >= max(32, 4 x target SNR_med).
- Power: per cell (phase x band) P(|D| <= 0.10) with D ~ N(gap, 2p(1-p)/n). The <= 5 cells at the card minimum
  n = 150; the other cells scaled by their size relative to the <= 5 cell of the same phase in the V-3 repeat. p is the
  real pick rate of the cell in the repeat; gap = the repeat's gap, the <= 5 P cell at its reweighted value (-0.053,
  ../V3-GEN-REALISM/out/diag_repeat_ridgecrest.txt). Cells treated as independent; measures 2 and 3 taken as power 1.
Usage: python experiments/exploratory/V4-GEN-FIX/coverage_power.py > experiments/exploratory/V4-GEN-FIX/out/coverage_power.txt
"""
import csv, gzip, json
from math import erf, sqrt
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
E = list(csv.DictReader(open(ROOT / "data/manifests/d3_ridgecrest_2019/isolated_events.tsv"), delimiter="\t"))
for e in E:
    for k in ("lat", "lon", "depth_km", "snr_med"):
        e[k] = float(e[k])
D = [e for e in E if e["split"] == "v3"]
T = [e for e in E if e["split"] == "gcal"]
dlat = np.array([d["lat"] for d in D]); dlon = np.array([d["lon"] for d in D])
ddep = np.array([d["depth_km"] for d in D]); dsnr = np.array([d["snr_med"] for d in D])


def has_donor(t, k=4.0):
    dx = (dlat - t["lat"]) * 111.2
    dy = (dlon - t["lon"]) * 111.2 * np.cos(np.radians(t["lat"]))
    ok = (np.hypot(dx, dy) <= 3) & (np.abs(ddep - t["depth_km"]) <= 3) & (dsnr >= max(32.0, k * t["snr_med"]))
    return bool(ok.any())


h = np.array([has_donor(t) for t in T])
s = np.array([t["snr_med"] for t in T])
print(f"coverage proxy: targets {len(T)} (gcal half), donors {len(D)} (v3 half), {int((dsnr >= 32).sum())} with SNR_med >= 32")
print(f"  with donor: {h.mean():.3f} of all; {h[s <= 12].mean():.3f} of SNR_med <= 12 (n {int((s <= 12).sum())})")
for lo, hi in [(8, 12), (12, 20), (20, 50), (50, 1e9)]:
    m = (s >= lo) & (s < hi)
    print(f"  SNR_med [{lo},{hi if hi < 1e9 else 'inf'}): {h[m].mean():.3f} (n {int(m.sum())})")

d = json.load(gzip.open(ROOT / "experiments/exploratory/V3-GEN-REALISM/out/picks_ridgecrest_repeat.json.gz"))
band = lambda x: "<=5" if x <= 5 else ("5-15" if x <= 15 else ">15")
cell = {}
for r in d["rows"]:
    if r["arm"] in ("real", "inj") and r["snr"] == r["snr"]:
        cell.setdefault((r["ph"], band(r["snr"]), r["arm"]), []).append(r["picked"])
Phi = lambda x: 0.5 * (1 + erf(x / sqrt(2)))
print("\npower per cell (n per arm; gap assumed; p real)")
joint, joint0 = 1.0, 1.0
for ph in ("P", "S"):
    n5 = len(cell[(ph, "<=5", "real")])
    for b in ("<=5", "5-15", ">15"):
        real, inj = cell[(ph, b, "real")], cell[(ph, b, "inj")]
        p = float(np.mean(real))
        gap = -0.053 if (ph, b) == ("P", "<=5") else float(np.mean(inj) - p)
        n = round(150 * len(real) / n5)
        se = sqrt(2 * p * (1 - p) / n)
        pw = Phi((0.10 - gap) / se) - Phi((-0.10 - gap) / se)
        pw0 = Phi(0.10 / se) - Phi(-0.10 / se)
        joint *= pw; joint0 *= pw0
        print(f"  {ph} {b:>4}: n {n:5d}  p {p:.3f}  gap {gap:+.3f}  power {pw:.3f}  (no gap {pw0:.3f})")
print(f"\njoint power of 'Pasa' on measure 1: {joint:.3f} with the V-3 gaps, {joint0:.3f} with no gap")
