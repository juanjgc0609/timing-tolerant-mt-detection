"""V-3 repeat: descriptive diagnosis of the P <= 5 pick-rate gap (rule 1).

Reads only committed outputs (picks of the repeat and the D-3 pick list); no
waveform is read and nothing in the card's reading changes. Seed 20261227.
Usage: python experiments/exploratory/V3-GEN-REALISM/diag_repeat.py > out/diag_repeat_ridgecrest.txt
"""
import collections, csv, gzip, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
d = json.load(gzip.open(HERE / "out/picks_ridgecrest_repeat.json.gz"))
R = [r for r in d["rows"] if r["ph"] == "P" and r["arm"] in ("real", "inj") and r["snr"] == r["snr"]]
tp = {}
with open(ROOT / "data/manifests/d3_ridgecrest_2019/isolated_picks.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["phase"] == "P":
            tp[(row["scsn_id"], row["station"])] = float(row["travel_time_s"])
FINE = [(0, 2), (2, 3), (3, 4), (4, 5)]
ids = sorted({r["id"] for r in R})
idx = {e: i for i, e in enumerate(ids)}
rng = np.random.default_rng(20261227)
BOOT = [np.bincount(rng.integers(0, len(ids), len(ids)), minlength=len(ids)) for _ in range(2000)]


def cell(rows):
    """Per-event counts so that rates can be bootstrapped over events."""
    k = np.zeros(len(ids)); n = np.zeros(len(ids))
    for r in rows:
        n[idx[r["id"]]] += 1; k[idx[r["id"]]] += r["picked"]
    return k, n


def rate(c, w=None):
    k, n = c
    w = np.ones(len(ids)) if w is None else w
    return (w @ k) / (w @ n) if w @ n > 0 else np.nan


def sel(arm, lo, hi, extra=lambda r: True):
    return [r for r in R if r["arm"] == arm and lo < r["snr"] <= hi and extra(r)]


def cells(extra=lambda r: True):
    """Real and injected per-event counts for the fine bins and the whole <=5 band."""
    return ([cell(sel("real", lo, hi, extra)) for lo, hi in FINE],
            [cell(sel("inj", lo, hi, extra)) for lo, hi in FINE],
            cell(sel("real", 0, 5, extra)), cell(sel("inj", 0, 5, extra)))


def reweighted(cs, w=None):
    """Injected rate in the <=5 band with the fine-bin mix of the real band."""
    real, inj, rall, iall = cs
    w_ = np.ones(len(ids)) if w is None else w
    nr = np.array([w_ @ c[1] for c in real]); mix = nr / nr.sum()
    ri = np.array([rate(c, w) for c in inj]); ok = ~np.isnan(ri)
    return rate(rall, w), rate(iall, w), (mix[ok] @ ri[ok]) / mix[ok].sum()


def ci(fn):
    v = np.array([fn(w) for w in BOOT]); return np.nanquantile(v, [0.025, 0.975])


print("V-3 repeat, Ridgecrest, P phase. Real binned by real SNR, inj by corrected label.")
print(f"events {len(ids)}; bootstrap over events, 2000 resamples, seed 20261227\n")
print("(1) fine bins")
for lo, hi in FINE + [(5, 7), (7, 10), (10, 15)]:
    a, b = cell(sel("real", lo, hi)), cell(sel("inj", lo, hi))
    lo_, hi_ = ci(lambda w: rate(b, w) - rate(a, w))
    print(f"  ({lo},{hi}] real {rate(a):.3f} n{int(a[1].sum())}  inj {rate(b):.3f} n{int(b[1].sum())}  "
          f"diff {rate(b)-rate(a):+.3f} [{lo_:+.3f}, {hi_:+.3f}]")
print("\n(2) composition inside the <=5 band")
sr = [r["snr"] for r in sel("real", 0, 5)]; si = [r["snr"] for r in sel("inj", 0, 5)]
print(f"  mean SNR real {np.mean(sr):.2f} (median {np.median(sr):.2f}), inj {np.mean(si):.2f} (median {np.median(si):.2f})")
for lo, hi in FINE:
    print(f"  share in ({lo},{hi}]: real {np.mean([lo < s <= hi for s in sr]):.3f}  inj {np.mean([lo < s <= hi for s in si]):.3f}")
C = cells()
rr, ru, rw = reweighted(C)
g_raw = ci(lambda w: (lambda x: x[1] - x[0])(reweighted(C, w)))
g_rw = ci(lambda w: (lambda x: x[2] - x[0])(reweighted(C, w)))
print(f"  real rate {rr:.3f}; inj raw {ru:.3f} (gap {ru-rr:+.3f} [{g_raw[0]:+.3f}, {g_raw[1]:+.3f}]); "
      f"inj reweighted to the real fine-bin mix {rw:.3f} (gap {rw-rr:+.3f} [{g_rw[0]:+.3f}, {g_rw[1]:+.3f}])")
print(f"  share of the gap explained by composition: {(ru-rw)/(ru-rr):.2f}")
print("\n(3) by P travel time, <=5 band, raw and reweighted")
for lo, hi in [(0, 5), (5, 8), (8, 60)]:
    ex = lambda r, lo=lo, hi=hi: lo <= tp.get((r["id"], r["sta"]), -1) < hi
    rr3, ru3, rw3 = reweighted(cells(ex))
    print(f"  tP in [{lo},{hi}) s: real {rr3:.3f}  inj raw {ru3:.3f} ({ru3-rr3:+.3f})  reweighted {rw3:.3f} ({rw3-rr3:+.3f})")
print("\n(4) noise day, inj <=5 band")
off = {e["id"]: e["noise_day_offset"] for e in d["events"]}
for own, lab in [(True, "own day"), (False, "neighbour day")]:
    c = cell(sel("inj", 0, 5, lambda r: (off[r["id"]] == 0) == own))
    print(f"  {lab}: {rate(c):.3f} n{int(c[1].sum())}")
print("\n(5) paired blocks (same event and station), real SNR in (3, 8]: (real picked, inj picked) counts")
B = collections.defaultdict(dict)
for r in R:
    B[(r["id"], r["sta"])][r["arm"]] = r
c = collections.Counter((v["real"]["picked"], v["inj"]["picked"]) for v in B.values()
                        if "inj" in v and "real" in v and 3 < v["real"]["snr"] <= 8)
print("  ", {f"{k}": c[k] for k in sorted(c)})
q = [v["inj"]["snr"] / v["real"]["snr"] for v in B.values() if "inj" in v and "real" in v and v["real"]["snr"] > 0]
print(f"  label/real SNR per block: median {np.median(q):.3f} [q25 {np.quantile(q,.25):.3f}, q75 {np.quantile(q,.75):.3f}]")
print(f"\nskipped events (no quiet noise window): {len(d['skipped'])}; both arms exclude them alike")
