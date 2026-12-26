"""Planning numbers for a confirmation of the corrected V4 criterion (descriptive, from data already read).

Uses run.py's own choose_donor (learning log 26-12: a planning trial applies exactly the run's selection rules) on the
V4 window (2019-08-08..08-22, 1,811 isolated) to count, for several caps on donor uses, the events with a donor and
the real blocks <= 5 that are COMMON (analyst picks of both the event and its donor at the station). Power of one
<= 5 cell with the residual gap -0.05 measured a posteriori on V4 common blocks; the design effect (reweighting and
donor groups) is measured on V4: bootstrap sd of the reweighted common-block gap (donor groups, 2000 draws, seed
20261128) over the plan formula sqrt(2 p (1 - p) / n_real).
python experiments/exploratory/V4-GEN-FIX/plan_confirm.py > experiments/exploratory/V4-GEN-FIX/out/plan_confirm.txt
"""
import importlib.util, json
from math import erf, sqrt
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v4run", HERE / "run.py"); R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)
iso = json.load(open("/home/user/v4work/isolated.json")); iso_d = json.load(open("/home/user/v3work/isolated.json"))
half = R.v3_half(); donors = [d for d in iso_d["isolated"] if d["id"] in half]
lat0, lon0 = iso["centre"]; kx = 111.19 * np.cos(np.radians(lat0)); codes = list(iso["stations"])
Phi = lambda x: 0.5 * (1 + erf(x / sqrt(2)))
print(f"V4 window: {len(iso['isolated'])} isolated events; donor pool {len(donors)} (v3 half)")
# design effect measured on V4 (common blocks, reweighted <= 5 gap)
d4 = json.load(open("/home/user/v4work/v4_picks_ridgecrest.json"))
FINE5 = [(0, 2), (2, 3), (3, 4), (4, 5)]
ev = [e["id"] for e in d4["events"]]; don = {e["id"]: e["donor"] for e in d4["events"]}
grp = {}
for k, e in enumerate(ev):
    grp.setdefault(don[e], []).append(e)
G = list(grp.values())
DEFF = {}
for ph in "PS":
    B = {}
    for r in d4["rows"]:
        if r["ph"] == ph and r["arm"] in ("real", "inj"):
            B.setdefault((r["id"], r["sta"]), {})[r["arm"]] = r
    com = [v for v in B.values() if len(v) == 2]               # as diag.py: real side of every common block
    def gap(w):
        r5 = [(v["real"], w.get(v["real"]["id"], 0)) for v in com if v["real"]["snr"] <= 5]
        i5 = [(v["inj"], w.get(v["inj"]["id"], 0)) for v in com
              if v["inj"]["snr"] == v["inj"]["snr"] and v["inj"]["snr"] <= 5]
        mix, ri = [], []
        for lo, hi in FINE5:
            a = [c for r, c in r5 if lo < r["snr"] <= hi]
            bb = [(r["picked"], c) for r, c in i5 if lo < r["snr"] <= hi]
            mix.append(sum(a)); nb = sum(c for _, c in bb)
            ri.append(sum(p * c for p, c in bb) / nb if nb else np.nan)
        mix = np.array(mix, float); ri = np.array(ri); ok = ~np.isnan(ri) & (mix > 0)
        nr = sum(c for _, c in r5)
        rr = sum(r["picked"] * c for r, c in r5) / nr if nr else np.nan
        return float(np.sum(mix[ok] * ri[ok]) / mix[ok].sum() - rr), nr, rr
    g0, n0, p0 = gap({e: 1 for e in ev})
    rng = np.random.default_rng(20261128)
    bs = []
    for _ in range(2000):
        w = {}
        for i in rng.integers(0, len(G), len(G)):
            for e in G[i]:
                w[e] = w.get(e, 0) + 1
        bs.append(gap(w)[0])
    sd = float(np.nanstd(bs)); naive = sqrt(2 * p0 * (1 - p0) / n0)
    DEFF[ph] = sd / naive
    print(f"{ph}: V4 common reweighted gap {g0:+.3f} (n real {n0}, p {p0:.3f}); bootstrap sd {sd:.4f}; plan formula "
          f"{naive:.4f}; design effect {DEFF[ph]:.2f}")
for cap in (3, 6, 10, 1000):
    R.MAX_USES = cap
    uses, n_ev, cnt = {}, 0, {"P": 0, "S": 0}
    for e in sorted(iso["isolated"], key=lambda e: e["t"]):
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        d, _ = R.choose_donor(e, donors, uses, idx, kx, lat0, lon0)
        if d is None:
            continue
        uses[d["id"]] = uses.get(d["id"], 0) + 1; n_ev += 1
        for i in idx:
            s = codes[i]
            for ph in "PS":
                if e["snr"][i] <= 5 and e["picks"].get(s, {}).get(ph) is not None and d["picks"].get(s, {}).get(ph) is not None:
                    cnt[ph] += 1
    pw = {}
    for ph, p in (("P", 0.65), ("S", 0.77)):
        se = sqrt(2 * p * (1 - p) / max(cnt[ph], 1)) * DEFF[ph]   # design effect measured on V4
        pw[ph] = Phi((0.10 + 0.05) / se) - Phi((-0.10 + 0.05) / se)
    print(f"cap {cap:4d}: events with donor {n_ev} ({n_ev / len(iso['isolated']):.2f}); common real blocks <= 5: "
          f"P {cnt['P']} S {cnt['S']}; power per <= 5 cell at gap -0.05: P {pw['P']:.2f} S {pw['S']:.2f}; "
          f"joint (two cells) {pw['P'] * pw['S']:.2f}")

# review of b05f2d2, point A: how much do bigger donor groups (cap 10) inflate the variance? Measured on the real side
# only (no new PhaseNet): group-bootstrap sd of the PhaseNet pick rate of the real <= 5 common blocks, grouped by
# donor under each cap, over the binomial sd. Only events of the V4 run have real picks, so both caps are measured on
# them; the ratio cap 10 / cap 3 inflates the design effect measured above.
real = {}
for r in d4["rows"]:
    if r["arm"] == "real":
        real[(r["id"], r["sta"], r["ph"])] = r
print("\ndesign effect of the donor grouping on the real side (V4 real PhaseNet picks of events with a donor):")
base = {}
for cap in (3, 10):
    R.MAX_USES = cap
    uses, grp2 = {}, {}
    for e in sorted(iso["isolated"], key=lambda e: e["t"]):
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        d, _ = R.choose_donor(e, donors, uses, idx, kx, lat0, lon0)
        if d is None:
            continue
        uses[d["id"]] = uses.get(d["id"], 0) + 1
        for i in idx:
            s = codes[i]
            for ph in "PS":
                k = (e["id"], s, ph)
                if k in real and real[k]["snr"] <= 5 and d["picks"].get(s, {}).get(ph) is not None:
                    grp2.setdefault((ph, d["id"]), []).append(real[k]["picked"])
    for ph in "PS":
        G2 = [np.array(v, float) for (p, _), v in grp2.items() if p == ph]
        n = sum(len(g) for g in G2); p_ = sum(g.sum() for g in G2) / n
        rng = np.random.default_rng(20261128)
        bs = []
        for _ in range(2000):
            pick = rng.integers(0, len(G2), len(G2))
            bs.append(sum(G2[i].sum() for i in pick) / sum(len(G2[i]) for i in pick))
        de = float(np.std(bs)) / sqrt(p_ * (1 - p_) / n)
        base.setdefault(ph, {})[cap] = de
        print(f"  cap {cap:2d} {ph}: n {n} (only V4 events), groups {len(G2)}, real-side design effect {de:.2f}")
for ph in "PS":
    infl = base[ph][10] / base[ph][3]
    print(f"  {ph}: inflation cap 10 / cap 3 = {infl:.2f} -> design effect for the plan {DEFF[ph] * infl:.2f}")
    DEFF[ph] *= infl
R.MAX_USES = 10
print("power at cap 10 with the inflated design effect (common real blocks <= 5 as above: P 256, S 347):")
pw = {}
for ph, p, n in (("P", 0.65, 256), ("S", 0.77, 347)):
    se = sqrt(2 * p * (1 - p) / n) * DEFF[ph]
    pw[ph] = Phi(0.15 / se) - Phi(-0.05 / se)
print(f"  P {pw['P']:.2f} S {pw['S']:.2f} joint {pw['P'] * pw['S']:.2f}")
