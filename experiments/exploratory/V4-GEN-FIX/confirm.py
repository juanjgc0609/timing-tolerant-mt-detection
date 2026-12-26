"""V4-GEN-FIX confirmation with the corrected criterion (owner's choice of 26 December 2026, 11:18 UTC; card.md,
section "Confirmación"). Fixed before any byte of the new window is read.

Same arms, donor rule, scaling, PhaseNet and pick as run.py, with three changes only:
  - donor uses capped at 10 (run.MAX_USES), injection seed 20261231, new window 2019-08-22..09-05 (work folder);
  - measures 1 and 2 on COMMON blocks only: (event, station, phase) with an analyst pick on both the event and its
    donor;
  - measure 1 per cell (phase x band, real by its SNR, injected by its label): the injected rate reweighted to the real
    mix of sub-bands (<= 5: 0-2, 2-3, 3-4, 4-5; 5-15: 5-7, 7-10, 10-15; > 15: one); measure 2 unweighted on the
    common blocks; measure 3 (f_an_w per event) as before. Tolerances, zones, controls (on all blocks, as run.py),
    bootstrap by donor groups (10 000, seed 20261128): unchanged.

    python experiments/exploratory/V4-GEN-FIX/confirm.py count  --work /home/user/v5work
    python experiments/exploratory/V4-GEN-FIX/confirm.py picks  --work /home/user/v5work
    python experiments/exploratory/V4-GEN-FIX/confirm.py report --work /home/user/v5work
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("v4run", HERE / "run.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)
V3 = R.V3
R.MAX_USES = 10
R.SEED = 20261231
SUB = {"<=5": [(0, 2), (2, 3), (3, 4), (4, 5)], "5-15": [(5, 7), (7, 10), (10, 15)], ">15": [(15, np.inf)]}
BAND = {"<=5": (-np.inf, 5.0), "5-15": (5.0, 15.0), ">15": (15.0, np.inf)}
MIN_COMMON = 150
DEFF = {"P": 0.95, "S": 1.16}        # plan_confirm.py: design effect measured on V4, inflated to the 10-use cap
GAP_PLAN = -0.05                     # gap assumed in the power plan (result.md, "Propuesta")


def power(ph, p, n):
    """plan_confirm.py formula: P(|gap estimate| <= 0.10) when the true gap is GAP_PLAN, se = sqrt(2p(1-p)/n) * deff."""
    from math import erf, sqrt
    Phi = lambda z: 0.5 * (1 + erf(z / sqrt(2)))
    se = sqrt(2 * p * (1 - p) / max(n, 1)) * DEFF[ph]
    if se == 0:
        return 1.0
    return Phi((0.10 - GAP_PLAN) / se) - Phi((-0.10 - GAP_PLAN) / se)


def stage_count(a):
    """common real blocks per (phase, band) of the events that get a donor (analyst picks and real SNR only, no
    PhaseNet, no noise): decides the single extension to 2019-09-19 (card) before any measure."""
    W, WD = Path(a.work), Path(a.donors)
    iso, iso_d = json.load(open(W / "isolated.json")), json.load(open(WD / "isolated.json"))
    half = R.v3_half()
    donors = [d for d in iso_d["isolated"] if d["id"] in half]
    lat0, lon0 = iso["centre"]
    kx = 111.19 * np.cos(np.radians(lat0))
    codes = list(iso["stations"])
    uses, cnt, n_ev = {}, {}, 0
    for e in sorted(iso["isolated"], key=lambda e: e["t"]):
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        d, _ = R.choose_donor(e, donors, uses, idx, kx, lat0, lon0)
        if d is None:
            continue
        uses[d["id"]] = uses.get(d["id"], 0) + 1
        n_ev += 1
        for i in idx:
            s = codes[i]
            b = V3.BAND_NAMES[int(np.digitize(e["snr"][i], [5.0, 15.0], right=True))]
            for ph in "PS":
                if e["picks"].get(s, {}).get(ph) is not None and d["picks"].get(s, {}).get(ph) is not None:
                    cnt[(ph, b)] = cnt.get((ph, b), 0) + 1
    print(f"isolated {len(iso['isolated'])}; with donor {n_ev}; common real blocks by cell:")
    for k in sorted(cnt):
        print(f"  {k[0]} {k[1]:>4}: {cnt[k]}")
    low = [k for k in (("P", "<=5"), ("S", "<=5")) if cnt.get(k, 0) < MIN_COMMON]
    print("extension to 2019-09-19 needed: " + (f"YES ({low})" if low else "no"))


def stage_picks(a):
    R.stage_picks(a)
    W = Path(a.work)
    (W / "v4_picks_ridgecrest.json").rename(W / "confirm_picks_ridgecrest.json")


def common_table(rows, events):
    """arrays over COMMON blocks (event, station, phase with a reference arrival in both real and inj)."""
    eid = {e["id"]: k for k, e in enumerate(events)}
    B = {}
    for r in rows:
        if r["arm"] in ("real", "inj"):
            B.setdefault((r["id"], r["sta"], r["ph"]), {})[r["arm"]] = r
    C = [v for v in B.values() if "real" in v and "inj" in v]

    def col(arm, f, miss=np.nan):
        return np.array([miss if v[arm][f] is None else v[arm][f] for v in C], float)
    return dict(ev=np.array([eid[v["real"]["id"]] for v in C], int), ph=np.array([v["real"]["ph"] for v in C]),
                sta=np.array([v["real"]["sta"] for v in C]),
                snr_r=col("real", "snr"), pk_r=col("real", "picked").astype(bool), res_r=col("real", "res"),
                snr_i=col("inj", "snr"), pk_i=col("inj", "picked").astype(bool), res_i=col("inj", "res"))


def _wrsd(x, w):
    m = np.isfinite(x) & (w > 0)
    return V3._rsd(np.repeat(x[m], w[m])) if m.any() else np.nan


def cell_mix(K, ph, band):
    """per sub-band: real blocks, injected blocks; and the real mass dropped by the reweighting (no injected block)."""
    lo, hi = BAND[band]
    rm = (K["ph"] == ph) & (K["snr_r"] > lo) & (K["snr_r"] <= hi)
    im = (K["ph"] == ph) & np.isfinite(K["snr_i"]) & (K["snr_i"] > lo) & (K["snr_i"] <= hi)
    out, drop = [], 0
    for a_, b_ in SUB[band]:
        nr = int((rm & (K["snr_r"] > a_) & (K["snr_r"] <= b_)).sum())
        ni = int((im & (K["snr_i"] > a_) & (K["snr_i"] <= b_)).sum())
        out.append(f"{a_:g}-{b_:g}: real {nr} inj {ni}")
        drop += nr if ni == 0 else 0
    return out, drop, int(rm.sum())


def cell_stats(K, ph, band, cnt):
    """(n_real, rate_real, rate_inj reweighted to the real sub-band mix, gap, sd ratio inj/real) for one cell.
    Real blocks binned by real SNR, injected blocks by their label SNR. cnt: per-event bootstrap counts."""
    lo, hi = BAND[band]
    w = cnt[K["ev"]]
    rm = (K["ph"] == ph) & (K["snr_r"] > lo) & (K["snr_r"] <= hi) & (w > 0)
    im = (K["ph"] == ph) & np.isfinite(K["snr_i"]) & (K["snr_i"] > lo) & (K["snr_i"] <= hi) & (w > 0)
    nr = int(w[rm].sum())
    if nr == 0:
        return 0, np.nan, np.nan, np.nan, np.nan
    rr = float((w[rm] * K["pk_r"][rm]).sum() / nr)
    mix, ri = [], []
    for a_, b_ in SUB[band]:
        mix.append(w[rm & (K["snr_r"] > a_) & (K["snr_r"] <= b_)].sum())
        s = im & (K["snr_i"] > a_) & (K["snr_i"] <= b_)
        ri.append((w[s] * K["pk_i"][s]).sum() / w[s].sum() if w[s].sum() else np.nan)
    mix, ri = np.array(mix, float), np.array(ri, float)
    ok = np.isfinite(ri) & (mix > 0)
    rw = float((mix[ok] * ri[ok]).sum() / mix[ok].sum()) if ok.any() else np.nan
    sr = _wrsd(np.where(K["pk_r"] & rm, K["res_r"], np.nan), w)
    si = _wrsd(np.where(K["pk_i"] & im, K["res_i"], np.nan), w)
    return nr, rr, rw, rw - rr, (si / sr if sr > 0 else np.nan)


def stage_report(a):
    W = Path(a.work)
    d = json.load(open(W / "confirm_picks_ridgecrest.json"))
    rows, events = d["rows"], d["events"]
    T = V3.table(rows, events)
    lines = [f"V4 confirmation (corrected criterion), ridgecrest: {len(events)} events with donor, "
             f"{len(d['skipped'])} left out"]
    # controls on all blocks, exactly as run.py
    st_pos, f_pos = V3.stats(T, "pos")
    st_neg, _ = V3.stats(T, "neg")
    jud = [v for v in st_pos.values() if v["n"] >= V3.MIN_CELL]
    pos_ok = (all(abs(v["d_rate"]) <= 0.02 for v in jud)
              and all(0.9 <= v["ratio"] <= 1.1 for v in jud if np.isfinite(v["ratio"])) and abs(f_pos["d"]) <= 0.02)
    negP = [v for k, v in st_neg.items() if k[0] == "P" and v["n"] >= V3.MIN_CELL]
    neg_ok = bool(negP) and all(not (0.5 <= v["ratio"] <= 2.0) for v in negP)
    lines.append(f"positive control: {'PASSES' if pos_ok else 'FAILS'}; negative control: {'PASSES' if neg_ok else 'FAILS'}")
    K = common_table(rows, events)
    G = R.groups(events)
    rng = np.random.default_rng(V3.SEED_BOOT)
    sels = [np.concatenate([G[i] for i in rng.integers(0, len(G), len(G))])
            for _ in range(200 if a.quick else V3.NBOOT)]
    draws = [np.bincount(s_, minlength=len(events)) for s_ in sels]
    ones = np.ones(len(events), int)
    lines.append(f"common blocks {len(K['ev'])}; donor groups {len(G)}")
    body = ["", "[inj vs real, common blocks; measure 1 reweighted to the real sub-band mix]",
            "phase band   n_real rate_real rate_inj_rw  gap [95% CI]           sd ratio [95% CI]"]
    m1, m2 = {}, {}
    for ph in "PS":
        for band in ("<=5", "5-15", ">15"):
            n, rr, rw, g, sdr = cell_stats(K, ph, band, ones)
            bs = np.array([cell_stats(K, ph, band, w)[3:] for w in draws], float)
            ci_g = np.nanquantile(bs[:, 0], [.025, .975]); ci_r = np.nanquantile(bs[:, 1], [.025, .975])
            judged = n >= V3.MIN_CELL
            body.append(f"{ph:5} {band:5} {n:6d}  {rr:.3f}     {rw:.3f}       {g:+.3f} [{ci_g[0]:+.3f}, {ci_g[1]:+.3f}]"
                        f"   {sdr:.2f} [{ci_r[0]:.2f}, {ci_r[1]:.2f}]" + ("" if judged else "  (n < 10: not judged)")
                        + ("" if not judged or n >= MIN_COMMON else
                           f"  (below {MIN_COMMON}: power at gap {GAP_PLAN} = {power(ph, rr, n):.2f})"))
            mix, drop, nr_all = cell_mix(K, ph, band)
            body.append(f"      sub-bands {'; '.join(mix)}; real mass dropped by the reweighting "
                        f"{drop}/{nr_all} = {drop / nr_all if nr_all else 0:.3f}")
            if judged:
                m1[(ph, band)] = abs(g) / 0.10
                m2[(ph, band)] = max(0.5 / sdr, sdr / 2.0) if np.isfinite(sdr) and sdr > 0 else np.inf
    # descriptive only (declared 2026-12-26 12:20 UTC, before the report was run; does not change the zone): S cells
    # without the TOW2 S blocks, whose analyst S picks are often too early (signal-model thread, 0f2ff71)
    keep = ~((K["ph"] == "S") & (K["sta"] == "TOW2"))
    Kx = {k: v[keep] for k, v in K.items()}
    body.append(f"[descriptive] S cells without TOW2 (TOW2 S common blocks {int((~keep).sum())}):")
    for band in ("<=5", "5-15", ">15"):
        n, rr, rw, g, sdr = cell_stats(Kx, "S", band, ones)
        bs = np.array([cell_stats(Kx, "S", band, w)[3:] for w in draws], float)
        ci_g = np.nanquantile(bs[:, 0], [.025, .975]); ci_r = np.nanquantile(bs[:, 1], [.025, .975])
        lo, hi = BAND[band]
        tw = (K["ph"] == "S") & (K["sta"] == "TOW2")
        n_r = int((tw & (K["snr_r"] > lo) & (K["snr_r"] <= hi)).sum())
        n_i = int((tw & np.isfinite(K["snr_i"]) & (K["snr_i"] > lo) & (K["snr_i"] <= hi)).sum())
        body.append(f"  S {band:5} n {n:5d}  gap {g:+.3f} [{ci_g[0]:+.3f}, {ci_g[1]:+.3f}]  sd ratio {sdr:.2f} "
                    f"[{ci_r[0]:.2f}, {ci_r[1]:.2f}]; TOW2 blocks removed: real {n_r}, injected {n_i}")
    st_inj, f_inj = V3.stats(T, "inj")
    ff = np.array([V3.stats(T, "inj", s_)[1]["d"] for s_ in sels])
    body.append(f"f_an_w median: real {f_inj['med_b']:.3f}, inj {f_inj['med_a']:.3f}, diff {f_inj['d']:+.3f} "
                f"[{np.nanquantile(ff, .025):+.3f}, {np.nanquantile(ff, .975):+.3f}]")
    m3 = abs(f_inj["d"]) / 0.10
    worst = [max(m1.values()), max(m2.values()), m3]
    over = [x for x in worst if x > 1]
    zone = "Pasa" if not over else ("Cerca" if len(over) == 1 and over[0] < 1.5 else "Falla")
    body.append(f"measure 1 worst {worst[0]:.2f} x tol at {max(m1, key=m1.get)}; measure 2 worst {worst[1]:.2f} x tol "
                f"at {max(m2, key=m2.get)}; measure 3 {m3:.2f} x tol")
    # partial coverage (card, "Etiqueta cobertura parcial"; added after the run, review of 5ed3500: the rule was
    # registered but this line was missing from the report): > 25 % of events without donor, or > 15 % of the real
    # blocks of a <= 5 cell lost (same computation as run.py)
    n_all = len(events) + len(d["skipped"])
    f_ev = sum(s_["reason"] == "no donor" for s_ in d["skipped"]) / n_all
    f_cell, lost_kept = {}, {}
    for ph in "PS":
        for band in ("<=5", "5-15", ">15"):
            lost = d["blocks_without_donor"].get(f"{ph} {band} no donor", 0)
            kept = st_inj[(ph, band)]["n"]
            lost_kept[(ph, band)] = (lost, kept)
            if band == "<=5":
                f_cell[ph] = lost / (lost + kept) if lost + kept else 0.0
    partial = f_ev > 0.25 or any(v > 0.15 for v in f_cell.values())
    body.append("real blocks lost (events without donor) / kept, by cell: "
                + "; ".join(f"{k[0]} {k[1]} {v[0]}/{v[1]}" for k, v in lost_kept.items()))
    body.append(f"events without donor {f_ev:.3f}; <=5 real blocks lost P {f_cell['P']:.3f} S {f_cell['S']:.3f}"
                f" -> {'COBERTURA PARCIAL' if partial else 'coverage full'}")
    body.append(f"zone (Ridgecrest only, corrected criterion): {zone}{' con cobertura parcial' if partial else ''}")
    if pos_ok and neg_ok:
        lines += body
    else:
        (W / "confirm_report_ridgecrest_sealed.txt").write_text("\n".join(lines + body) + "\n")
        lines.append("controls fail: measures sealed until the owner decides")
    txt = "\n".join(lines)
    print(txt)
    (W / "confirm_report_ridgecrest.txt").write_text(txt + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["count", "picks", "report"])
    ap.add_argument("--work", required=True)
    ap.add_argument("--donors", default="/home/user/v3work")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--quick", action="store_true", help="fewer bootstrap draws (harness check only)")
    a = ap.parse_args()
    {"count": stage_count, "picks": stage_picks, "report": stage_report}[a.stage](a)
