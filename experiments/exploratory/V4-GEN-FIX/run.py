"""V4-GEN-FIX: the fixed generator (high-SNR EGF scaled down) against new isolated real events (card.md here).

Arms per new isolated event e (station set = stations with data for e):
  real  the record [t - 60, t + 90] s as it is;
  inj   a donor d (v3 half of D-3, SNR_med >= max(32, 4 x SNR_med(e)), <= 3 km horizontally and in depth, nearest,
        at most 3 uses) cut [t_d - 5, t_d + 35], tapered, scaled with the corrected label (egf_noise_in_snr, cap 0.25)
        so that its network label SNR equals SNR_med(e), placed with the generator's sub-sample shift into a quiet
        150 s noise window of the new period (neighbour-day rule, a window reused at most twice);
  pos   positive control: e's own EGF re-injected into its own record (identity of the harness, as V-3);
  neg   negative control: inj with a per-station timing error N(0, 0.3 s) on the waveform, not the labels.
Measures, PhaseNet, pick and report: those of V-3 (../V3-GEN-REALISM/run.py, imported), sub-sample pick; the
bootstrap resamples groups of events joined by a shared donor.

    python experiments/exploratory/V4-GEN-FIX/run.py picks  --work /home/user/v4work --donors /home/user/v3work
    python experiments/exploratory/V4-GEN-FIX/run.py report --work /home/user/v4work
"""
import argparse
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
_spec = importlib.util.spec_from_file_location("v3run", ROOT / "experiments/exploratory/V3-GEN-REALISM/run.py")
V3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V3)

FS, LEN, WIN0, PRE, POST, TAPER, PN = V3.FS, V3.LEN, V3.WIN0, V3.PRE, V3.POST, V3.TAPER, V3.PN
SEED = 20261228
MIN_OWN, RATIO, CAP = 32.0, 4.0, 0.25
MAX_KM, MAX_USES, MAX_NOISE_USES = 3.0, 3, 2
NEIGHBOUR = V3.NEIGHBOUR
ARMS = V3.ARMS


def v3_half():
    with open(ROOT / "data/manifests/d3_ridgecrest_2019/isolated_events.tsv") as f:
        return {r["scsn_id"] for r in csv.DictReader(f, delimiter="\t") if r["split"] == "v3"}


def choose_donor(e, donors, uses, codes_idx, kx, lat0, lon0):
    """nearest eligible donor (card rule) or None. Eligible: v3 half, SNR_med >= max(32, 4 x target), finite SNR on
    every station of e, <= 3 km horizontally and in depth, used fewer than 3 times."""
    need = max(MIN_OWN, RATIO * e["snr_med"])
    ex, ey = (e["lon"] - lon0) * kx, (e["lat"] - lat0) * 111.19
    best, bd = None, np.inf
    for d in donors:
        if d["snr_med"] < need or uses.get(d["id"], 0) >= MAX_USES:
            continue
        if not all(np.isfinite(d["snr"][i]) for i in codes_idx):
            continue
        dh = np.hypot((d["lon"] - lon0) * kx - ex, (d["lat"] - lat0) * 111.19 - ey)
        dz = abs(d["dep"] - e["dep"])
        if dh > MAX_KM or dz > MAX_KM:
            continue
        dist = float(np.hypot(dh, dz))
        if dist < bd:
            best, bd = d, dist
    return best, bd


def arrivals(ev, codes):
    a = np.full((len(codes), 2), np.nan)
    for i, s in enumerate(codes):
        for j, ph in enumerate("PS"):
            v = ev["picks"].get(s, {}).get(ph)
            if v is not None:
                a[i, j] = v
    return a


def stage_picks(a):
    import seisbench.models as sbm
    from ttmt.synth.inject import _taper, label_snr, solve_scale
    W, WD = Path(a.work), Path(a.donors)
    iso = json.load(open(W / "isolated.json"))
    iso_d = json.load(open(WD / "isolated.json"))
    half = v3_half()
    donors = [d for d in iso_d["isolated"] if d["id"] in half]
    L, LD = V3.Ridgecrest(W), V3.Ridgecrest(WD)
    lat0, lon0 = iso["centre"]
    assert iso_d["centre"] == iso["centre"] and iso_d["stations"] == iso["stations"]
    kx = 111.19 * np.cos(np.radians(lat0))
    codes_all = L.codes
    STA_all = np.array([[(iso["stations"][s][1] - lon0) * kx, (iso["stations"][s][0] - lat0) * 111.19, 0.0]
                        for s in codes_all])
    model = sbm.PhaseNet.from_pretrained("original", version_str="2")
    model.eval()
    n1 = V3._n1()
    rng = np.random.default_rng(SEED)
    n = int(LEN * FS)
    m = int((PRE + POST) * FS)
    tap = _taper(m, FS, TAPER)
    i_cut = int(round((-WIN0 - PRE) * FS))
    noise_uses, uses = {}, {}
    rows, ev_rows, skipped = [], [], []
    events = sorted(iso["isolated"], key=lambda e: e["t"])
    if a.limit:
        events = events[:a.limit]
    for ie, e in enumerate(events):
        have = [(i, s) for i, s in enumerate(codes_all) if np.isfinite(e["snr"][i])]
        idx = [i for i, _ in have]
        codes = [s for _, s in have]
        d, dist = choose_donor(e, donors, uses, idx, kx, lat0, lon0)
        if d is None:
            skipped.append(dict(id=e["id"], reason="no donor", snr_med=e["snr_med"]))
            continue
        t0 = e["t"] + WIN0
        real = [L.load(s, t0, t0 + LEN) for s in codes]
        td0 = d["t"] + WIN0
        drec = [LD.load(s, td0, td0 + LEN) for s in codes]
        if any(x is None for x in real) or any(x is None for x in drec):
            skipped.append(dict(id=e["id"], reason="real or donor window incomplete", snr_med=e["snr_med"]))
            continue
        real, drec = np.array(real), np.array(drec)
        # quiet noise window: own day, then the nearest days; first windows never used, then windows used once
        noise, qa, off_used = None, None, None
        for cap in range(1, MAX_NOISE_USES + 1):
            for off in NEIGHBOUR:
                cand = [q for q in L.noise_candidates(e["t"], off) if noise_uses.get(q, 0) < cap]
                rng.shuffle(cand)
                for q in cand:
                    arrs = [L.load(s, q, q + LEN) for s in codes]
                    if all(x is not None for x in arrs):
                        noise, qa, off_used = np.array(arrs), q, off
                        break
                if noise is not None:
                    break
            if noise is not None:
                break
        if noise is None:
            skipped.append(dict(id=e["id"], reason="no complete quiet noise window", snr_med=e["snr_med"]))
            continue
        noise_uses[qa] = noise_uses.get(qa, 0) + 1
        uses[d["id"]] = uses.get(d["id"], 0) + 1
        u = float(rng.uniform(0.0, 1.0))
        tim = rng.normal(0.0, V3.NEG_SD, len(codes))
        arr_e, arr_d = arrivals(e, codes), arrivals(d, codes)
        egf_e = real[:, :, i_cut:i_cut + m] * tap
        egf_d = drec[:, :, i_cut:i_cut + m] * tap
        t_new = qa + (-WIN0) + u / FS
        unit = V3.place(egf_d, n, FS, (t_new - PRE) - qa)
        tPn = t_new + arr_d[:, 0]
        sc = float(solve_scale(unit, noise, FS, tPn, e["snr_med"], CAP, qa, True))
        lab = label_snr(unit, noise, FS, tPn, sc, qa, egf_noise=True)
        inj = noise + sc * unit
        neg = noise + sc * V3.place(egf_d, n, FS, (t_new - PRE) - qa, extra=tim)
        bg = real.copy()
        bg[:, :, i_cut:i_cut + m] -= egf_e
        t_pos = e["t"] + u / FS
        pos = bg + V3.place(egf_e, n, FS, (t_pos - PRE) - t0)
        arms = {"real": (real, t0, e["t"], arr_e), "inj": (inj, qa, t_new, arr_d), "pos": (pos, t0, t_pos, arr_e),
                "neg": (neg, qa, t_new, arr_d)}
        xs, ts = [], []
        for arm in ARMS:
            x, ta, to, _ = arms[arm]
            i0 = int(round((to + PN[0] - ta) * FS))
            xs.append(x[:, :, i0:i0 + int((PN[1] - PN[0]) * FS)])
            ts.append(ta + i0 / FS)
        P = V3.phasenet_probs(model, xs, ts, codes)
        xyz_e = [(e["lon"] - lon0) * kx, (e["lat"] - lat0) * 111.19, max(e["dep"], 0.5)]
        xyz_d = [(d["lon"] - lon0) * kx, (d["lat"] - lat0) * 111.19, max(d["dep"], 0.5)]
        STA = STA_all[idx]
        ev = dict(id=e["id"], t=e["t"], mag=e["mag"], snr_med=e["snr_med"], n_sta=len(codes), donor=d["id"],
                  donor_snr_med=d["snr_med"], donor_dist_km=dist, scale=sc, label_med=float(np.nanmedian(lab)),
                  noise_start=qa, noise_day_offset=off_used, noise_use=noise_uses[qa], u=u)
        for k, arm in enumerate(ARMS):
            x, ta, to, arr = arms[arm]
            ev[f"fan_{arm}"] = V3.fan_w(n1, x, ta, to + arr, xyz_d if arm in ("inj", "neg") else xyz_e, STA)
            for i, s in enumerate(codes):
                for j, ph in enumerate("PS"):
                    if not np.isfinite(arr[i, j]):
                        continue
                    ok, r = V3.pick(P[(f"{s[:4]}{k}", ph)], to + arr[i, j], ph, sub=True)
                    snr_b = float(lab[i]) if arm in ("inj", "neg") else float(e["snr"][idx[i]])
                    rows.append(dict(id=e["id"], sta=s, ph=ph, arm=arm, snr=snr_b if np.isfinite(snr_b) else np.nan,
                                     picked=bool(ok), res=None if not ok else float(r)))
        ev_rows.append(ev)
        print(f"{ie + 1}/{len(events)} {e['id']} snr {e['snr_med']:.1f} donor {d['id']} ({d['snr_med']:.0f}, "
              f"{dist:.1f} km) sc {sc:.3f} label {ev['label_med']:.1f}", flush=True)
    json.dump(dict(seed=SEED, rows=rows, events=ev_rows, skipped=skipped,
                   blocks_without_donor=lost_blocks(iso, skipped, codes_all)),
              open(W / "v4_picks_ridgecrest.json", "w"))


def stage_count(a):
    """card, power: real blocks per (phase, band) of the events that have a donor, from analyst picks and real SNR
    only (no PhaseNet, no noise draw), to decide the single window extension before any measure."""
    W, WD = Path(a.work), Path(a.donors)
    iso, iso_d = json.load(open(W / "isolated.json")), json.load(open(WD / "isolated.json"))
    half = v3_half()
    donors = [d for d in iso_d["isolated"] if d["id"] in half]
    lat0, lon0 = iso["centre"]
    kx = 111.19 * np.cos(np.radians(lat0))
    codes_all = list(iso["stations"]) if isinstance(iso["stations"], dict) else iso["stations"]
    uses, cnt, no = {}, {}, 0
    for e in sorted(iso["isolated"], key=lambda e: e["t"]):
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        dn, _ = choose_donor(e, donors, uses, idx, kx, lat0, lon0)
        if dn is None:
            no += 1
            continue
        uses[dn["id"]] = uses.get(dn["id"], 0) + 1
        for i in idx:
            s = codes_all[i]
            b = V3.BAND_NAMES[int(np.digitize(e["snr"][i], [5.0, 15.0], right=True))]
            for ph in "PS":
                if e["picks"].get(s, {}).get(ph) is not None:
                    cnt[(ph, b)] = cnt.get((ph, b), 0) + 1
    n = len(iso["isolated"])
    print(f"isolated {n}; without donor {no} ({no / n:.3f}); real blocks with donor by cell:")
    for k in sorted(cnt):
        print(f"  {k[0]} {k[1]:>4}: {cnt[k]}")


def lost_blocks(iso, skipped, codes_all):
    """real blocks per (phase, band) of the events left out, from the analyst picks and real SNR (no PhaseNet)."""
    out = {}
    byid = {e["id"]: e for e in iso["isolated"]}
    for sk in skipped:
        e = byid[sk["id"]]
        for i, s in enumerate(codes_all):
            if not np.isfinite(e["snr"][i]):
                continue
            b = V3.BAND_NAMES[int(np.digitize(e["snr"][i], [5.0, 15.0], right=True))]
            for ph in "PS":
                if e["picks"].get(s, {}).get(ph) is not None:
                    key = f"{ph} {b} {sk['reason']}"
                    out[key] = out.get(key, 0) + 1
    return out


def groups(events):
    """connected components of the event-donor graph: events sharing a donor form one group."""
    g, by = {}, {}
    for k, e in enumerate(events):
        by.setdefault(e["donor"], []).append(k)
    return [v for v in by.values()]                  # each event has one donor, so components = donor groups


def stage_report(a):
    W = Path(a.work)
    d = json.load(open(W / "v4_picks_ridgecrest.json"))
    rows, events = d["rows"], d["events"]
    T = V3.table(rows, events)
    G = groups(events)
    rng = np.random.default_rng(V3.SEED_BOOT)

    def boot(A):
        out = []
        for _ in range(V3.NBOOT):
            pick = rng.integers(0, len(G), len(G))
            out.append(V3.stats(T, A, np.concatenate([G[i] for i in pick])))
        return out

    lines = [f"V4-GEN-FIX ridgecrest: {len(events)} events with donor, {len(d['skipped'])} left out, "
             f"{len(rows) // len(ARMS)} blocks per arm; {len(G)} donor groups"]
    reasons = {}
    for s in d["skipped"]:
        reasons[s["reason"]] = reasons.get(s["reason"], 0) + 1
    lines.append(f"left out: {reasons}")
    lines.append(f"real blocks of left-out events, by cell: {d['blocks_without_donor']}")
    lab = np.array([e["label_med"] / e["snr_med"] for e in events])
    lines.append(f"label / target SNR_med: median {np.median(lab):.4f}, min {lab.min():.4f}, max {lab.max():.4f}; "
                 f"scale max {max(e['scale'] for e in events):.3f}; at the 0.25 cap (target not reached) "
                 f"{sum(e['scale'] >= 0.2499 and e['label_med'] < 0.98 * e['snr_med'] for e in events)}; noise windows used twice "
                 f"{sum(e['noise_use'] == 2 for e in events)}")
    verdict, inj_start = {}, None
    for A in ("pos", "neg", "inj"):
        if A == "inj":
            inj_start = len(lines)
        st, fa = V3.stats(T, A)
        bs = boot(A) if A == "inj" else None
        lines.append(f"\n[{A} vs real]")
        lines.append("phase band   n   rate_real rate_arm  d_rate [95% CI]        sd_real  sd_arm  ratio [95% CI]")
        for key, v in st.items():
            ci_d = ci_r = ""
            if bs:
                dd = np.array([b[0][key]["d_rate"] for b in bs]); rr = np.array([b[0][key]["ratio"] for b in bs])
                ci_d = f"[{np.nanquantile(dd, .025):+.3f}, {np.nanquantile(dd, .975):+.3f}]"
                ci_r = f"[{np.nanquantile(rr, .025):.2f}, {np.nanquantile(rr, .975):.2f}]"
            lines.append(f"{key[0]:5} {key[1]:5} {v['n']:4d}  {v['rate_b']:.3f}     {v['rate_a']:.3f}    "
                         f"{v['d_rate']:+.3f} {ci_d:20} {v['sd_b']:.3f}   {v['sd_a']:.3f}   {v['ratio']:.2f} {ci_r}"
                         + ("" if v["n"] >= V3.MIN_CELL else "  (n < 10: reported, not judged)"))
        ci_f = ""
        if bs:
            ff = np.array([b[1]["d"] for b in bs])
            ci_f = f"[{np.nanquantile(ff, .025):+.3f}, {np.nanquantile(ff, .975):+.3f}]"
        lines.append(f"f_an_w median: real {fa['med_b']:.3f}, {A} {fa['med_a']:.3f}, diff {fa['d']:+.3f} {ci_f}")
        verdict[A] = (st, fa)
    pos_st, pos_f = verdict["pos"]
    jud = [v for v in pos_st.values() if v["n"] >= V3.MIN_CELL]
    pos_ok = (all(abs(v["d_rate"]) <= 0.02 for v in jud)
              and all(0.9 <= v["ratio"] <= 1.1 for v in jud if np.isfinite(v["ratio"])) and abs(pos_f["d"]) <= 0.02)
    negP = [v for k, v in verdict["neg"][0].items() if k[0] == "P" and v["n"] >= V3.MIN_CELL]
    neg_ok = bool(negP) and all(not (0.5 <= v["ratio"] <= 2.0) for v in negP)
    ctl_line = (f"\npositive control: {'PASSES' if pos_ok else 'FAILS'}; negative control: "
                f"{'PASSES' if neg_ok else 'FAILS'}")
    lines.append(ctl_line)
    st, fa = verdict["inj"]
    jud = {k: v for k, v in st.items() if v["n"] >= V3.MIN_CELL}
    m1 = {k: abs(v["d_rate"]) / 0.10 for k, v in jud.items()}
    m2 = {k: (max(0.5 / v["ratio"], v["ratio"] / 2.0) if np.isfinite(v["ratio"]) and v["ratio"] > 0 else np.inf)
          for k, v in jud.items()}
    m3 = abs(fa["d"]) / 0.10
    lines.append(f"measure 1 (pick rate): worst {max(m1.values()):.2f} x tol at {max(m1, key=m1.get)}")
    lines.append(f"measure 2 (sd ratio):  worst {max(m2.values()):.2f} x tol at {max(m2, key=m2.get)}")
    lines.append(f"measure 3 (f_an_w):    {m3:.2f} x tol")
    worst = [max(m1.values()), max(m2.values()), m3]          # one value per measure (card: "una sola medida")
    over = [x for x in worst if x > 1]
    zone = "Pasa" if not over else ("Cerca" if len(over) == 1 and over[0] < 1.5 else "Falla")
    n_le5 = {k: v["n"] for k, v in st.items() if k[1] == "<=5"}
    # partial coverage (card): > 25 % of events without donor, or > 15 % of the real blocks of a <= 5 cell
    n_all = len(events) + len(d["skipped"])
    f_ev = sum(s_["reason"] == "no donor" for s_ in d["skipped"]) / n_all
    f_cell = {}
    for ph in "PS":
        lost = d["blocks_without_donor"].get(f"{ph} <=5 no donor", 0)
        kept = st[(ph, "<=5")]["n"]
        f_cell[ph] = lost / (lost + kept) if lost + kept else 0.0
    partial = f_ev > 0.25 or any(v > 0.15 for v in f_cell.values())
    lines.append(f"events without donor {f_ev:.3f}; <=5 real blocks lost P {f_cell['P']:.3f} S {f_cell['S']:.3f}"
                 f" -> {'COBERTURA PARCIAL' if partial else 'coverage full'}")
    lines.append(f"zone (Ridgecrest only): {zone}{' con cobertura parcial' if partial else ''}; "
                 f"<=5 cells n {n_le5} (card minimum 150)")
    if not (pos_ok and neg_ok):
        (W / "v4_report_ridgecrest_sealed.txt").write_text("\n".join(lines) + "\n")
        lines = lines[:inj_start] + [ctl_line, "controls fail: measures sealed until the owner decides"]
    txt = "\n".join(lines)
    print(txt)
    (W / "v4_report_ridgecrest.txt").write_text(txt + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["count", "picks", "report"])
    ap.add_argument("--work", required=True)
    ap.add_argument("--donors", default="/home/user/v3work")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    {"count": stage_count, "picks": stage_picks, "report": stage_report}[a.stage](a)
