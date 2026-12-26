"""V-3: realism of the semi-synthetic generator against isolated real events (card.md in this folder).

Arms per isolated event (station set = stations with data for the event):
  real  the record [t - 60, t + 90] s as it is;
  inj   the generator's injection (ttmt.synth.inject._taper, _shift, scale 1) of the EGF [t - 5, t + 35] into a quiet
        150 s window of real noise of the same stations and day, origin at a + 60 s + u / fs, u ~ U[0, 1);
  pos   positive control: the EGF re-injected with the same sub-sample shift into its own record from which it was
        first removed (background = record - tapered EGF in place);
  neg   negative control: as inj, with a per-station timing error N(0, 0.3 s) applied to the waveform but not to the
        labels (the generator's timing_event_sd).
Measures (card): PhaseNet pick rate and robust sd of pick residuals per phase and SNR band; f_an_w (fraction of the
read vector in the span of Q_w, FE-FIX step 3) per event.

    python experiments/exploratory/V3-GEN-REALISM/run.py picks  --work W --net ridgecrest   (PhaseNet, f_an_w)
    python experiments/exploratory/V3-GEN-REALISM/run.py report --work W --net ridgecrest   (bootstrap, zones)
"""
import argparse
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools" / "data"))

FS = 100.0
SEED_INJ, SEED_BOOT, NBOOT = 20261225, 20261128, 10000
SEED_REPEAT = 20261226                                  # repeat after the generator fix (card, "Repetición")
NEIGHBOUR = (0, -1, 1, -2, 2, -3, 3)                    # repeat: own day, then the nearest days, previous first
PRE, POST, TAPER = 5.0, 35.0, 0.5                     # generator: EGF cut and taper
WIN0 = -60.0                                           # arrays start at origin - 60 s, length 150 s
LEN = 150.0
PN = (-30.0, 60.0)                                     # PhaseNet window around the origin
HALF = {"P": 1.0, "S": 1.5}                            # realdata.pick_event half windows
THR = 0.3
NEG_SD = 0.3
QUIET = 60.0
BANDS = ((-np.inf, 5.0), (5.0, 15.0), (15.0, np.inf))
BAND_NAMES = ("<=5", "5-15", ">15")
MIN_CELL = 10
ARMS = ("real", "inj", "pos", "neg")


def _n1():
    spec = importlib.util.spec_from_file_location("n1", ROOT / "experiments/exploratory/N1-STACK/run.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _utc_day(t):
    return datetime.fromtimestamp(t, timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)


def place(unit_src, n, fs, t_cut_rel, extra=None):
    """the generator's placement (inject.realise): EGF window unit_src (ns, 3, m) cut at t_cut_rel s after the array
    start, sub-sample shift by the fractional part, optional per-station extra delays (s). Returns (ns, 3, n)."""
    from ttmt.synth.inject import _shift
    i0 = int(np.floor(t_cut_rel * fs))
    frac = t_cut_rel * fs - i0
    w = _shift(unit_src, fs, frac / fs)
    out = np.zeros((w.shape[0], 3, n))
    j0, j1 = max(i0, 0), min(i0 + w.shape[-1], n)
    for i in range(w.shape[0]):
        wi = _shift(w[i], fs, extra[i]) if extra is not None and extra[i] else w[i]
        out[i, :, j0:j1] = wi[:, j0 - i0:j1 - i0]
    return out


def quiet_windows(day_events, day, n_win):
    """starts (epoch s) of the 150 s windows of a day with no catalogued origin within QUIET s of the window."""
    t = np.sort(np.asarray(day_events, float))
    d0 = day.timestamp()
    out = []
    for k in range(n_win):
        a = d0 + k * LEN
        if a + LEN > d0 + 86400:
            break
        if not ((t >= a - QUIET) & (t <= a + LEN + QUIET)).any():
            out.append(a)
    return out


def phasenet_probs(model, arrays, t_starts, codes):
    """per array (ns, 3, n) at FS with its start time: dict code -> (tP_prob, tS_prob, t0, dt)."""
    import obspy
    st = obspy.Stream()
    for k, (x, t0) in enumerate(zip(arrays, t_starts)):
        for i, c in enumerate(codes):
            for j, ch in enumerate(("HHE", "HHN", "HHZ")):
                tr = obspy.Trace(np.asarray(x[i, j], np.float32))
                tr.stats.network, tr.stats.station, tr.stats.location = "XX", f"{c[:4]}{k}", ""
                tr.stats.channel, tr.stats.sampling_rate = ch, FS
                tr.stats.starttime = obspy.UTCDateTime(t0)
                st.append(tr)
    ann = model.annotate(st)
    out = {}
    for tr in ann:
        ph = tr.stats.channel.split("_")[-1]
        if ph not in ("P", "S"):
            continue
        out[(tr.stats.station, ph)] = (tr.data.astype(float), tr.stats.starttime.timestamp, tr.stats.delta)
    return out


def pick(prob, t_arr, ph, sub=False):
    """(picked, residual) from a probability trace (data, t0, dt) around the labelled arrival. sub: sub-sample peak
    by a parabola through the peak and its neighbours (audit diagnostic only, not the card's measure)."""
    data, t0, dt = prob
    a = int(np.ceil((t_arr - HALF[ph] - t0) / dt))
    b = int(np.floor((t_arr + HALF[ph] - t0) / dt)) + 1
    a, b = max(a, 0), min(b, len(data))
    if b <= a:
        return False, np.nan
    k = a + int(np.argmax(data[a:b]))
    if data[k] < THR:
        return False, np.nan
    d = 0.0
    if sub and 0 < k < len(data) - 1:
        den = data[k - 1] - 2 * data[k] + data[k + 1]
        d = 0.5 * (data[k - 1] - data[k + 1]) / den if den < 0 else 0.0
    return True, t0 + (k + d) * dt - t_arr


def own_snr(x, t_start, tP):
    """card SNR of one arm's own record (ns, 3, n): signal and noise both read from that record (audit diagnostic)."""
    from ttmt.synth.inject import card_snr
    return card_snr(x, x, FS, tP, t_start)


def fan_w(n1, x, t_start, arr, xyz, STA):
    """f_an_w of FE-FIX step 3: fraction of ||v||^2 in span(diag(1/sd) G); sd from the first 50 s (noise only)."""
    from ttmt.radiation import basis, radiation_operator
    D = n1.pre16(x)
    mf = n1.matched(D)
    nn = int(50.0 * n1.FS16)
    sd = n1.station_sd(mf[:, :, :nn])
    R = mf / sd[:, None, None]
    v = n1.read_at_best(R, arr, t_start).reshape(-1)
    w = np.tile(np.repeat(1.0 / sd, 3), 2)
    vv = float(v @ v)
    if vv <= 0:
        return np.nan
    y = v @ basis(w[:, None] * radiation_operator(np.asarray(xyz, float), STA))
    return float(y @ y) / vv


class Ridgecrest:
    """day files of scedc-pds (tools/data/ridgecrest_isolated.py fetch); quiet windows on the 150 s grid of the day."""

    def __init__(self, W):
        import ridgecrest_isolated as RI
        self.RI, self.W, self.codes = RI, W, RI.STATIONS
        self.by_day = {}
        for e in json.load(open(W / "events.json")):
            self.by_day.setdefault(_utc_day(e["t"]).timestamp(), []).append(e["t"])

    def load(self, s, t0, t1):
        return self.RI.load_station(self.W, _utc_day(t0 + 61.0), s, t0, t1)

    def noise_candidates(self, t, off=0):
        day = _utc_day(t + off * 86400.0)
        if day.timestamp() not in self.by_day:
            return []
        return quiet_windows(self.by_day[day.timestamp()], day, int(86400 // LEN))


class Hinet:
    """npz windows (7, 3, n) of tools/data/hinet_isolated_fetch.py waves; quiet windows = the day's pool."""

    def __init__(self, W, iso):
        import hinet_isolated_fetch as HF
        self.HF, self.W, self.codes, self.pool = HF, W, HF.STATIONS, iso["noise_pool"]

    def load(self, s, t0, t1):
        f = self.W / "win" / f"win_{int(round(t0))}.npz"
        if not f.exists():
            return None
        x = np.load(f)["data"][self.codes.index(s)]
        n = int(round((t1 - t0) * FS))
        return x[:, :n] if np.isfinite(x[:, :n]).all() and x.shape[-1] >= n else None

    def noise_candidates(self, t, off=0):
        d = datetime.fromtimestamp(t + off * 86400.0, self.HF.JST).replace(hour=0, minute=0, second=0, microsecond=0)
        return list(self.pool.get(str(int(d.timestamp())), []))


def stage_picks(a):
    import seisbench.models as sbm
    W = Path(a.work)
    iso = json.load(open(W / "isolated.json"))
    L = Ridgecrest(W) if a.net == "ridgecrest" else Hinet(W, iso)
    lat0, lon0 = iso["centre"]
    kx = 111.19 * np.cos(np.radians(lat0))
    codes_all = L.codes
    STA_all = np.array([[(iso["stations"][s][1] - lon0) * kx, (iso["stations"][s][0] - lat0) * 111.19, 0.0]
                        for s in codes_all])
    model = sbm.PhaseNet.from_pretrained("original", version_str="2")
    model.eval()
    n1 = _n1()
    rng = np.random.default_rng(SEED_REPEAT if a.repeat else SEED_INJ)
    from ttmt.synth.inject import _taper
    n = int(LEN * FS)
    used_noise = set()
    rows, ev_rows, skipped = [], [], []
    events = sorted(iso["isolated"], key=lambda e: e["t"])
    if a.limit:
        events = events[:a.limit]
    for ie, e in enumerate(events):
        t0 = e["t"] + WIN0
        have = [(i, s) for i, s in enumerate(codes_all) if np.isfinite(e["snr"][i])]
        idx = [i for i, _ in have]
        codes = [s for _, s in have]
        real = []
        for s in codes:
            real.append(L.load(s, t0, t0 + LEN))
        if any(x is None for x in real):
            skipped.append(dict(id=e["id"], reason="real window incomplete"))
            continue
        real = np.array(real)
        # quiet noise window with all these stations complete (seeded draw, no reuse); run 1: same day only;
        # repeat: the same day, then the nearest days, previous first (card, deviation 1)
        noise, qa, off_used = None, None, None
        for off in (NEIGHBOUR if a.repeat else (0,)):
            cand = [q for q in L.noise_candidates(e["t"], off) if q not in used_noise]
            rng.shuffle(cand)
            for q in cand:
                arrs = [L.load(s, q, q + LEN) for s in codes]
                if all(x is not None for x in arrs):
                    noise, qa, off_used = np.array(arrs), q, off
                    break
            if noise is not None:
                break
        if noise is None:
            skipped.append(dict(id=e["id"], reason="no complete quiet noise window left that day"))
            continue
        used_noise.add(qa)
        u = float(rng.uniform(0.0, 1.0))
        tim = rng.normal(0.0, NEG_SD, len(codes))
        i_cut = int(round((-WIN0 - PRE) * FS))
        egf = real[:, :, i_cut:i_cut + int((PRE + POST) * FS)] * _taper(int((PRE + POST) * FS), FS, TAPER)
        # inj: origin at qa + 60 + u / FS (array start qa); cut time relative to the array = 60 - 5 + u / FS
        t_new = qa + (-WIN0) + u / FS
        inj = noise + place(egf, n, FS, (t_new - PRE) - qa)
        neg = noise + place(egf, n, FS, (t_new - PRE) - qa, extra=tim)
        # pos: background = real - EGF in place; then the EGF back with the same sub-sample shift
        bg = real.copy()
        bg[:, :, i_cut:i_cut + egf.shape[-1]] -= egf
        t_pos = e["t"] + u / FS
        pos = bg + place(egf, n, FS, (t_pos - PRE) - t0)
        arms = {"real": (real, t0, e["t"]), "inj": (inj, qa, t_new), "pos": (pos, t0, t_pos), "neg": (neg, qa, t_new)}
        # PhaseNet on [origin - 30, origin + 60] of every arm (integer-sample window starts)
        xs, ts = [], []
        for arm in ARMS:
            x, ta, to = arms[arm]
            i0 = int(round((to + PN[0] - ta) * FS))
            xs.append(x[:, :, i0:i0 + int((PN[1] - PN[0]) * FS)])
            ts.append(ta + i0 / FS)
        P = phasenet_probs(model, xs, ts, codes)
        ex, ey = (e["lon"] - lon0) * kx, (e["lat"] - lat0) * 111.19
        xyz = [ex, ey, max(e["dep"], 0.5)]
        STA = STA_all[idx]
        arr_rel = np.full((len(codes), 2), np.nan)
        for i, s in enumerate(codes):
            for j, ph in enumerate("PS"):
                v = e["picks"].get(s, {}).get(ph)
                if v is not None:
                    arr_rel[i, j] = v
        ev = dict(id=e["id"], t=e["t"], mag=e["mag"], snr_med=e["snr_med"], n_sta=len(codes), noise_start=qa, u=u,
                  noise_day_offset=off_used)
        if a.repeat:
            from ttmt.synth.inject import label_snr
            from ttmt.synth.realdata import bandpass
            tPn = t_new + arr_rel[:, 0]
            lab = label_snr(place(egf, n, FS, (t_new - PRE) - qa), noise, FS, tPn, 1.0, qa, egf_noise=True)
            # diagnostic (review of 0af4856): noise level of the injected window against the event's own pre-event noise
            sd_n = np.std(bandpass(noise[:, 2], FS)[:, :int(50 * FS)], axis=-1)
            sd_r = np.std(bandpass(real[:, 2], FS)[:, :int(50 * FS)], axis=-1)
            ev["noise_sd_ratio"] = float(np.median(sd_n / sd_r))
        for k, arm in enumerate(ARMS):
            x, ta, to = arms[arm]
            ev[f"fan_{arm}"] = fan_w(n1, x, ta, to + arr_rel, xyz, STA)
            osnr = own_snr(x, ta, to + arr_rel[:, 0])
            for i, s in enumerate(codes):
                for j, ph in enumerate("PS"):
                    if not np.isfinite(arr_rel[i, j]):
                        continue
                    pr = P[(f"{s[:4]}{k}", ph)]
                    ok, r = pick(pr, to + arr_rel[i, j], ph, sub=a.repeat)
                    _ok, rs = pick(pr, to + arr_rel[i, j], ph, sub=True)
                    snr_b = float(e["snr"][idx[i]])
                    if a.repeat and arm in ("inj", "neg"):
                        snr_b = float(lab[i]) if np.isfinite(lab[i]) else np.nan    # the fixed generator label
                    rows.append(dict(id=e["id"], sta=s, ph=ph, arm=arm, snr=snr_b, picked=bool(ok),
                                     res=None if not ok else float(r), res_sub=None if not ok else float(rs),
                                     own_snr=float(osnr[i]) if np.isfinite(osnr[i]) else None))
        ev_rows.append(ev)
        print(f"{ie + 1}/{len(events)} {e['id']} M{e['mag']} ns {len(codes)} fan real {ev['fan_real']:.3f} "
              f"inj {ev['fan_inj']:.3f} pos {ev['fan_pos']:.3f}", flush=True)
    json.dump(dict(net=a.net, repeat=bool(a.repeat), seed_inj=SEED_REPEAT if a.repeat else SEED_INJ, thr=THR, half=HALF, rows=rows, events=ev_rows, skipped=skipped),
              open(W / f"v3_picks_{a.net}{'_repeat' if a.repeat else ''}.json", "w"))


# ------------------------------------------------------------------------------------------------ report
def table(rows, events):
    """row arrays: event index, arm index, phase (0 P, 1 S), band index, picked, residual."""
    eid = {e["id"]: k for k, e in enumerate(events)}
    ev = np.array([eid[r["id"]] for r in rows])
    arm = np.array([ARMS.index(r["arm"]) for r in rows])
    ph = np.array([0 if r["ph"] == "P" else 1 for r in rows])
    snr = np.array([r["snr"] for r in rows])
    band = np.where(np.isfinite(snr), np.digitize(snr, [5.0, 15.0], right=True), -1)   # (<=5], (5, 15], >15
    pk = np.array([r["picked"] for r in rows], bool)
    res = np.array([np.nan if r["res"] is None else r["res"] for r in rows])
    fan = np.array([[e[f"fan_{a_}"] for a_ in ARMS] for e in events])
    return dict(ev=ev, arm=arm, ph=ph, band=band, pk=pk, res=res, fan=fan)


def _rsd(x):
    x = x[np.isfinite(x)]
    return 1.4826 * float(np.median(np.abs(x - np.median(x)))) if len(x) >= 3 else np.nan


def stats(T, A, sel=None):
    """per (phase, band): n, rates, diff, robust sds, ratio, arm A against real; and the f_an_w median difference.
    sel: event indices (with repetition) of a bootstrap draw, or None for all."""
    if sel is None:
        rows = np.arange(len(T["ev"])); evs = np.arange(len(T["fan"]))
    else:
        cnt = np.bincount(sel, minlength=len(T["fan"]))
        rows = np.repeat(np.arange(len(T["ev"])), cnt[T["ev"]]); evs = sel
    a_ = ARMS.index(A)
    out = {}
    for p in (0, 1):
        for b in range(3):
            m = rows[(T["ph"][rows] == p) & (T["band"][rows] == b)]
            ra, rb = m[T["arm"][m] == a_], m[T["arm"][m] == 0]
            rate_a = T["pk"][ra].mean() if len(ra) else np.nan
            rate_b = T["pk"][rb].mean() if len(rb) else np.nan
            sa = _rsd(T["res"][ra][T["pk"][ra]]); sb = _rsd(T["res"][rb][T["pk"][rb]])
            out[("PS"[p], BAND_NAMES[b])] = dict(n=min(len(rb), len(ra)), rate_a=rate_a, rate_b=rate_b, d_rate=rate_a - rate_b,
                                                 sd_a=sa, sd_b=sb, ratio=sa / sb if sb > 0 else np.nan)
    fa = float(np.nanmedian(T["fan"][evs, a_])); fb = float(np.nanmedian(T["fan"][evs, 0]))
    return out, dict(med_a=fa, med_b=fb, d=fa - fb)


def boot(T, A):
    rng = np.random.default_rng(SEED_BOOT)
    m = len(T["fan"])
    return [stats(T, A, rng.integers(0, m, m)) for _ in range(NBOOT)]


def stage_report(a):
    W = Path(a.work)
    tag = "_repeat" if a.repeat else ""
    d = json.load(open(W / f"v3_picks_{a.net}{tag}.json"))
    rows, events = d["rows"], d["events"]
    lines = [f"V-3 {a.net}: {len(events)} isolated events, {len(rows) // len(ARMS)} (event, station, phase) blocks"]
    verdict = {}
    T = table(rows, events)
    inj_start = None
    for A in ("pos", "neg", "inj"):
        if A == "inj":
            inj_start = len(lines)
        st, fa = stats(T, A)
        bs = boot(T, A) if A == "inj" or a.boot_controls else None
        lines.append(f"\n[{A} vs real]")
        lines.append("phase band   n   rate_real rate_arm  d_rate [95% CI]        sd_real  sd_arm  ratio [95% CI]")
        for key, v in st.items():
            ci_d = ci_r = ""
            if bs:
                dd = np.array([b[0][key]["d_rate"] for b in bs]); rr = np.array([b[0][key]["ratio"] for b in bs])
                ci_d = f"[{np.nanquantile(dd, .025):+.3f}, {np.nanquantile(dd, .975):+.3f}]"
                ci_r = f"[{np.nanquantile(rr, .025):.2f}, {np.nanquantile(rr, .975):.2f}]"
            judged = v["n"] >= MIN_CELL
            lines.append(f"{key[0]:5} {key[1]:5} {v['n']:4d}  {v['rate_b']:.3f}     {v['rate_a']:.3f}    "
                         f"{v['d_rate']:+.3f} {ci_d:20} {v['sd_b']:.3f}   {v['sd_a']:.3f}   {v['ratio']:.2f} {ci_r}"
                         + ("" if judged else "  (n < 10: reported, not judged)"))
        ci_f = ""
        if bs:
            ff = np.array([b[1]["d"] for b in bs])
            ci_f = f"[{np.nanquantile(ff, .025):+.3f}, {np.nanquantile(ff, .975):+.3f}]"
        lines.append(f"f_an_w median: real {fa['med_b']:.3f}, {A} {fa['med_a']:.3f}, diff {fa['d']:+.3f} {ci_f}")
        verdict[A] = (st, fa)
    # control checks (card)
    pos_st, pos_f = verdict["pos"]
    jud = [v for v in pos_st.values() if v["n"] >= MIN_CELL]
    pos_ok = (all(abs(v["d_rate"]) <= 0.02 for v in jud) and all(0.9 <= v["ratio"] <= 1.1 for v in jud
                                                                    if np.isfinite(v["ratio"]))
              and abs(pos_f["d"]) <= 0.02)
    neg_st, _ = verdict["neg"]
    negP = [v for k, v in neg_st.items() if k[0] == "P" and v["n"] >= MIN_CELL]
    neg_ok = bool(negP) and all(not (0.5 <= v["ratio"] <= 2.0) for v in negP)
    ctl_line = (f"\npositive control: {'PASSES' if pos_ok else 'FAILS'}; negative control (P out of [0.5, 2] in every "
                f"judged band): {'PASSES' if neg_ok else 'FAILS'}")
    lines.append(ctl_line)
    st, fa = verdict["inj"]
    jud = {k: v for k, v in st.items() if v["n"] >= MIN_CELL}
    m1 = [abs(v["d_rate"]) / 0.10 for v in jud.values()]
    m2 = []
    for v in jud.values():
        r = v["ratio"]
        m2.append(max(0.5 / r, r / 2.0) if np.isfinite(r) and r > 0 else np.inf)
    m3 = abs(fa["d"]) / 0.10
    def zone(x):                 # x = |deviation| / tolerance (1 = at the limit)
        return "in" if x <= 1 else ("near" if x < 1.5 else "out")
    z1 = [zone(x) for x in m1]; z2 = [zone(x) for x in m2]; z3 = zone(m3)
    lines.append(f"measure 1 (pick rate): {'in' if all(z == 'in' for z in z1) else 'OUT'} (worst {max(m1):.2f} x tol)")
    lines.append(f"measure 2 (sd ratio):  {'in' if all(z == 'in' for z in z2) else 'OUT'} (worst {max(m2):.2f} x tol)")
    lines.append(f"measure 3 (f_an_w):    {z3} ({m3:.2f} x tol)")
    lines.append("(network-level zone needs both networks; see card)")
    if a.repeat:
        offs = [e.get("noise_day_offset") for e in events]
        rat = np.array([e.get("noise_sd_ratio", np.nan) for e in events], float)
        own = np.array([o == 0 for o in offs])
        lines.append(f"noise: own day {own.sum()}, neighbour day {(~own).sum()}; injected-window / own pre-event noise sd, "
                     f"median: own day {np.nanmedian(rat[own]) if own.any() else float('nan'):.3f}, neighbour "
                     f"{np.nanmedian(rat[~own]) if (~own).any() else float('nan'):.3f} (diagnostic)")
        if not (pos_ok and neg_ok):          # learning log 25 Dec: the real measure is shown only after the controls pass
            ctl = lines[:inj_start] + [ctl_line]
            (W / f"v3_report_{a.net}{tag}_sealed.txt").write_text("\n".join(lines) + "\n")
            lines = ctl + ["controls fail: the injected-vs-real measures are sealed in the _sealed file until the owner decides"]
    txt = "\n".join(lines)
    print(txt)
    (W / f"v3_report_{a.net}{tag}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["picks", "report"])
    ap.add_argument("--work", required=True)
    ap.add_argument("--net", default="ridgecrest")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--boot-controls", action="store_true")
    ap.add_argument("--repeat", action="store_true", help="repeat after the generator fix (card, Repetición)")
    a = ap.parse_args()
    {"picks": stage_picks, "report": stage_report}[a.stage](a)
