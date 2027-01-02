"""LIMITS E1' runner (card: experiments/exploratory/LIMITS/card.md, amendment 2 and its fixes; owner's choice of
1 January 2027, 23:11 UTC, "Sí, usar E1'"). Written before any run; nothing here has read real data.

Detection curves with known truth: real recorded Hi-net events (templates) scaled to a known whitened energy lambda and
added to real same-day noise windows of the gcal-half days; Pd(lambda) of the oracle (matched filter with the exact
injected template), of (b) (energy at known time and place), of arm D (P1's Hi-net cells: straight ray, registered;
1-D ray) and, secondary, of the frozen a6 GaMMA and PyOcto; lambda_50 per method from a probit fit in dB; the method
gap split into search price and model, with a bootstrap over templates that keeps each template's pair together.

Stages (laptop; no cloud default paths):
  templates  --out DIR                          template list from the Hi-net tune record (realdata.load_record)
  curves     --templates DIR --work W --sample F --out OUT.json [--stage 1|2 --centres C.json] [--smoke]
             [--methods oracle,energy,armd,armd_ray,gamma,pyocto] [--picker phasenet|synthetic]
  fit        --curves OUT.json [...] --out FIT.json
  fake       --work EMPTY_DIR                   end-to-end check on fake data (cloud), synthetic picker
W is the folder of tools/data/hinet_isolated_fetch.py (isolated.json with noise_pool, win/win_<t0>.npz (7, 3, n) at
100 Hz); F lists the 80 gcal-half sample ids (one per line, from the GCAL Hi-net run's rows). Only the noise windows
of those days are read; no event window of the 80 and nothing of the v3 half.

Declared implementation details (card amendment 2; anything else is a deviation to declare):
- window per station [P - 0.5 s, S + 2 s] (template catalogue origin, JMA2001 first arrivals); channels where the
  template's card SNR in that window is < 5 are injected but add nothing to lambda or to the oracle;
- whitening: AR(8) per channel fitted on the day's threshold-noise windows (limits.fit_ar);
- lambda = c^2 (||W t||^2 - E||W n_t||^2) on the kept channels and windows, E||W n_t||^2 from the template's own
  event-free 60 s before P (the nearest event-free 60 s otherwise, recorded);
- noise windows split by sha256(str(t0) + "|limits-e1p-v1") into threshold (even) and injection (odd) halves;
- arm D runs on the slice [origin - 12 s, origin + 45 s] of the window with t1 = origin + 12 s (4 origin cores), its
  M0 covariance on that slice (P1 uses the whole record: declared difference); threshold at 30 false detections per
  hour from the same slices of the threshold-noise windows (stats.operating_point); hit = a detection with score >=
  threshold within stats.TOL_S and stats.TOL_KM of the injected origin;
- oracle threshold at alpha_1 = 30 L / 3600 (L = span of the kept windows) empirical; at the search level 8.3e-9
  theoretical (Gaussian z on the standardised statistic) and, as a sensitivity, a generalised-Pareto tail fitted
  above the 0.99 quantile of the noise statistic.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import genpareto, norm

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from ttmt import limits as L                                          # noqa: E402
from ttmt import stats as ST                                          # noqa: E402
from ttmt.synth import realdata as RD                                 # noqa: E402
from ttmt.synth.media import first_arrival                            # noqa: E402

FS = 100.0
STATIONS = ["ATKH", "INWH", "NAZH", "ONIH", "THTH", "TSTH", "YNZH"]
BAND = (2.0, 8.0)
PRE, POST, WIN0 = 0.5, 2.0, -60.0                  # window around arrivals; event windows start 60 s before origin
BUDGET, ALPHA_SEARCH = 30.0, 30.0 / (3600 * 100 * 1e4)
SNR_TEMPLATE, SNR_CHANNEL, MIN_STA = 20.0, 5.0, 5
SEED = 20270105
STAGE1_DB = np.arange(0.0, 45.1, 3.0)              # relative to z(alpha_1)^2
STAGE2_DB = np.arange(-6.0, 6.1, 1.0)
NREP = {1: 10, 2: 40}
SL_PRE, SL_POST, SCAN = 12.0, 45.0, 12.0           # arm D slice and scanned origin span
SCAN_LO, SCAN_HI = SL_PRE - SCAN / 2, SL_PRE + SCAN / 2   # origins kept: [6, 18) s of the slice = SCAN s (review e8d0eb0)


def restrict_scan(d):
    """keep arm D detections with origin in [SCAN_LO, SCAN_HI): the span that the false-rate hours count."""
    from ttmt.atlas.schema import Detections
    k = (d.t >= SCAN_LO) & (d.t < SCAN_HI)
    return Detections(d.t[k], np.asarray(d.xyz).reshape(-1, 3)[k], d.s[k], dict(getattr(d, "meta", {}) or {}))


def noise_threshold(scores, n_slices, accept_empty=False):
    """arm D operating point at BUDGET per hour from the scores of all detections on n_slices noise slices of SCAN s
    each (all false). No score at all -> -inf (every detection counts) only after an audit (accept_empty); else stop."""
    hours = n_slices * SCAN / 3600.0
    if len(scores) == 0:
        if not accept_empty:
            raise SystemExit("arm D gave no score on the threshold noise: audit it before accepting -inf (card, Runners)")
        return -np.inf, hours
    return ST.operating_point(np.asarray(scores, float), np.full(len(scores), ST.FALSE), hours, BUDGET), hours
NWIN = 15000                                       # samples of a 150 s window


# ------------------------------------------------------------------ geometry and windows
def arrivals(e_xyz, sta_xyz, model):
    X = np.hypot(sta_xyz[:, 0] - e_xyz[0], sta_xyz[:, 1] - e_xyz[1])
    z = max(float(e_xyz[2]), 0.5)
    return first_arrival(model, z, X, "P")[0], first_arrival(model, z, X, "S")[0]


def windows(tp, ts):
    """per-station [P - PRE, S + POST] in s after origin."""
    return np.c_[tp - PRE, ts + POST]


def half(t0):
    return int(hashlib.sha256(f"{int(round(t0))}|limits-e1p-v1".encode()).hexdigest(), 16) % 2   # 0 thr, 1 inj


def filt(x):
    out = np.full(x.shape, np.nan)
    ok = np.isfinite(x).all(-1)
    out[ok] = RD.bandpass(x[ok], FS, BAND)
    return out


def wiener(t, n):
    """per-channel Wiener clean of the template window t (…, m) with noise n of the same length (card fix)."""
    Pt, Pn = np.abs(np.fft.rfft(t)) ** 2, np.abs(np.fft.rfft(n)) ** 2
    G = np.maximum(0.0, 1.0 - Pn / np.maximum(Pt, 1e-300))
    return np.fft.irfft(G * np.fft.rfft(t), n=t.shape[-1])


# ------------------------------------------------------------------ templates
def template_stage(out, rec=None, tune_times=None, log=print):
    """templates from the Hi-net tune record: catalogue events with SNR_med >= 20 on >= 5 stations, event-free 60 s
    before P (else the nearest event-free 60 s), labelled 'seen' when they are one of the tune EGF sources."""
    from ttmt.atlas.cells import network_snr
    from ttmt.synth import inject as INJ
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    if rec is None:
        rec = RD.load_record("hinet_2012")
    if tune_times is None:
        from ttmt.synth import sets
        rd = sets.SetReader("ss_hinet_2012_egf_v1", "tune", verify="fingerprint")
        ids = set(rd.man["source_meta"]["ids"])
        tune_times = [g.t for g in RD.egf_library(rec, **rd.man["source_meta"].get("egf_kwargs", {})) if g.id in ids]
    if list(rec.codes) != STATIONS:
        sys.exit(f"record station order {list(rec.codes)} differs from {STATIONS}: stop")
    model = RD.pred_model("hinet_2012")
    cat = sorted(rec.catalogue, key=lambda e: e["t"])
    tc = np.array([e["t"] for e in cat])
    rows = []
    for e in cat:
        exyz = (e["x"], e["y"], e["z"])
        tp, ts = arrivals(exyz, rec.xyz, model)
        if np.any((tc > e["t"] - 8.0) & (tc < e["t"] + ts.max() + POST + 5.0) & (tc != e["t"])):
            continue                                              # another event inside the template window
        try:
            seg = rec.cut(e["t"] - 60.0, e["t"] + 40.0)           # (7, 3, 10000) at 100 Hz, origin at 60 s
        except ValueError:
            continue
        snr = np.array([INJ.card_snr(seg[i][None], seg[i][None], FS, np.array([e["t"] + tp[i]]), e["t"] - 60.0)[0]
                        for i in range(len(STATIONS))])
        if np.sum(snr >= SNR_TEMPLATE) < MIN_STA or network_snr(snr[None])[0] < SNR_TEMPLATE:
            continue
        # event-free 60 s before P: [t + min(tp) - 61, t + min(tp) - 1]; else nearest event-free stretch
        a = e["t"] + tp.min() - 61.0
        moved = 0.0
        while np.any((tc > a - 5.0) & (tc < a + 61.0 + 30.0)):    # no origin in the stretch nor 30 s after it
            a -= 10.0; moved += 10.0
            if moved > 1800:
                break
        if moved > 1800:
            continue
        try:
            pre = rec.cut(a, a + 60.0)
        except ValueError:
            continue
        name = f"tpl_{int(round(e['t'] * 100))}"
        np.savez_compressed(out / f"{name}.npz", seg=seg, pre=pre)
        seen = bool(any(abs(e["t"] - s) < 0.5 for s in tune_times))
        rows.append(dict(name=name, t=float(e["t"]), xyz=[float(v) for v in exyz], M=float(e.get("M", np.nan)),
                         snr=snr.tolist(), pre_moved_s=moved, seen=seen))
    json.dump(dict(stations=STATIONS, band=list(BAND), rows=rows), open(out / "templates.json", "w"), indent=1)
    n_unseen = sum(not r["seen"] for r in rows)
    log(f"templates {len(rows)}: unseen {n_unseen}, seen by the operator {len(rows) - n_unseen}")
    if n_unseen < 5:
        log("fewer than 5 unseen templates: the primary set is the seen templates (card, amendment 2 fixes)")
    return rows


# ------------------------------------------------------------------ per-template quantities
class Tpl:
    def __init__(self, row, tdir, sta_xyz, model):
        z = np.load(Path(tdir) / f"{row['name']}.npz")
        self.row = row
        seg = filt(z["seg"])                                      # [t - 60, t + 40] s; padded to the 150 s windows
        self.seg = np.concatenate([seg, np.zeros(seg.shape[:-1] + (NWIN - seg.shape[-1],))], -1)
        self.pre = filt(z["pre"])
        tp, ts = arrivals(row["xyz"], sta_xyz, model)
        self.tp = tp
        self.win = windows(tp, ts)                                # s after origin
        self.span = float(self.win[:, 1].max() - self.win[:, 0].min())
        self.i = [(int(round((a + 60.0) * FS)), int(round((b + 60.0) * FS))) for a, b in self.win]
        self.keep = np.zeros((len(STATIONS), 3), bool)            # channels with SNR >= 5 in the window
        for s in range(len(STATIONS)):
            i0, i1 = self.i[s]
            for c in range(3):
                x, n = self.seg[s, c, i0:i1], self.pre[s, c, :i1 - i0]
                if np.isfinite(x).all() and np.isfinite(n).all() and np.std(n) > 0:
                    self.keep[s, c] = np.max(np.abs(x)) / np.std(n) >= SNR_CHANNEL
        self.clean = self.seg.copy()
        for s in range(len(STATIONS)):
            i0, i1 = self.i[s]
            for c in range(3):
                if self.keep[s, c]:
                    self.clean[s, c, i0:i1] = wiener(self.seg[s, c, i0:i1], self.pre[s, c, :i1 - i0])


def whiten_all(x, ar):
    """x (7, 3, n) -> whitened, same length (first p samples NaN); channels without a fit -> NaN."""
    out = np.full(x.shape, np.nan)
    for (s, c), (a, sd) in ar.items():
        if np.isfinite(x[s, c]).all():
            out[s, c, L.AR_ORDER:] = L.whiten(x[s, c], a, sd)
    return out


def energy_lam(tpl, ar, which="seg"):
    """corrected whitened energy of the template in its kept windows: ||W t||^2 - E||W n_t||^2."""
    t = whiten_all(getattr(tpl, which), ar)
    n = whiten_all(tpl.pre, ar)
    e = en = 0.0
    for s in range(len(STATIONS)):
        i0, i1 = tpl.i[s]
        for c in range(3):
            if tpl.keep[s, c] and (s, c) in ar:
                e += np.nansum(t[s, c, i0:i1] ** 2)
                m = i1 - i0
                en += 0.0 if which == "clean" else np.nansum(n[s, c, L.AR_ORDER:L.AR_ORDER + m] ** 2)
    return float(e - en)


def stats_at(x_w, t_w, tpl, off):
    """oracle (normalised matched filter) and energy statistics on whitened data x_w with the template's windows
    shifted by off samples (0 = the injection alignment)."""
    num = den = en = 0.0
    n = 0
    for s in range(len(STATIONS)):
        i0, i1 = tpl.i[s]
        for c in range(3):
            if not tpl.keep[s, c]:
                continue
            a, b = x_w[s, c, i0 + off:i1 + off], t_w[s, c, i0:i1]
            if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):
                continue
            num += float(a @ b); den += float(b @ b); en += float(a @ a); n += a.size
    return (num / np.sqrt(den) if den > 0 else np.nan), en, n


# ------------------------------------------------------------------ curves
def load_pool(W, ids):
    C = json.load(open(Path(W) / "isolated.json"))
    by = {e["id"]: e for e in C["isolated"]}
    miss = [i for i in ids if i not in by]
    if miss:
        sys.exit(f"{len(miss)} sample ids not in isolated.json, e.g. {miss[:3]}: stop")
    days = sorted({k for i in ids for k in C["noise_pool"] if int(k) <= by[i]["t"] < int(k) + 86400})
    pool = [q for d in days for q in C["noise_pool"][d]]
    return C, {0: [q for q in pool if half(q) == 0], 1: [q for q in pool if half(q) == 1]}


def noise(W, q):
    return filt(np.load(Path(W) / "win" / f"win_{int(round(q))}.npz")["data"])


def fit_ar_pool(W, qs):
    segs = [noise(W, q) for q in qs]
    ar = {}
    for s in range(len(STATIONS)):
        for c in range(3):
            ch = [g[s, c] for g in segs if np.isfinite(g[s, c]).all()]
            if len(ch) >= 2:
                ar[(s, c)] = L.fit_ar(ch)
    return ar, segs


class ArmDRunner:
    """arm D (P1's Hi-net cells) on one slice; picker 'phasenet' (seisbench, as P1) or 'synthetic' (fake only)."""

    def __init__(self, sta_xyz, operator, picker):
        from ttmt.p1.arm_d import ArmD, ArmDConfig
        self.arm = ArmD(sta_xyz, RD.pred_model("hinet_2012"), cfg=ArmDConfig(operator=operator), codes=STATIONS)
        self.picker, self.sta = picker, sta_xyz

    def probs(self, raw, tp_s, ts_s):
        if self.picker == "synthetic":
            dt = 0.01
            n = raw.shape[-1]
            t = np.arange(n) * dt
            prob = np.zeros((len(STATIONS), n, 2), np.float32)
            for i in range(len(STATIONS)):
                if tp_s is not None:
                    prob[i, :, 0] = np.exp(-0.5 * ((t - tp_s[i]) / 0.05) ** 2)
                    prob[i, :, 1] = np.exp(-0.5 * ((t - ts_s[i]) / 0.08) ** 2)
            return prob, dt, 0.0
        import obspy
        from ttmt.associate import pickers
        st = obspy.Stream()
        for i, code in enumerate(STATIONS):
            for c, comp in enumerate("ENZ"):
                st += obspy.Trace(np.nan_to_num(raw[i, c]).astype(np.float32),
                                  dict(network="N", station=code, channel=f"HH{comp}", sampling_rate=FS))
        return pickers.annotate_seisbench(st, STATIONS, t0=0.0)

    def run(self, raw_slice, tp_s=None, ts_s=None):
        prob, dt_p, t0_p = self.probs(raw_slice, tp_s, ts_s)
        return restrict_scan(self.arm.run(np.nan_to_num(raw_slice), 0.0, prob, dt_p, t0_p, t1=SCAN_HI))


def slice_of(x):
    i0 = int(round((-WIN0 - SL_PRE) * FS))
    return x[..., i0:i0 + int(round((SL_PRE + SL_POST) * FS))]


def curves_stage(a, tpls, W, pools, ar, thr_segs, sta_xyz, picker, log=print):
    rng = np.random.default_rng(SEED + a.stage)
    methods = a.methods.split(",")
    inj_q = pools[1]
    import time
    t_start = time.time()
    res = dict(stage=a.stage, methods=methods, templates=[t.row["name"] for t in tpls], rows=[], thresholds={})
    # thresholds per template: oracle (real and clean) and energy, empirical at alpha_1; oracle theoretical search
    TH = {}
    for k, t in enumerate(tpls):
        a1 = L.alpha_single(BUDGET, t.span)
        tw, tcw = whiten_all(t.seg, ar), whiten_all(t.clean, ar)
        o, oc, en = [], [], []
        for g in thr_segs:
            gw = whiten_all(g, ar)
            for off in range(-int(40 * FS), int(60 * FS), int(round(t.span * FS))):
                s1, e1, n1 = stats_at(gw, tw, t, off)
                s2, _, _ = stats_at(gw, tcw, t, off)
                if np.isfinite(s1) and np.isfinite(s2):
                    o.append(s1); oc.append(s2); en.append(e1)
        o, oc, en = map(np.asarray, (o, oc, en))
        thr = dict(alpha1=a1, n_noise=int(len(o)), oracle=L.empirical_threshold(o, a1),
                   oracle_clean=L.empirical_threshold(oc, a1), energy=L.empirical_threshold(en, a1))
        mu, sd = float(np.mean(o)), float(np.std(o))
        thr["oracle_search_gauss"] = mu + sd * norm.isf(ALPHA_SEARCH)
        u = np.quantile(o, 0.99)
        ex = o[o > u] - u
        if len(ex) >= 20:
            c_, _, sc = genpareto.fit(ex, floc=0.0)
            thr["oracle_search_gpd"] = float(u + genpareto.isf(ALPHA_SEARCH / 0.01, c_, 0.0, sc))
        TH[k] = thr
        res["thresholds"][t.row["name"]] = thr
    # arm D thresholds at 30/h on the same slices of the threshold-noise windows
    arms = {}
    for m, op in (("armd", "straight"), ("armd_ray", "ray")):
        if m in methods:
            R = ArmDRunner(sta_xyz, op, picker)
            sc = []
            for g in thr_segs:
                d = R.run(slice_of(g))
                sc += list(d.s)
            th, hours = noise_threshold(sc, len(thr_segs), accept_empty=getattr(a, "accept_empty_noise", False))
            arms[m] = (R, th)
            res["thresholds"][m] = dict(threshold=th, hours=hours, n_false_scores=len(sc))
    # injections
    centres = json.load(open(a.centres)) if a.stage == 2 else {}
    levels = STAGE1_DB if a.stage == 1 else STAGE2_DB
    nrep = 5 if a.smoke else NREP[a.stage]
    if a.smoke:
        levels = levels[:3]
    for m in (methods if a.stage == 2 else ["all"]):
        lv = levels + (centres.get(m, 0.0) if a.stage == 2 else 0.0)
        for db in lv:
            for r in range(nrep):
                k = (r + int(db * 7)) % len(tpls)
                t = tpls[k]
                q = inj_q[int(rng.integers(len(inj_q)))]
                g = noise(W, q)
                z2 = norm.isf(TH[k]["alpha1"]) ** 2
                lam = z2 * 10 ** (db / 10.0)
                lam_t = energy_lam(t, ar)
                if lam_t <= 0:
                    continue
                c = np.sqrt(lam / lam_t)
                x = g + c * np.nan_to_num(t.seg)                  # origin of the template at 60 s of the window
                xw, tw, tcw = whiten_all(x, ar), whiten_all(t.seg, ar), whiten_all(t.clean, ar)
                s1, e1, _ = stats_at(xw, tw, t, 0)
                s2, _, _ = stats_at(xw, tcw, t, 0)
                row = dict(template=t.row["name"], k=k, db=float(db), lam=float(lam), noise=float(q),
                           oracle=bool(s1 > TH[k]["oracle"]), oracle_clean=bool(s2 > TH[k]["oracle_clean"]),
                           oracle_search_gauss=bool(s1 > TH[k]["oracle_search_gauss"]),
                           energy=bool(e1 > TH[k]["energy"]))
                if "oracle_search_gpd" in TH[k]:
                    row["oracle_search_gpd"] = bool(s1 > TH[k]["oracle_search_gpd"])
                for m2, (R, th) in arms.items():
                    if a.stage == 2 and m2 != m:                  # stage 2: arm D runs only on its own grid
                        continue
                    d = R.run(slice_of(x), t.tp + SL_PRE, None if R.picker != "synthetic" else
                              arrivals(t.row["xyz"], sta_xyz, RD.pred_model("hinet_2012"))[1] + SL_PRE)
                    ok = (d.s >= th) & (np.abs(d.t - SL_PRE) <= ST.TOL_S) & \
                         (np.hypot(*(d.xyz[:, :2] - np.asarray(t.row["xyz"][:2])).T) <= ST.TOL_KM) if len(d.s) else []
                    row[m2] = bool(np.any(ok))
                res["rows"].append(row)
        if a.stage == 1:
            break
    res["wall_s"] = time.time() - t_start
    res["armd_runs"] = (len(thr_segs) + len(res["rows"])) * len(arms)
    log(f"stage {a.stage}: {len(res['rows'])} injections, methods {methods}, {res['wall_s']:.0f} s, "
        f"{res['armd_runs']} arm-D runs")
    return res


# ------------------------------------------------------------------ fit
def probit_mu(db, hit):
    """lambda_50 (dB) of a probit curve in dB by maximum likelihood; nan when the curve is not bracketed."""
    from scipy.optimize import minimize
    db, hit = np.asarray(db, float), np.asarray(hit, float)
    if hit.size == 0 or hit.min() == hit.max():
        return float("nan")

    def nll(p):
        pr = np.clip(norm.cdf(p[1] * (db - p[0])), 1e-9, 1 - 1e-9)
        return -np.sum(hit * np.log(pr) + (1 - hit) * np.log(1 - pr))
    best = min((minimize(nll, [m0, 0.5], method="Nelder-Mead") for m0 in np.quantile(db, [0.25, 0.5, 0.75])),
               key=lambda r: r.fun)
    return float(best.x[0]) if best.x[1] > 0 else float("nan")


def fit_stage(rows, methods, n_boot=1000, seed=SEED + 9):
    """lambda_50 per method (pooled and per template), gap and its split, bootstrap over templates (paired)."""
    rng = np.random.default_rng(seed)
    names = sorted({r["template"] for r in rows})

    def mu(sel, m):
        rr = [r for r in sel if m in r]
        return probit_mu([r["db"] for r in rr], [r[m] for r in rr])
    out = dict(pooled={m: mu(rows, m) for m in methods},
               per_template={n: {m: mu([r for r in rows if r["template"] == n], m) for m in methods} for n in names})
    pairs = [(m, "oracle") for m in methods if m not in ("oracle",)] + [("oracle_search_gauss", "oracle")]
    boots = {p: [] for p in pairs}
    for _ in range(n_boot):
        pick = rng.choice(names, len(names))
        sel = [r for n in pick for r in rows if r["template"] == n]
        for p in pairs:
            boots[p].append(mu(sel, p[0]) - mu(sel, p[1]))
    out["gaps_db"] = {f"{p[0]}-{p[1]}": dict(point=out["pooled"].get(p[0], np.nan) - out["pooled"]["oracle"],
                                            ci=[float(np.nanquantile(boots[p], 0.025)),
                                                float(np.nanquantile(boots[p], 0.975))],
                                            n_templates=len(names)) for p in pairs}
    return out


# ------------------------------------------------------------------ fake end-to-end check (cloud)
class FakeRec:
    def __init__(self, rng):
        self.codes = list(STATIONS)
        ang = np.linspace(0, 2 * np.pi, 8)[:7]
        self.xyz = np.c_[15 * np.cos(ang), 15 * np.sin(ang), np.zeros(7)]
        self.dataset = "hinet_2012"
        self.catalogue = [dict(t=300.0 + 400.0 * k, x=2.0 * k, y=-1.0 * k, z=8.0, M=2.0) for k in range(3)]
        self.n = int(2000 * FS)
        self.data = 1e3 * _ar(rng, (7, 3, self.n))
        model = RD.pred_model("hinet_2012")
        for e in self.catalogue:
            tp, ts = arrivals((e["x"], e["y"], e["z"]), self.xyz, model)
            for i in range(7):
                for ph, amp in ((tp[i], 2e5), (ts[i], 4e5)):
                    j = int(round((e["t"] + ph) * FS))
                    w = amp * np.sin(2 * np.pi * 5 * np.arange(150) / FS) * np.hanning(150)
                    self.data[i, :, j:j + 150] += w * rng.uniform(0.5, 1.0, (3, 1))

    def cut(self, a, b):
        i0, i1 = int(round(a * FS)), int(round(b * FS))
        if i0 < 0 or i1 > self.n:
            raise ValueError
        return self.data[..., i0:i1].copy()


def _ar(rng, shape):
    e = rng.standard_normal(shape)
    x = np.zeros(shape)
    for t in range(2, shape[-1]):
        x[..., t] = 1.2 * x[..., t - 1] - 0.5 * x[..., t - 2] + e[..., t]
    return x


def fake(Wd):
    Wd = Path(Wd)
    if Wd.exists() and any(Wd.iterdir()):
        sys.exit("fake mode needs an empty folder")
    rng = np.random.default_rng(11)
    rec = FakeRec(rng)
    tdir = Wd / "templates"
    rows = template_stage(tdir, rec=rec, tune_times=[rec.catalogue[0]["t"]])
    W = Wd / "hinet"; (W / "win").mkdir(parents=True)
    d0 = 1346598000
    pool = [d0 + 600 + 200 * k for k in range(16)]
    for q in pool:
        np.savez_compressed(W / "win" / f"win_{q}.npz", data=1e3 * _ar(rng, (7, 3, 15000)), t0=q)
    iso = [dict(id="fake:0", t=float(d0 + 30000))]
    sta = {s: [0, 0, 0] for s in STATIONS}
    json.dump(dict(noise_pool={str(d0): pool}, isolated=iso, stations=sta), open(W / "isolated.json", "w"))
    C, pools = load_pool(W, ["fake:0"])
    model = RD.pred_model("hinet_2012")
    tpls = [Tpl(r, tdir, rec.xyz, model) for r in rows]
    ar, thr_segs = fit_ar_pool(W, pools[0])
    a = argparse.Namespace(stage=1, methods="oracle,energy,armd", smoke=True, centres=None,
                           accept_empty_noise=True)   # synthetic picker: no picks on noise (plumbing only)
    res = curves_stage(a, tpls, W, pools, ar, thr_segs, rec.xyz, "synthetic")
    # controls of the fake: templates found (3, one seen), oracle hits rise with lambda, arm D threshold finite
    by, byd = {}, {}
    for r in res["rows"]:
        by.setdefault(r["db"], []).append(r["oracle"])
        byd.setdefault(r["db"], []).append(r["armd"])
    rates = {k: float(np.mean(v)) for k, v in sorted(by.items())}
    rates_d = {k: float(np.mean(v)) for k, v in sorted(byd.items())}
    lam_ok = all(abs(energy_lam(t, ar, "clean") - energy_lam(t, ar)) / energy_lam(t, ar) < 0.2 for t in tpls)
    print(json.dumps(dict(templates=len(rows), seen=sum(r["seen"] for r in rows), oracle_rate_by_db=rates, armd_rate_by_db=rates_d,
                          wall_s=res["wall_s"], armd_runs=res["armd_runs"],
                          armd_threshold=res["thresholds"]["armd"], clean_vs_corrected_lambda_within_20pc=lam_ok),
                     default=float))
    ok = len(rows) == 3 and sum(r["seen"] for r in rows) == 1 and rates[max(rates)] >= rates[min(rates)] and lam_ok
    print("FAKE END-TO-END", "OK" if ok else "FAILS")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage_name", choices=["templates", "curves", "fit", "fake"])
    ap.add_argument("--out"); ap.add_argument("--templates"); ap.add_argument("--work"); ap.add_argument("--sample")
    ap.add_argument("--stage", type=int, default=1); ap.add_argument("--centres"); ap.add_argument("--smoke",
                                                                                                  action="store_true")
    ap.add_argument("--methods", default="oracle,energy,armd,armd_ray")
    ap.add_argument("--accept-empty-noise", action="store_true",
                    help="only after auditing why arm D gave no score on the threshold noise")
    ap.add_argument("--picker", default="phasenet", choices=["phasenet"])
    ap.add_argument("--curves", nargs="+")
    a = ap.parse_args()
    if a.stage_name == "fake":
        sys.exit(0 if fake(a.work) else 1)
    if a.stage_name == "templates":
        template_stage(a.out)
        return
    if a.stage_name == "curves":
        ids = [ln.strip() for ln in open(a.sample) if ln.strip()]
        if len(ids) != 80:
            sys.exit(f"the sample has {len(ids)} ids, the card says 80: stop")
        TJ = json.load(open(Path(a.templates) / "templates.json"))
        rows = [r for r in TJ["rows"] if not r["seen"]]
        if len(rows) < 5:
            rows = TJ["rows"]
        rec_xyz = RD.load_record("hinet_2012").xyz
        model = RD.pred_model("hinet_2012")
        tpls = [Tpl(r, a.templates, rec_xyz, model) for r in rows]
        C, pools = load_pool(a.work, ids)
        ar, thr_segs = fit_ar_pool(a.work, pools[0])
        res = curves_stage(a, tpls, a.work, pools, ar, thr_segs, rec_xyz, a.picker)
        json.dump(res, open(a.out, "w"), default=float)
        return
    rows = [r for f in a.curves for r in json.load(open(f))["rows"]]
    methods = sorted({k for r in rows for k in r} & {"oracle", "oracle_clean", "oracle_search_gauss",
                                                     "oracle_search_gpd", "energy", "armd", "armd_ray"})
    json.dump(fit_stage(rows, methods), open(a.out, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
