"""GCAL (card.md): calibrated radiation operators on the 1-D ray with free surface, against the straight and 1-D rays.

Stages
- `controls` (cloud, no data): known-truth checks of the calibration code in the real geometry and model of each set.
- `count` (laptop): how many new (confirmation) events each record holds; no operator is evaluated.
- `select` (laptop, tune partition only): leave-one-source-out margin m of every candidate on the tune targets; picks
  the single candidate of the confirmation by the rule of the card.
- `confirm` (laptop): the chosen candidate, calibrated on all tune sources, against the 1-D ray on new catalogued
  events of the development records (never read blocks, never reserved windows), with known-truth controls.

The margin is RAY1D's: m = S_mt of the event at its origin / quantile 0.999 of S_mt over the masked tune noise, same G,
CAP6, weighted Q (ADR-0012). Nothing here is used by the model unless an ADR adopts it.
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
import ttmt.gcal as GC                                                                     # noqa: E402
from ttmt.radiation import basis                                                           # noqa: E402

SETS = ["ss_hinet_2012_egf_v1", "ss_ridgecrest_2019_egf_v1"]
SEED_CTRL_CLOUD = 20261226
SEED_CTRL = 20261227
SEED_BOOT, B = 20261228, 10000
SNR_MIN, QNOISE = 5.0, 0.999
RIDGE = 0.1
CANDS = ("C1", "C2", "C3", "C4")                     # card order = order of increasing number of parameters
PARAMS = {"C1": 0, "C3": 4, "C2": "2 ns", "C4": "4 + 2 ns"}
TIE = 0.02
GAIN_PASS = 0.20
N_MIN = 15
ISO = (4.0, 15.0, 1.0)                                # no catalogued event with M >= M - 1 in [t - 4 s, t + 15 s]
WIN = (30.0, 60.0)                                    # s read before and after the origin of a new event
_mods = {}


def _load(name, rel):
    if name not in _mods:
        spec = importlib.util.spec_from_file_location(name, ROOT / rel)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _mods[name] = mod
    return _mods[name]


def n1():
    return _load("n1", "experiments/exploratory/N1-STACK/run.py")


def ray1d():
    return _load("ray1d", "experiments/exploratory/RAY1D/run.py")


def _tt(model, x, STA):
    from ttmt.synth.realdata import first_arrival
    X = np.hypot(STA[:, 0] - x[0], STA[:, 1] - x[1]); z = max(float(x[2]), 0.5)
    return np.stack([first_arrival(model, z, X, "P")[0], first_arrival(model, z, X, "S")[0]], 0)


# ============================================================================================ calibration
class Cal:
    """calibration events: weighted read vectors v (6 ns,), locations x, with a source id each."""

    def __init__(self, STA, model, w):
        self.STA, self.model, self.w, self.ns = STA, model, w, len(STA)
        self.rows = []                                      # (source, x, v)
        self.delays = []                                    # (source, (ns, 2) observed - predicted arrival, s)
        self._G = {}

    def add(self, source, x, v, delay=None):
        n = float(np.linalg.norm(v))
        if n > 0 and np.isfinite(n):
            self.rows.append((source, np.asarray(x, float), v / n))
            if delay is not None:
                self.delays.append((source, np.asarray(delay, float)))

    def terms(self, exclude=None):
        """(ns, 2) per-station P and S delays: median over the calibration rows whose source is not `exclude` of the
        observed minus predicted arrival; 0 where no row has the arrival (section 13, variant C4t)."""
        d = [x for s, x in self.delays if s != exclude]
        if not d:
            return np.zeros((self.ns, 2))
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                t = np.nanmedian(np.stack(d), axis=0)
        return np.nan_to_num(t)

    def G(self, kind, x):
        key = (kind,) + tuple(np.round(x, 6))
        if key not in self._G:
            self._G[key] = self.w[:, None] * GC.base(kind, x, self.STA, self.model)
        return self._G[key]

    def fit(self, exclude=None, grid=GC.ATT_GRID):
        """the calibrated parameters of C2, C3 and C4 from every row whose source is not `exclude`."""
        r = [x for x in self.rows if x[0] != exclude]
        Gs = [self.G("ray_fs", x) for _s, x, _v in r]
        vs = [v for _s, _x, v in r]
        D = [np.linalg.norm(self.STA - x, axis=1) for _s, x, _v in r]
        T = [_tt(self.model, x, self.STA) for _s, x, _v in r]
        c2 = GC.fit_gains(Gs, vs, self.ns, ridge=RIDGE)
        p3 = GC.fit_attenuation(Gs, vs, D, T, grid)
        A = [GC.attenuation_rows(d, t, p3)[:, None] * G for G, d, t in zip(Gs, D, T)]
        c4 = GC.fit_gains(A, vs, self.ns, ridge=RIDGE)
        return {"c2": c2, "p3": p3, "c4": c4, "n_rows": len(r), "n_sources": len({s for s, _x, _v in r})}

    def ops(self, x, fit):
        """weighted operators of the baselines and candidates at x."""
        Gf = self.G("ray_fs", x)
        a = GC.attenuation_rows(np.linalg.norm(self.STA - x, axis=1), _tt(self.model, x, self.STA), fit["p3"])
        return {"straight": self.G("straight", x), "ray": self.G("ray", x), "C1": Gf,
                "C2": fit["c2"][:, None] * Gf, "C3": a[:, None] * Gf, "C4": (fit["c4"] * a)[:, None] * Gf}


def _noise_ref(rd, STA, model):
    """RAY1D measure_stage front end on the first tune noise block: sd, masked noise matched output, its peak vectors."""
    N = n1()
    tr0 = rd.truth(rd.labels[0])
    _s, noise = rd.arrays(rd.labels[0])
    mfn = N.matched(N.pre16(noise))
    sd = N.station_sd(mfn)
    keep = (~N.catalogue_mask(tr0.t0, mfn.shape[-1], tr0, STA, model))[:, None, :].astype(float)
    Vn = N.peak_vectors(mfn * keep / sd[:, None, None])
    return noise, mfn, keep, sd, Vn


def _tune_cal(rd, STA, model, sd, w):
    """calibration rows from the tune sets: every single (unpaired) target, read noise-free at its arrivals."""
    N = n1()
    cal = Cal(STA, model, w)
    for lab in rd.labels:
        sig, _n = rd.arrays(lab)
        truth = rd.truth(lab)
        R = N.matched(N.pre16(sig)) / sd[:, None, None]
        for e in range(len(truth.t)):
            if not truth.target[e] or truth.pair[e] >= 0:
                continue
            v = N.read_at_best(R, truth.arr_t_obs[e], truth.t0).reshape(-1)
            d = np.asarray(truth.arr_t_obs[e], float) - (truth.t[e] + _tt(model, truth.xyz[e], STA).T)
            cal.add(truth.meta["targets"][e]["source"], truth.xyz[e], v, d)
    return cal


def _egf_cal(rd, STA, model, sd, w):
    """section 13, variant C4e: calibration rows from the recorded EGF sources themselves (realdata.egf_library with
    the set's egf_kwargs, the same call that built the set), one row per source, read at its own picks with in-situ
    noise; every source of the set gives a row, including those injected only in pairs."""
    from ttmt.synth import realdata as RD
    N = n1()
    rec = RD.load_record(rd.man["dataset"])
    if list(rec.codes) != list(rd.man["stations"]):
        sys.exit("station order of the record differs from the manifest: stop")
    ids = set(rd.man["source_meta"]["ids"])
    cal = Cal(STA, model, w)
    for g in RD.egf_library(rec, **rd.man["source_meta"].get("egf_kwargs", {})):
        if g.id not in ids:
            continue
        R = N.matched(N.pre16(g.wave)) / sd[:, None, None]
        v = N.read_at_best(R, g.arr, g.t_cut).reshape(-1)
        cal.add(g.id, g.xyz, v, np.asarray(g.arr, float) - (g.t + _tt(model, g.xyz, STA).T))
    found = {s for s, _x, _v in cal.rows}
    if found != ids:
        sys.exit(f"{rd.man['dataset']}: EGF library gives {len(found)} of {len(ids)} sources (missing "
                 f"{sorted(ids - found)}): stop")
    return cal


def _margins(ops, Vs, o_t, tt, Vn, o_n):
    R1 = ray1d()
    out = {}
    for k, Gw in ops.items():
        Q = basis(Gw)
        sn = max(float(np.quantile(R1._smt(Vn, o_n, tt, Q, True), QNOISE)), 1e-300)
        out[k] = float(R1._smt(Vs, o_t, tt, Q, True)[0]) / sn
    return out


def _boot(rows, keys, unit, seed, base=None):
    """ratio of medians key / base[key] - 1 (base 'ray' unless given per key) with a bootstrap over `unit`."""
    base = base or {}
    rng = np.random.default_rng(seed)
    units = sorted({r[unit] for r in rows})
    by = {u: [r for r in rows if r[unit] == u] for u in units}
    out = {}
    bk = {k: base.get(k, "ray") for k in keys}             # a key, or a tuple of keys: the largest median of them

    def den(rr, b):
        b = (b,) if isinstance(b, str) else b
        return max(np.median([r[x] for r in rr]) for x in b)

    pts = {k: float(np.median([r[k] for r in rows]) / den(rows, bk[k]) - 1) for k in keys}
    bs = {k: [] for k in keys}
    for _ in range(B):
        uu = rng.choice(units, len(units))
        rr = [r for u in uu for r in by[u]]
        for k in keys:
            bs[k].append(np.median([r[k] for r in rr]) / den(rr, bk[k]) - 1)
    for k in keys:
        b = (bk[k],) if isinstance(bk[k], str) else bk[k]
        bb = max(b, key=lambda x: np.median([r[x] for r in rows]))
        out[k] = {"base": list(b), "gain": pts[k], "ci95": np.quantile(bs[k], [0.025, 0.975]).tolist(),
                  "median": float(np.median([r[k] for r in rows])),
                  "share_improved": float(np.mean([r[k] > r[bb] for r in rows]))}
    return out


# ============================================================================================ cloud controls
def controls_stage(a):
    """known truth, real geometry and 1-D model of each set, no data. 12 calibration events and 1 held-out event at
    random locations inside 8 km of the catalogue centroid, depths 2-12 km, random tensors, fake per-station sd.
    + (three truths, one per calibrated candidate): events made with known gains (C2), a known attenuation law from
      the grid (C3), or both (C4): that candidate, fitted without the held-out event, must put it in its subspace
      (median f over trials >= 0.99); for the gains truth the fitted gains must correlate >= 0.95 (log) with the truth;
    - : events made with plain ray_fs: fitted gains within 0.05 of 1 (median) and every candidate f >= 0.99 (median)."""
    from ttmt.synth import realdata as RD
    rng = np.random.default_rng(SEED_CTRL_CLOUD)
    ok_all, report = True, {}
    for sid in SETS:
        man = json.loads((ROOT / "data/manifests/synth" / f"{sid}.json").read_text())
        STA = np.asarray(man["xyz"], float); ns = len(STA)
        model = RD.pred_model(man["dataset"])
        cen = np.r_[np.asarray(man["catalogue_centroid"], float)[:2], 0.0]
        w = np.tile(np.repeat(1.0 / np.geomspace(1, 4, ns)[rng.permutation(ns)], 3), 2)
        rep = {}
        for truth, cand in (("gains", "C2"), ("law", "C3"), ("gains+law", "C4"), ("none", None)):
            fs_, corr, dev = {k: [] for k in CANDS}, [], []
            for trial in range(5):
                cstar = np.repeat(np.exp(rng.normal(0, 0.5, 2 * ns)), 3)
                pstar = GC.ATT_GRID[int(rng.integers(len(GC.ATT_GRID)))]
                cal = Cal(STA, model, w)
                for i in range(13):
                    x = cen + np.r_[rng.uniform(-8, 8, 2), rng.uniform(2, 12)]
                    fac = np.ones(6 * ns)
                    if "gains" in truth:
                        fac = fac * cstar
                    if "law" in truth:
                        fac = fac * GC.attenuation_rows(np.linalg.norm(STA - x, axis=1), _tt(model, x, STA), pstar)
                    cal.add(f"s{i}", x, w * (fac * (GC.base("ray_fs", x, STA, model) @ rng.normal(size=6))))
                test = cal.rows[-1]
                fit = cal.fit(exclude=test[0])
                if truth == "gains":
                    corr.append(float(np.corrcoef(np.log(np.abs(fit["c2"][::3])), np.log(cstar[::3]))[0, 1]))
                if truth == "none":
                    dev.append(float(np.max(np.abs(fit["c2"] - 1))))
                ops = cal.ops(test[1], fit)
                for k in CANDS:
                    fs_[k].append(GC.frac(basis(ops[k]), test[2]))
            med = {k: float(np.median(v)) for k, v in fs_.items()}
            if cand:
                ok = med[cand] >= 0.99 and (truth != "gains" or np.median(corr) >= 0.95)
                rep[f"+ {truth}"] = {"checked": cand, "f_median": med, "passes": bool(ok)}
                if corr:
                    rep[f"+ {truth}"]["gain_corr_median"] = float(np.median(corr))
            else:
                ok = min(med.values()) >= 0.99 and np.median(dev) <= 0.05
                rep["- none"] = {"f_median": med, "gain_dev_median": float(np.median(dev)), "passes": bool(ok)}
            ok_all &= ok
        report[sid] = rep
        for k, v in rep.items():
            print(sid, k, {kk: (round(vv, 4) if isinstance(vv, float) else
                               ({a: round(b, 4) for a, b in vv.items()} if isinstance(vv, dict) else vv)) for kk, vv in v.items()})
    print("cloud controls " + ("PASS" if ok_all else "FAIL: nothing runs on the laptop"))
    json.dump({"report": report, "passes": bool(ok_all)}, open(a.out, "w"), indent=1)


# ============================================================================================ laptop stages
def _setup(sid):
    from ttmt.synth import realdata as RD
    from ttmt.synth import sets
    rd = sets.SetReader(sid, "tune", verify="fingerprint")
    STA = np.asarray(rd.man["xyz"], float)
    model = RD.pred_model(rd.man["dataset"])
    noise, mfn, keep, sd, Vn = _noise_ref(rd, STA, model)
    w = ray1d()._weights(sd)
    return rd, STA, model, noise, mfn, keep, sd, Vn, w


def select_stage(a):
    N = n1()
    rows = []
    for sid in a.sets:
        rd, STA, model, _noise, mfn, keep, sd, Vn, w = _setup(sid)
        o_n = np.arange(Vn.shape[1], dtype=float)
        cal = _tune_cal(rd, STA, model, sd, w)
        fits = {}
        for lab in rd.labels:
            sig, _n = rd.arrays(lab)
            truth = rd.truth(lab)
            N.check_station_order(rd, truth)
            snr_med = np.nanmedian(truth.snr, axis=1)
            R = (N.matched(N.pre16(sig)) + mfn * keep) / sd[:, None, None]
            Vs = N.peak_vectors(R)
            for e in range(len(truth.t)):
                if not (truth.target[e] and np.isfinite(snr_med[e]) and snr_med[e] >= SNR_MIN):
                    continue
                src = truth.meta["targets"][e]["source"]
                if src not in fits:
                    fits[src] = cal.fit(exclude=src)              # leave the target's source out
                x = truth.xyz[e]
                tt = _tt(model, x, STA)
                ops = cal.ops(x, fits[src])
                r = {"set_id": sid, "label": lab, "event": int(e), "source": src, "pair": int(truth.pair[e])}
                r.update(_margins(ops, Vs, np.array([(truth.t[e] - truth.t0) * 16.0]), tt, Vn, o_n))
                r.update({f"share|{k}": GC.top_station_share(basis(G), len(STA)) for k, G in ops.items()})
                rows.append(r)
        print(f"{sid}: {sum(r['set_id'] == sid for r in rows)} tune targets from {len(fits)} sources; calibration "
              f"{len(cal.rows)} rows from {len({x[0] for x in cal.rows})} sources (sources injected only in pairs "
              f"give no calibration row)")
    summ = {}
    for sid in a.sets:
        r = [x for x in rows if x["set_id"] == sid]
        summ[sid] = _boot(r, ("straight",) + CANDS, "label", SEED_BOOT)
        for k, q in summ[sid].items():
            print(f"  {sid} {k:8s} m median {q['median']:.3f}; vs ray {q['gain']:+.1%} "
                  f"[95 % {q['ci95'][0]:+.1%}, {q['ci95'][1]:+.1%}]; improved in {q['share_improved']:.0%}")
    score = {k: min(summ[s][k]["gain"] for s in a.sets) for k in CANDS}
    if sorted(a.sets) != sorted(SETS):
        print("partial run (not both sets): no candidate is chosen; code check only")
        json.dump({"rows": rows, "summary": summ, "score": score, "chosen": None, "sets": a.sets}, open(a.out, "w"),
                  indent=1)
        return
    best = max(score.values())
    chosen = next(k for k in CANDS if score[k] >= best - TIE)     # ties within 0.02 -> fewer parameters
    print("selection score (smaller of the two sets' gains vs ray):", {k: round(v, 4) for k, v in score.items()})
    print(f"chosen for confirmation: {chosen}" + ("" if best > 0 else "  (no candidate beats the ray on tune: the "
                                                     "confirmation still runs, as declared, and is read as such)"))
    json.dump({"rows": rows, "summary": summ, "score": score, "chosen": chosen}, open(a.out, "w"), indent=1)


def source_key(dataset, t):
    """identifier of a catalogued event, the same as realdata.egf_library ids (the sets' source_meta ids)."""
    return f"{dataset}:{t:.2f}"


def split_sources(dataset, catalogue, sources):
    """(kept catalogue events, excluded source ids). Stops when any injected source is not found in the catalogue:
    a format or rounding mismatch would otherwise let a source enter the confirmation as a new event (review B)."""
    sources = set(sources)
    kept, excluded = [], set()
    for e in catalogue:
        k = source_key(dataset, e["t"])
        if k in sources:
            excluded.add(k)
        else:
            kept.append(e)
    if excluded != sources:
        raise SystemExit(f"{dataset}: {len(excluded)} of {len(sources)} sources found and excluded in the catalogue "
                         f"(missing {sorted(sources - excluded)}): stop")
    return kept, excluded


VARIANTS = ("C4", "C4g", "C4e", "C4t", "C5")         # section 13: C4 as chosen; wider grid; EGF-library rows;
                                                     # station delays in the read; all three together


def select2_stage(a):
    """section 13 (declared before running): improvements of C4 measured on tune only, leaving the target's source
    out, against the same plain 1-D ray (no delays) as section 5; one variant is frozen for the next confirmation."""
    N = n1()
    rows = []
    for sid in a.sets:
        rd, STA, model, _noise, mfn, keep, sd, Vn, w = _setup(sid)
        o_n = np.arange(Vn.shape[1], dtype=float)
        cal_t = _tune_cal(rd, STA, model, sd, w)
        cal_e = cal_t if a.no_egf else _egf_cal(rd, STA, model, sd, w)       # --no-egf: cloud code check only
        fits = {}
        for lab in rd.labels:
            sig, _n = rd.arrays(lab)
            truth = rd.truth(lab)
            N.check_station_order(rd, truth)
            snr_med = np.nanmedian(truth.snr, axis=1)
            R = (N.matched(N.pre16(sig)) + mfn * keep) / sd[:, None, None]
            Vs = N.peak_vectors(R)
            for e in range(len(truth.t)):
                if not (truth.target[e] and np.isfinite(snr_med[e]) and snr_med[e] >= SNR_MIN):
                    continue
                src = truth.meta["targets"][e]["source"]
                if src not in fits:
                    fits[src] = {"t": cal_t.fit(exclude=src), "tg": cal_t.fit(exclude=src, grid=GC.ATT_GRID_WIDE),
                                 "e": cal_e.fit(exclude=src), "eg": cal_e.fit(exclude=src, grid=GC.ATT_GRID_WIDE),
                                 "terms_t": cal_t.terms(exclude=src), "terms_e": cal_e.terms(exclude=src)}
                F = fits[src]
                x = truth.xyz[e]
                tt = _tt(model, x, STA)
                o_t = np.array([(truth.t[e] - truth.t0) * 16.0])
                r = {"set_id": sid, "label": lab, "event": int(e), "source": src}
                base_ops = cal_t.ops(x, F["t"])
                r.update(_margins({"ray": base_ops["ray"], "C4": base_ops["C4"]}, Vs, o_t, tt, Vn, o_n))
                r["C4g"] = _margins({"k": cal_t.ops(x, F["tg"])["C4"]}, Vs, o_t, tt, Vn, o_n)["k"]
                r["C4e"] = _margins({"k": cal_e.ops(x, F["e"])["C4"]}, Vs, o_t, tt, Vn, o_n)["k"]
                ttd = tt + F["terms_t"].T
                m_t = _margins({"ray": base_ops["ray"], "C4": base_ops["C4"]}, Vs, o_t, ttd, Vn, o_n)
                r["C4t"], r["ray_t"] = m_t["C4"], m_t["ray"]
                ttd = tt + F["terms_e"].T
                m_e = _margins({"ray": base_ops["ray"], "k": cal_e.ops(x, F["eg"])["C4"]}, Vs, o_t, ttd, Vn, o_n)
                r["C5"], r["ray_te"] = m_e["k"], m_e["ray"]
                r["share|C5"] = GC.top_station_share(basis(cal_e.ops(x, F["eg"])["C4"]), len(STA))
                rows.append(r)
        print(f"{sid}: {sum(x['set_id'] == sid for x in rows)} tune targets; tune calibration {len(cal_t.rows)} rows, "
              f"EGF-library calibration {len(cal_e.rows)} rows; delays (all rows, EGF) P "
              f"{np.round(cal_e.terms()[:, 0], 2).tolist()} S {np.round(cal_e.terms()[:, 1], 2).tolist()}")
    summ = {}
    for sid in a.sets:
        r = [x for x in rows if x["set_id"] == sid]
        # declared change after the review of 84efcb2 (rules 14, 26): the deciding comparison is with the BEST of the
        # two 1-D ray readings (larger median of the plain ray and the ray read with the variant's delays); the
        # comparison with the ray read the same way is descriptive (what the operator alone adds)
        best = _boot(r, VARIANTS, "label", SEED_BOOT, base={"C4t": ("ray", "ray_t"), "C5": ("ray", "ray_te")})
        same = _boot(r, VARIANTS, "label", SEED_BOOT, base={"C4t": "ray_t", "C5": "ray_te"})
        plain = _boot(r, ("ray_t", "ray_te"), "label", SEED_BOOT)
        summ[sid] = {"vs_best_ray": best, "same_read": same, "rays": plain}
        for k in VARIANTS:
            q, p_ = best[k], same[k]
            print(f"  {sid} {k:6s} m median {q['median']:.3f}; vs best 1-D ray reading {q['base']} "
                  f"{q['gain']:+.1%} [95 % {q['ci95'][0]:+.1%}, {q['ci95'][1]:+.1%}], improved in "
                  f"{q['share_improved']:.0%}; vs ray read the same way {p_['gain']:+.1%} (descriptive)")
        for k in ("ray_t", "ray_te"):
            q = plain[k]
            print(f"  {sid} {k:6s} m median {q['median']:.3f}; vs plain ray {q['gain']:+.1%} "
                  f"[95 % {q['ci95'][0]:+.1%}, {q['ci95'][1]:+.1%}] (descriptive)")
    score = {k: min(summ[s]["vs_best_ray"][k]["gain"] for s in a.sets) for k in VARIANTS}
    best = max(score.values())
    order = ("C4", "C4g", "C4t", "C4e", "C5")        # ties within 0.02 -> the simplest change from C4
    frozen = next(k for k in order if score[k] >= best - TIE)
    print("section 13 score (smaller of the two sets' gains vs the best 1-D ray reading):",
          {k: round(v, 4) for k, v in score.items()})
    if sorted(a.sets) != sorted(SETS) or a.no_egf:
        print("partial run or code check without the EGF library: nothing frozen")
        frozen = None
    else:
        print(f"frozen for the next confirmation: {frozen}")
    json.dump({"rows": rows, "summary": summ, "score": score, "frozen": frozen}, open(a.out, "w"), indent=1)


def _new_events(rec, sources):
    """catalogued events usable for confirmation (card): inside EGF-role or tune noise blocks with the whole read
    window, not an injected source, isolated by ISO."""
    from ttmt.synth import realdata as RD
    split = RD.tune_read_split(rec)
    ok_blocks = [bl for bl, role in split if role in ("egf", "tune")]
    read_blocks = [bl for bl, role in split if role == "read"]
    kept, excluded = split_sources(rec.dataset, rec.catalogue, sources)
    print(f"  {rec.dataset}: {len(excluded)} of {len(set(sources))} injected sources excluded from the new events")
    out = []
    for e in kept:
        t = e["t"]
        a, b = t - WIN[0], t + WIN[1]
        if not any(x <= a and b <= y for x, y in ok_blocks):
            continue
        if any(not (b <= x or y <= a) for x, y in read_blocks):
            continue
        if any(o is not e and -ISO[0] <= o["t"] - t <= ISO[1] and o["M"] >= e["M"] - ISO[2] for o in rec.catalogue):
            continue
        out.append(e)
    return out


def _pick(rec, e, model):
    from ttmt.synth import realdata as RD
    from ttmt.synth import inject as INJ
    x = np.array([e["x"], e["y"], e["z"]], float)
    a = e["t"] - WIN[0]
    seg = rec.cut(a, e["t"] + WIN[1])
    tt = _tt(model, x, rec.xyz)
    arr = np.full((len(rec.xyz), 2), np.nan)
    for i in range(len(rec.xyz)):
        arr[i] = RD.pick_event(seg[i], rec.fs, a, e["t"] + tt[:, i])[0]
    snr = INJ.card_snr(seg, seg, rec.fs, np.where(np.isfinite(arr[:, 0]), arr[:, 0], e["t"] + tt[0]), a)
    return x, a, seg, tt, arr, snr


def count_stage(a):
    from ttmt.synth import realdata as RD
    out = {}
    for sid in SETS:
        man = json.loads((ROOT / "data/manifests/synth" / f"{sid}.json").read_text())
        rec = RD.load_record(man["dataset"])
        model = RD.pred_model(man["dataset"])
        ev = _new_events(rec, set(man["source_meta"]["ids"]))
        n_ok = 0
        for e in ev:
            _x, _a, _s, _t, arr, snr = _pick(rec, e, model)
            n_ok += int(np.isfinite(arr).sum() >= 6 and np.nanmedian(snr) >= SNR_MIN)
        out[sid] = {"candidates": len(ev), "usable": n_ok}
        print(f"{sid}: {len(ev)} isolated catalogued events in allowed blocks, {n_ok} with >= 6 picks and snr_med >= 5")
    json.dump(out, open(a.out, "w"), indent=1)


def confirm_stage(a):
    from ttmt.synth import realdata as RD
    N = n1()
    sel = json.load(open(a.select))
    chosen = sel["chosen"]
    crng = np.random.default_rng(SEED_CTRL)
    rows, ctrl, summ = [], [], {}
    for sid in SETS:
        rd, STA, model, noise, mfn, keep, sd, Vn, w = _setup(sid)
        o_n = np.arange(Vn.shape[1], dtype=float)
        cal = _tune_cal(rd, STA, model, sd, w)
        fit = cal.fit()
        rec = RD.load_record(rd.man["dataset"])
        if list(rec.codes) != list(rd.man["stations"]):
            sys.exit(f"{sid}: station order of the record differs from the manifest: stop")
        for e in _new_events(rec, set(rd.man["source_meta"]["ids"])):
            x, a0, seg, tt, arr, snr = _pick(rec, e, model)
            if not (np.isfinite(arr).sum() >= 6 and np.nanmedian(snr) >= SNR_MIN):
                continue
            R = N.matched(N.pre16(seg)) / sd[:, None, None]
            Vs = N.peak_vectors(R)
            o_t = np.array([(e["t"] - a0) * 16.0])
            ops = cal.ops(x, fit)
            r = {"set_id": sid, "t": float(e["t"]), "M": float(e["M"]), "snr_med": float(np.nanmedian(snr))}
            r.update(_margins(ops, Vs, o_t, tt, Vn, o_n))
            r.update({f"share|{k}": GC.top_station_share(basis(G), len(STA)) for k, G in ops.items()})
            v = N.read_at_best(R, arr, a0).reshape(-1)
            vv = max(float(v @ v), 1e-300)
            r.update({f"f_an|{k}": GC.frac(basis(G), v) for k, G in ops.items()})
            rows.append(r)
            # rules 39-40: an event at the same location and origin made with the chosen calibrated operator (+) or
            # with the plain 1-D ray (-), on the masked tune noise, scaled to this event's ||v||
            mc = crng.normal(size=6)
            n_n = mfn.shape[-1]
            t_c = 0.5 * n_n / 16.0
            for made in (chosen, "ray"):
                Gm = ops[made] / w[:, None]
                ev = ray1d()._event(Gm, mc, tt.T, t_c, len(STA), 100.0, noise.shape[-1])
                R0 = N.matched(N.pre16(ev)) / sd[:, None, None]
                v0 = N.read_at_best(R0, t_c + tt.T, 0.0).reshape(-1)
                k = np.sqrt(vv / max(float(v0 @ v0), 1e-300))
                Vc = N.peak_vectors(k * R0 + mfn * keep / sd[:, None, None])
                m = _margins({"ray": ops["ray"], chosen: ops[chosen]}, Vc, np.array([t_c * 16.0]), tt, Vn, o_n)
                ctrl.append({"set_id": sid, "t": float(e["t"]), "made": "chosen" if made == chosen else "ray",
                             "ray": m["ray"], "cand": m[chosen]})
        r_s = [x for x in rows if x["set_id"] == sid]
        print(f"{sid}: n {len(r_s)} new events; calibration {fit['n_rows']} rows from {fit['n_sources']} sources; "
              f"C3 law {fit['p3']}")
        if len(r_s) < 2:
            summ[sid] = {"n": len(r_s)}
            continue
        s = _boot(r_s, ("straight",) + CANDS, "t", SEED_BOOT)
        s = {"n": len(r_s), "chosen": chosen, "by": s}
        cs = {}
        for made in ("chosen", "ray"):
            c = [x for x in ctrl if x["set_id"] == sid and x["made"] == made]
            cs[made] = float(np.median([x["cand"] for x in c]) / np.median([x["ray"] for x in c]) - 1)
        s["controls"] = {"positive_gain": cs["chosen"], "negative_gain": cs["ray"],
                         "positive_passes": cs["chosen"] > 0, "negative_passes": cs["ray"] <= 0}
        summ[sid] = s
        for k, q in s["by"].items():
            tag = "  (CONFIRMATORY)" if k == chosen else "  (descriptive)"
            print(f"  {k:8s} m median {q['median']:.3f}; vs ray {q['gain']:+.1%} [95 % {q['ci95'][0]:+.1%}, "
                  f"{q['ci95'][1]:+.1%}]; improved in {q['share_improved']:.0%}" + tag)
        print(f"  controls: + gain {cs['chosen']:+.1%} ({'passes' if cs['chosen'] > 0 else 'FAILS'}), "
              f"- gain {cs['ray']:+.1%} ({'passes' if cs['ray'] <= 0 else 'FAILS'})")
        print(f"  top-station share median: ray {np.median([x['share|ray'] for x in r_s]):.2f}, {chosen} "
              f"{np.median([x['share|' + chosen] for x in r_s]):.2f}")
        if len(r_s) < N_MIN:
            print(f"  fewer than {N_MIN} events: descriptive only (card)")
    print(f"zones (card): {chosen} vs ray >= +20 % AND lower 95 % bound > 0 in both sets, n >= {N_MIN}, both controls "
          "passing -> ADR proposal; <= 0 in both (controls passing) -> negative; anything else -> near, owner decides")
    json.dump({"rows": rows, "controls": ctrl, "summary": summ}, open(a.out, "w"), indent=1, default=float)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="stage", required=True)
    c = sub.add_parser("controls"); c.add_argument("--out", default="controls.json")
    c = sub.add_parser("count"); c.add_argument("--out", default="count.json")
    c = sub.add_parser("select"); c.add_argument("--out", default="select.json"); c.add_argument("--sets", nargs="+", default=SETS)
    c = sub.add_parser("select2"); c.add_argument("--out", default="select2.json"); c.add_argument("--sets", nargs="+", default=SETS)
    c.add_argument("--no-egf", action="store_true")
    c = sub.add_parser("confirm"); c.add_argument("--select", default="select.json"); c.add_argument("--out", default="confirm.json")
    a = p.parse_args()
    {"controls": controls_stage, "count": count_stage, "select": select_stage, "select2": select2_stage,
     "confirm": confirm_stage}[a.stage](a)
