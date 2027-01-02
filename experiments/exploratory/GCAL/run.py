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


DROP_STATION = [None]          # card 19.14 (exploratory): index of a station whose rows are zeroed in every operator


def _drop(Gw):
    i = DROP_STATION[0]
    if i is None:
        return Gw
    assert Gw.shape[0] % 6 == 0, Gw.shape
    G2 = np.array(Gw, float, copy=True).reshape(2, Gw.shape[0] // 6, 3, -1)
    G2[:, i] = 0.0
    return G2.reshape(Gw.shape)


def _margins(ops, Vs, o_t, tt, Vn, o_n):
    R1 = ray1d()
    out = {}
    for k, Gw in ops.items():
        Gw = _drop(Gw)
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
                  "share_improved": float(np.mean([r[k] > r[bb] for r in rows])),
                  "p_one_sided": float(np.mean(np.asarray(bs[k]) <= 0.0)),         # card 19.3 (Holm), report only
                  "lower": {f"{al:g}": float(np.quantile(bs[k], al)) for al in (0.005, 0.02, 0.025)}}  # card 19.9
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


# ============================================================================================ widened confirmation
# card section 15 (declared 2026-12-26 before any waveform of it was read)
D3 = ROOT / "data/manifests/d3_ridgecrest_2019"
D3_SHA = {"isolated_events.tsv": "88add3d480a7439bc2fc42365530241cb23bf62a7a63e6b0c45b059ffa4cdfe2",
          "isolated_picks.tsv": "390ae9ef15a1c690852db723cc13bcd97a58e264df8b536d138bd9801caa8237"}
SEED_EXT, N_EXT, PICKS_MIN = 20261229, 150, 6
RC_SET = "ss_ridgecrest_2019_egf_v1"


def d3_split(scsn_id):
    """the declared D-3 split (PR #94, docs/DATA_USE_LEDGER.md): 'gcal' or 'v3'."""
    import hashlib
    u = int.from_bytes(hashlib.sha256(f"{scsn_id}|d3-split-v1".encode()).digest()[:8], "little") / 2 ** 64
    return "gcal" if u < 0.5 else "v3"


def _tsv(path):
    import csv
    return list(csv.DictReader(open(path), delimiter="\t"))


def ext_sample(events, picks, exclude_epochs=(), seed=SEED_EXT, n=N_EXT):
    """section 15 sample: gcal half (recomputed; a row whose split column differs stops the run), >= PICKS_MIN analyst
    picks, snr_med >= SNR_MIN, not within 1 s of an excluded origin; sorted by scsn_id, then n drawn without
    replacement with default_rng(seed). Returns (sample rows, number eligible)."""
    cnt = {}
    for p in picks:
        cnt[p["scsn_id"]] = cnt.get(p["scsn_id"], 0) + 1
    ex = np.asarray(sorted(exclude_epochs), float)
    elig = []
    for e in events:
        if d3_split(e["scsn_id"]) != e["split"]:
            raise SystemExit(f"event {e['scsn_id']}: split column {e['split']} differs from the declared rule: stop")
        if e["split"] != "gcal":
            continue
        t = float(e["origin_utc_epoch"])
        if ex.size and np.min(np.abs(ex - t)) < 1.0:
            continue
        if cnt.get(e["scsn_id"], 0) >= PICKS_MIN and float(e["snr_med"]) >= SNR_MIN:
            elig.append(e)
    elig.sort(key=lambda e: int(e["scsn_id"]))
    k = min(n, len(elig))
    idx = np.sort(np.random.default_rng(seed).choice(len(elig), k, replace=False))
    out = [elig[i] for i in idx]
    if any(d3_split(e["scsn_id"]) != "gcal" for e in out):                 # rule 40: never reached by construction
        raise SystemExit("a sampled event is outside the gcal half: stop")
    return out, len(elig)


def _variant(var, cal_t, cal_e, F, x, tt):
    """(weighted operator, travel times used to read it, travel times of the matching 1-D ray reading or None)."""
    if var == "C4":
        return cal_t.ops(x, F["t"])["C4"], tt, None
    if var == "C4g":
        return cal_t.ops(x, F["tg"])["C4"], tt, None
    if var == "C4e":
        return cal_e.ops(x, F["e"])["C4"], tt, None
    if var == "C4t":
        return cal_t.ops(x, F["t"])["C4"], tt + F["terms_t"].T, tt + F["terms_t"].T
    if var == "C5":
        return cal_e.ops(x, F["eg"])["C4"], tt + F["terms_e"].T, tt + F["terms_e"].T
    if var == "FILE":                                 # p1_cal_card §17.6: a frozen P1 calibration file
        cf = F["file"]
        a = GC.attenuation_rows(np.linalg.norm(cal_t.STA - x, axis=1), tt, tuple(cf["p3"]))
        return ((np.asarray(cf["c4"]) * a)[:, None] * cal_t.G("ray_fs", x), tt + np.asarray(cf["delays"]).T,
                tt + F["delays_all"].T)
    raise SystemExit(f"unknown frozen variant {var}: stop")


def _kstate(fc, var, sid=RC_SET):
    """everything that depends on the matched filter, built with a Ricker of fc Hz (card 17.4): noise reference, sd,
    weights, tune (and EGF) calibration and its fits. fc 2.0 is kernel.LEGACY."""
    from ttmt.kernel import Kernel, LEGACY
    N = n1()
    K = LEGACY if fc == 2.0 else Kernel(fc=fc)
    old = N.matched
    N.matched = lambda d16, K=K: K.matched(d16)[0]
    try:
        rd, STA, model, noise, mfn, keep, sd, Vn, w = _setup(sid)
        cal_t = _tune_cal(rd, STA, model, sd, w)
        cal_e = _egf_cal(rd, STA, model, sd, w) if var in ("C4e", "C5") else cal_t
    finally:
        N.matched = old
    F = {"t": cal_t.fit(), "tg": cal_t.fit(grid=GC.ATT_GRID_WIDE), "e": cal_e.fit(),
         "eg": cal_e.fit(grid=GC.ATT_GRID_WIDE), "terms_t": cal_t.terms(), "terms_e": cal_e.terms()}
    return dict(fc=fc, mf=lambda d16, K=K: K.matched(d16)[0], rd=rd, STA=STA, model=model, noise=noise, mfn=mfn,
                keep=keep, sd=sd, Vn=Vn, w=w, cal_t=cal_t, cal_e=cal_e, F=F,
                o_n=np.arange(Vn.shape[1], dtype=float))


def confirm_ext_stage(a):
    """sections 15 and 17.4: the variant frozen by select2 (matched filter --cand-fc), calibrated on every tune (and
    EGF) row, against the best 1-D ray reading (matched filter --ray-fc) on the declared sample of real isolated
    Ridgecrest events (gcal half), with +/- controls; the frozen variant and the ray with the 2 Hz filter are also
    reported (descriptive unless both filters are 2 Hz, the section 15 design)."""
    import hashlib
    from ttmt import datasets as DS
    from ttmt.synth import realdata as RD
    from ttmt.synth import inject as INJ
    N = n1()
    for f, h in D3_SHA.items():
        if hashlib.sha256((D3 / f).read_bytes()).hexdigest() != h:
            raise SystemExit(f"{f}: sha256 differs from the one declared in the card: stop")
    var = json.load(open(a.select2))["frozen"]
    if not var:
        raise SystemExit("select2 froze nothing (partial run or code check): stop")
    seen = [r["t"] for r in json.load(open(a.confirm))["rows"] if r["set_id"] == RC_SET]
    t0_epoch = __import__("obspy").UTCDateTime(DS.RIDGECREST.t0_utc).timestamp
    events = _tsv(D3 / "isolated_events.tsv")
    sample, n_elig = ext_sample(events, _tsv(D3 / "isolated_picks.tsv"), [t0_epoch + t for t in seen], n=a.n)
    print(f"sample: {len(sample)} of {n_elig} eligible gcal-half events; frozen variant {var}; matched filter "
          f"candidate {a.cand_fc} Hz, 1-D ray {a.ray_fc} Hz")
    S = {fc: _kstate(fc, var) for fc in sorted({2.0, a.cand_fc, a.ray_fc})}
    Sc, Sr, S2 = S[a.cand_fc], S[a.ray_fc], S[2.0]
    rd, STA, model = S2["rd"], S2["STA"], S2["model"]
    src = set(rd.man["source_meta"]["ids"])
    keys = {source_key("ridgecrest_2019", float(e["origin_utc_epoch"]) - t0_epoch) for e in sample}
    if keys & src:
        raise SystemExit(f"tune EGF sources inside the sample {sorted(keys & src)}: stop")
    names = list(rd.man["stations"])
    centre = DS.RIDGECREST.frame()
    _sta, sens = DS.RIDGECREST.stations(names, centre)
    if not np.allclose(_sta, STA):
        raise SystemExit("station coordinates differ from the set: stop")
    spec = importlib.util.spec_from_file_location("ridgecrest_isolated", ROOT / "tools/data/ridgecrest_isolated.py")
    RI = importlib.util.module_from_spec(spec); spec.loader.exec_module(RI)
    if list(RI.STATIONS) != names:
        raise SystemExit("station list of the fetch tool differs from the set: stop")
    from datetime import datetime, timezone
    days = {datetime.fromtimestamp(float(e["origin_utc_epoch"]), timezone.utc).replace(
        hour=0, minute=0, second=0, microsecond=0) for e in sample}
    need = {Path(RI.day_key(d, s, ch)).name for d in days for s in names for ch in ("HHE", "HHN", "HHZ")}
    # only the day files of the sample (rule 10), fetched when absent, each checked against the repository manifest
    listed = dict(reversed(ln.split("  ", 1)) for ln in (D3 / "fetched.sha256").read_text().split("\n") if ln)
    raw = Path(a.work) / "raw"; raw.mkdir(parents=True, exist_ok=True)
    byname = {Path(RI.day_key(d, s, ch)).name: RI.day_key(d, s, ch)
              for d in days for s in names for ch in ("HHE", "HHN", "HHZ")}
    for f in sorted(need & set(listed)):
        if not (raw / f).exists():
            (raw / f).write_bytes(RI._get(f"{RI.BUCKET}/{byname[f]}"))
        if hashlib.sha256((raw / f).read_bytes()).hexdigest() != listed[f]:
            raise SystemExit(f"{f}: sha256 differs from data/manifests/d3_ridgecrest_2019/fetched.sha256: stop")
    absent = {Path(x).name for x in (D3 / "missing_day_files.txt").read_text().split()}
    if need - set(listed) - absent:
        raise SystemExit(f"day files in neither fetched.sha256 nor missing_day_files.txt: "
                         f"{sorted(need - set(listed) - absent)[:5]}: stop")
    print(f"day files: {len(need & set(listed))} of {len(need)} needed verified; {len(need & absent)} absent at SCEDC "
          "(missing_day_files.txt)")
    def items():
        for e in sample:
            te = float(e["origin_utc_epoch"])
            a0 = te - WIN[0]
            d = datetime.fromtimestamp(te, timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
            seg = np.zeros((len(names), 3, int(round((WIN[0] + WIN[1]) * 100))))
            have = np.zeros(len(names), bool)
            for i, s in enumerate(names):
                xs = RI.load_station(Path(a.work), d, s, a0, te + WIN[1])
                if xs is not None:
                    seg[i] = xs / sens[i][:, None]            # counts -> m/s, as datasets.Ridgecrest.load_waveforms
                    have[i] = True
            X, Y = DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre)
            yield e["scsn_id"], te, float(e["mag"]), np.array([float(X), float(Y), float(e["depth_km"])]), seg, have

    _ext_measure(a, var, S, STA, model, items(), "scsn_id", n_elig, "Ridgecrest")


def _ext_measure(a, var, S, STA, model, items, ukey, n_elig, label):
    """the registered statistic, descriptive rows and +/- controls of confirm_ext (sections 15, 17.4), shared by the
    Ridgecrest and Hi-net readings; items yields (id, origin epoch, M, x, seg on [t - WIN[0], t + WIN[1]], have)."""
    from ttmt.synth import realdata as RD
    from ttmt.synth import inject as INJ
    N = n1()
    Sc, Sr, S2 = S[a.cand_fc], S[a.ray_fc], S[2.0]
    names = list(range(len(STA)))
    crng = np.random.default_rng(SEED_CTRL)
    rows, ctrl, dropped, why = [], [], [], []
    o_t = np.array([WIN[0] * 16.0])

    def ops_at(st, x, tt):
        Gv, ttv, ttr = _variant(var, st["cal_t"], st["cal_e"], st["F"], x, tt)
        return Gv, ttv, ttr, st["cal_t"].ops(x, st["F"]["t"])["ray"]

    for uid, te, mag, x, seg, have in items:
        a0 = te - WIN[0]
        tt = _tt(model, x, STA)
        arr = np.full((len(names), 2), np.nan)
        for i in np.flatnonzero(have):
            arr[i] = RD.pick_event(seg[i], 100.0, a0, te + tt[:, i])[0]
        tp = np.where(np.isfinite(arr[:, 0]), arr[:, 0], te + tt[0])
        snr = np.where(have, INJ.card_snr(seg, seg, 100.0, tp, a0), np.nan)
        if not (np.isfinite(arr).sum() >= 6 and np.nanmedian(snr) >= SNR_MIN):
            dropped.append(uid)
            why.append({ukey: uid, "n_picks": int(np.isfinite(arr).sum()), "snr_med": float(np.nanmedian(snr)),
                        "n_sta": int(have.sum())})                    # card 19.7: reason, for the record
            continue
        p16 = N.pre16(seg)
        R = {fc: st["mf"](p16) / st["sd"][:, None, None] for fc, st in S.items()}
        V = {fc: N.peak_vectors(R[fc]) for fc in S}
        Gv, ttv, ttr, _ = ops_at(Sc, x, tt)
        _, _, ttr_r, Gr = ops_at(Sr, x, tt)
        Gv2, ttv2, ttr2, Gr2 = ops_at(S2, x, tt)
        r = {ukey: uid, "t": te, "M": mag, "n_sta": int(have.sum()),
             "snr_med": float(np.nanmedian(snr))}
        r["cand"] = _margins({"k": Gv}, V[a.cand_fc], o_t, ttv, Sc["Vn"], Sc["o_n"])["k"]
        r["ray"] = _margins({"k": Gr}, V[a.ray_fc], o_t, tt, Sr["Vn"], Sr["o_n"])["k"]
        r["ray_d"] = (_margins({"k": Gr}, V[a.ray_fc], o_t, ttr_r, Sr["Vn"], Sr["o_n"])["k"] if ttr_r is not None
                      else r["ray"])
        if var == "FILE":                             # p1_cal_card §17.7: the rival with the candidate's exclusions
            Grx, ttx = _rival_x(Sc, Gr, x, tt)        # and delays (rule 26)
            r["ray_dx"] = _margins({"k": Grx}, V[a.ray_fc], o_t, ttx, Sr["Vn"], Sr["o_n"])["k"]
        r[var + "@2"] = _margins({"k": Gv2}, V[2.0], o_t, ttv2, S2["Vn"], S2["o_n"])["k"]
        r["ray@2"] = _margins({"k": Gr2}, V[2.0], o_t, tt, S2["Vn"], S2["o_n"])["k"]
        r["ray_d@2"] = (_margins({"k": Gr2}, V[2.0], o_t, ttr2, S2["Vn"], S2["o_n"])["k"] if ttr2 is not None
                        else r["ray@2"])
        r["share|ray"] = GC.top_station_share(basis(Gr), len(STA))
        r["share|cand"] = GC.top_station_share(basis(Gv), len(STA))
        rows.append(r)
        # +/- controls (rules 39-40): an event made with the candidate (+) or the plain 1-D ray (-), each through its
        # own filter's front end, on masked tune noise, scaled to this event's ||v||; read like the statistic
        mc = crng.normal(size=6)
        for made, st, Gm, ttm in (("chosen", Sc, Gv, ttv), ("ray", Sr, Gr, tt)):
            t_c = 0.5 * st["mfn"].shape[-1] / 16.0
            ev = ray1d()._event(Gm / st["w"][:, None], mc, ttm.T, t_c, len(STA), 100.0, st["noise"].shape[-1])
            pe = N.pre16(ev)
            oc = np.array([t_c * 16.0])
            m = {}
            for fc in sorted({a.cand_fc, a.ray_fc}):
                s2 = S[fc]
                R0 = s2["mf"](pe) / s2["sd"][:, None, None]
                v = N.read_at_best(R[fc], arr, a0).reshape(-1)
                v0 = N.read_at_best(R0, t_c + ttm.T, 0.0).reshape(-1)
                k = np.sqrt(max(float(v @ v), 1e-300) / max(float(v0 @ v0), 1e-300))
                m[fc] = N.peak_vectors(k * R0 + s2["mfn"] * s2["keep"] / s2["sd"][:, None, None])
            if var == "FILE":
                Grx, ttx = _rival_x(Sc, Gr, x, tt)
                xr = {"ray_dx": _margins({"k": Grx}, m[a.ray_fc], oc, ttx, Sr["Vn"], Sr["o_n"])["k"]}
            else:
                xr = {}
            ctrl.append({**xr, ukey: uid, "made": made,              # same base as the statistic
                         "ray": _margins({"k": Gr}, m[a.ray_fc], oc, tt, Sr["Vn"], Sr["o_n"])["k"],
                         "ray_d": (_margins({"k": Gr}, m[a.ray_fc], oc, ttr_r, Sr["Vn"], Sr["o_n"])["k"]
                                   if ttr_r is not None else None),
                         "cand": _margins({"k": Gv}, m[a.cand_fc], oc, ttv, Sc["Vn"], Sc["o_n"])["k"]})
    print(f"usable {len(rows)}; dropped by the section 12 usability rule {len(dropped)} (not replaced)")
    for w_ in why:
        print(f"  dropped {w_[ukey]}: picks {w_['n_picks']} (need 6), snr_med {w_['snr_med']:.2f} (need {SNR_MIN}), "
              f"stations {w_['n_sta']}")
    summ = {"n": len(rows), "n_eligible": n_elig, "dropped": dropped, "dropped_why": why, "frozen": var, "cand_fc": a.cand_fc,
            "ray_fc": a.ray_fc}
    bases = (("ray", "ray_d", "ray_dx") if var == "FILE" else ("ray", "ray_d") if var in ("C4t", "C5")
             else ("ray",))        # variants read with delays (_variant)
    if len(rows) >= 2:
        summ["primary"] = _boot(rows, ("cand",), ukey, SEED_BOOT, base={"cand": bases})["cand"]
        summ["descriptive"] = {
            "frozen@2_vs_same_base": _boot(rows, (var + "@2",), ukey, SEED_BOOT, base={var + "@2": bases})[var + "@2"],
            "frozen@2_vs_ray@2": _boot(rows, (var + "@2",), ukey, SEED_BOOT,
                                       base={var + "@2": ("ray@2", "ray_d@2")})[var + "@2"],
            "cand_vs_ray_read_same_way": _boot(rows, ("cand",), ukey, SEED_BOOT, base={"cand": "ray_d"})["cand"]}

        def _ctl(m):
            c = [x for x in ctrl if x["made"] == m]
            den = max(np.median([x[b] for x in c]) for b in bases)
            return float(np.median([x["cand"] for x in c]) / den - 1)
        cs = {m: _ctl(m) for m in ("chosen", "ray")}
        summ["controls"] = {"positive_gain": cs["chosen"], "negative_gain": cs["ray"],
                            "positive_passes": cs["chosen"] > 0, "negative_passes": cs["ray"] <= 0}
        q = summ["primary"]
        print(f"  {var} ({a.cand_fc} Hz) vs best 1-D ray reading ({a.ray_fc} Hz) {q['base']}: {q['gain']:+.1%} "
              f"[95 % {q['ci95'][0]:+.1%}, {q['ci95'][1]:+.1%}], improved in {q['share_improved']:.0%} "
              f"(PRIMARY, {label} only)")
        for k, q in summ["descriptive"].items():
            print(f"  {k}: {q['gain']:+.1%} [95 % {q['ci95'][0]:+.1%}, {q['ci95'][1]:+.1%}] (descriptive)")
        print(f"  controls: + {cs['chosen']:+.1%} ({'passes' if cs['chosen'] > 0 else 'FAILS'}), "
              f"- {cs['ray']:+.1%} ({'passes' if cs['ray'] <= 0 else 'FAILS'})")
        print(f"  top-station share median: ray {np.median([x['share|ray'] for x in rows]):.2f}, candidate "
              f"{np.median([x['share|cand'] for x in rows]):.2f}")
    if len(rows) < N_MIN:
        print(f"  fewer than {N_MIN} usable events: descriptive only (card section 6)")
    summ["valid_n"] = len(rows) >= N_MIN
    print(f"{label} reading only; the pass / near / fail verdict needs both sets (section 6)")
    json.dump({"rows": rows, "controls": ctrl, "summary": summ}, open(a.out, "w"), indent=1, default=float)

def _rival_x(Sc, Gr, x, tt):
    """p1_cal_card §17.7: the 1-D ray with the calibration file's excluded rows set to 0 and read at the file's
    delays (the candidate's own picks and exclusions given to the rival as well)."""
    cf = Sc["F"]["file"]
    names = list(cf["stations"])
    Grx = Gr.copy()
    if cf.get("excluded"):
        Grx[GC.excluded_rows(names, [tuple(e) for e in cf["excluded"]])] = 0.0
    return Grx, tt + np.asarray(cf["delays"]).T


def confirm_calfile_stage(a):
    """p1_cal_card §17.6: the frozen P1 calibration file(s) (C4t at --cand-fc, its own gains, law and delays) against
    the best 1-D ray reading at --ray-fc (all rows; delays from the same calibration events' analyst picks, all rows)
    on new gcal-half Ridgecrest events, seed 20261232, excluding every origin already used; same statistic, controls
    and usability rule as confirm_ext. With two files: Holm, one-sided, on p_one_sided."""
    import hashlib
    from datetime import datetime, timezone
    from ttmt import datasets as DS
    for f, h in D3_SHA.items():
        if hashlib.sha256((D3 / f).read_bytes()).hexdigest() != h:
            raise SystemExit(f"{f}: sha256 differs from the one declared in the card: stop")
    files = [json.load(open(f)) for f in a.files]
    for cf in files:
        if cf.get("matched_fc") != a.cand_fc or not cf.get("not_p1_targets"):
            raise SystemExit("calibration file filter differs from --cand-fc, or not marked not_p1_targets: stop")
    t0_epoch = __import__("obspy").UTCDateTime(DS.RIDGECREST.t0_utc).timestamp
    events = _tsv(D3 / "isolated_events.tsv")
    ev = {e["scsn_id"]: e for e in events}
    seen = [t0_epoch + r["t"] for r in json.load(open(a.confirm))["rows"] if r["set_id"] == RC_SET]
    used_ids = [r["scsn_id"] for r in json.load(open(a.confirm_ext))["rows"]] + list(json.load(open(a.lag))["ids"])
    cal_ids = set(files[0]["calibration_events"]["scsn_id"])
    if not cal_ids <= set(used_ids):
        raise SystemExit("calibration events outside the excluded set: stop")
    excl = seen + [float(ev[i]["origin_utc_epoch"]) for i in used_ids]
    sample, n_elig = ext_sample(events, _tsv(D3 / "isolated_picks.tsv"), excl, seed=a.seed, n=a.n)
    ids = [e["scsn_id"] for e in sample]
    if set(ids) & set(used_ids) or set(ids) & cal_ids:
        raise SystemExit("an already used event is in the sample: stop")
    print(f"sample: {len(sample)} of {n_elig} eligible gcal-half events not used before; seed {a.seed}")
    S = {fc: _kstate(fc, "C4t") for fc in sorted({2.0, a.cand_fc, a.ray_fc})}
    rd, STA, model = S[2.0]["rd"], S[2.0]["STA"], S[2.0]["model"]
    names = list(rd.man["stations"])
    for cf in files:
        if list(cf["stations"]) != names:
            raise SystemExit("station order of the file differs from the set: stop")
    src = set(rd.man["source_meta"]["ids"])
    if {source_key("ridgecrest_2019", float(e["origin_utc_epoch"]) - t0_epoch) for e in sample} & src:
        raise SystemExit("tune EGF sources inside the sample: stop")
    centre = DS.RIDGECREST.frame()
    _sta, sens = DS.RIDGECREST.stations(names, centre)
    # the rival's delays: analyst pick minus predicted, median over the calibration events, every row
    pk = {}
    for q in _tsv(D3 / "isolated_picks.tsv"):
        pk.setdefault(q["scsn_id"], {})[(q["station"], q["phase"])] = float(q["travel_time_s"])
    d = []
    for i in sorted(cal_ids):
        e = ev[i]
        X, Y = DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre)
        tt = _tt(model, np.array([float(X), float(Y), float(e["depth_km"])]), STA)
        d.append([[pk.get(i, {}).get((s, ph), np.nan) - tt[b, k] for b, ph in enumerate("PS")]
                  for k, s in enumerate(names)])
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            delays_all = np.nan_to_num(np.nanmedian(np.array(d, float), axis=0))
    spec = importlib.util.spec_from_file_location("ridgecrest_isolated", ROOT / "tools/data/ridgecrest_isolated.py")
    RI = importlib.util.module_from_spec(spec); spec.loader.exec_module(RI)
    days = {datetime.fromtimestamp(float(e["origin_utc_epoch"]), timezone.utc).replace(
        hour=0, minute=0, second=0, microsecond=0) for e in sample}
    need = {Path(RI.day_key(dd, s, ch)).name for dd in days for s in names for ch in ("HHE", "HHN", "HHZ")}
    listed = dict(reversed(ln.split("  ", 1)) for ln in (D3 / "fetched.sha256").read_text().split("\n") if ln)
    raw = Path(a.work) / "raw"; raw.mkdir(parents=True, exist_ok=True)
    byname = {Path(RI.day_key(dd, s, ch)).name: RI.day_key(dd, s, ch)
              for dd in days for s in names for ch in ("HHE", "HHN", "HHZ")}
    for f in sorted(need & set(listed)):
        if not (raw / f).exists():
            (raw / f).write_bytes(RI._get(f"{RI.BUCKET}/{byname[f]}"))
        if hashlib.sha256((raw / f).read_bytes()).hexdigest() != listed[f]:
            raise SystemExit(f"{f}: sha256 differs from fetched.sha256: stop")
    absent = {Path(x).name for x in (D3 / "missing_day_files.txt").read_text().split()}
    if need - set(listed) - absent:
        raise SystemExit("day files in neither fetched.sha256 nor missing_day_files.txt: stop")

    def items():
        for e in sample:
            te = float(e["origin_utc_epoch"])
            a0 = te - WIN[0]
            dd = datetime.fromtimestamp(te, timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
            seg = np.zeros((len(names), 3, int(round((WIN[0] + WIN[1]) * 100))))
            have = np.zeros(len(names), bool)
            for i, s in enumerate(names):
                xs = RI.load_station(Path(a.work), dd, s, a0, te + WIN[1])
                if xs is not None:
                    seg[i] = xs / sens[i][:, None]
                    have[i] = True
            X, Y = DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre)
            yield e["scsn_id"], te, float(e["mag"]), np.array([float(X), float(Y), float(e["depth_km"])]), seg, have

    out, base = {}, a.out
    for k, (fn, cf) in enumerate(zip(a.files, files)):
        for st in S.values():
            st["F"] = dict(st["F"], file=cf, delays_all=delays_all)
        a.out = base.replace(".json", f"_{k}.json")
        print(f"file {fn}")
        _ext_measure(a, "FILE", S, STA, model, items(), "scsn_id", n_elig, "Ridgecrest")
        out[fn] = json.load(open(a.out))["summary"]
    a.out = base
    ps = sorted((v["primary"]["p_one_sided"], fn) for fn, v in out.items() if "primary" in v)
    m = len(ps)
    alive = True
    for j, (pv, fn) in enumerate(ps):                 # Holm step-down, one-sided alpha 0.025
        rej = alive and pv <= 0.025 / (m - j)
        alive = rej
        q = out[fn]
        q["holm_rejects"] = bool(rej)
        ok = bool(q["controls"]["positive_passes"] and q["controls"]["negative_passes"] and q["valid_n"])
        g = q["primary"]["gain"]                      # §17.7: goal +20 % (section 6 zones, rule 36)
        q["zone"] = ("invalid (controls or n)" if not ok else "passes" if rej and g >= 0.20 else
                     "near" if rej or g >= 0.20 else "fails")
        q["passes"] = q["zone"] == "passes"
        print(f"{fn}: p {pv:.4f}, Holm threshold {0.025 / (m - j):.4f}, rejects {rej}, gain {g:+.1%}; zone {q['zone']}")
    json.dump({"files": a.files, "seed": a.seed, "n_eligible": n_elig, "ids": ids,
               "delays_all": delays_all.tolist(), "summaries": out}, open(base, "w"), indent=1, default=float)


HN_SET = "ss_hinet_2012_egf_v1"
HN_STATIONS = ["ATKH", "INWH", "NAZH", "ONIH", "THTH", "TSTH", "YNZH"]   # tools/data/hinet_isolated_fetch.py
HN_WIN0 = -60.0                                       # V-3 window start (fetch tool WIN[0]); the files hold 150 s
UNIT_RATIO = (0.1, 10.0)                              # section 16: same order of magnitude as the tune noise
HN_TUNE_BAND = (2.0, 8.0, 4)                          # ATLAS-0 amendment 5 erratum 2: the tune SAC are nm/s, band
                                                      # limited like scipy butter(N=4, 2-8 Hz) applied zero-phase:
                                                      # |H|^2 0.418 at 1.95 Hz, 0.50 at 8 Hz (measured 0.41, 0.50)


def hinet_match_tune(seg):
    """card 16.2: new Hi-net windows (win2sac_32 output through HinetPy 0.13.0 extract_sac, velocity in nm/s with the
    sensitivity removed, the same unit as the tune SAC) band-limited like the tune record: scipy butter(N=4) 2-8 Hz
    at 100 Hz through sosfiltfilt, per trace. Linear, so the matched filter and the controls see the tune's band."""
    from scipy.signal import butter, sosfiltfilt
    sos = butter(HN_TUNE_BAND[2], HN_TUNE_BAND[:2], btype="band", fs=100.0, output="sos")
    x = np.asarray(seg, float)
    return sosfiltfilt(sos, x - x.mean(-1, keepdims=True), axis=-1)


def hinet_sample(isolated, exclude_epochs=(), seed=SEED_EXT, n=N_EXT):
    """section 16 sample: the V-3 isolated list (fetch tool stage snr), gcal half recomputed from the JMA id (a row
    whose split field differs stops the run), >= PICKS_MIN JMA picks at the 7 stations (P and S counted apart),
    snr_med >= SNR_MIN, not within 1 s of an excluded origin; sorted by id, then n drawn without replacement with
    default_rng(seed). Returns (sample rows, number eligible)."""
    ex = np.asarray(sorted(exclude_epochs), float)
    elig = []
    for e in isolated:
        if d3_split(e["id"]) != e["split"]:
            raise SystemExit(f"event {e['id']}: split field {e['split']} differs from the declared rule: stop")
        if e["split"] != "gcal":
            continue
        if ex.size and np.min(np.abs(ex - float(e["t"]))) < 1.0:
            continue
        npk = sum(len(v) for k, v in e["picks"].items() if k in HN_STATIONS)
        if npk >= PICKS_MIN and float(e["snr_med"]) >= SNR_MIN:
            elig.append(e)
    elig.sort(key=lambda e: e["id"])
    k = min(n, len(elig))
    idx = np.sort(np.random.default_rng(seed).choice(len(elig), k, replace=False))
    out = [elig[i] for i in idx]
    if any(d3_split(e["id"]) != "gcal" for e in out):                       # rule 40: never reached by construction
        raise SystemExit("a sampled event is outside the gcal half: stop")
    return out, len(elig)


def noise_floor(x16, win=32, q=5.0):
    """card 19.6: the quiet floor of (ns, 3, n) 16 Hz data: per trace the q-th percentile of the RMS in
    non-overlapping win-sample (2 s) windows, median over traces. Unlike the plain std it is not set by event
    energy in the block (the Hi-net tune noise holds quiet stretches ~65 nm/s and coda ~27 um/s at ATKH), and a unit
    error (factors 1e3-1e9) still moves it by the same factor."""
    x = np.asarray(x16, float)
    k = x.shape[-1] // win
    r = np.sqrt((x[..., : k * win].reshape(x.shape[:-1] + (k, win)) ** 2).mean(-1))
    return float(np.median(np.percentile(r, q, axis=-1)))


LOUD_SHARE, LOUD_X, LOUD_PAD = 0.05, 10.0, 1             # card 19.6: share, factor over the floor, pad (2 s windows)


def loud_keep(x16, keep, floor=None, win=32, names=None):
    """card 19.6-19.8: keep (ns, 1, n) with every 2 s window whose RMS on any component of a station exceeds LOUD_X x
    THAT STATION's quiet floor masked as well (5th percentile of its 2 s RMS, median over its components), padded by
    LOUD_PAD windows (2 s) on each side, without wrap-around. `floor` is ignored (kept for the call signature); the
    masked share per station is printed when names are given."""
    x = np.asarray(x16, float)
    k = x.shape[-1] // win
    rr = np.sqrt((x[..., : k * win].reshape(x.shape[:-1] + (k, win)) ** 2).mean(-1))          # (ns, 3, k)
    fl = np.median(np.percentile(rr, 5.0, axis=-1), axis=1)                                   # (ns,)
    loud = (rr > LOUD_X * fl[:, None, None]).any(1)                                           # (ns, k)
    for _ in range(LOUD_PAD):
        nb = np.zeros_like(loud)
        nb[:, 1:] |= loud[:, :-1]; nb[:, :-1] |= loud[:, 1:]          # neighbours, no wrap-around
        loud = loud | nb
    m = np.repeat(loud, win, -1)
    m = np.concatenate([m, np.repeat(loud[:, -1:], x.shape[-1] - m.shape[-1], -1)], -1)
    out = keep * (~m)[:, None, : keep.shape[-1]]
    if names is not None:
        print("card 19.8: loud mask share per station: " + ", ".join(
            f"{s_} {float(np.mean(m[i])):.2f}" for i, s_ in enumerate(names)))
    return out


def same_date_state(S, segs, seed=20261230, n_orig=10000):
    """card 19.8 (as Ridgecrest 18.1): per filter, the noise peak vectors from the pre-origin stretches [t-30, t-1] s
    of the sampled windows themselves (front end of that filter, sd of the tune weights, 2 s trimmed at each edge,
    concatenated), and n_orig origins drawn with default_rng(seed). Operators, weights and controls unchanged."""
    N = n1()
    raw16 = np.concatenate([N.pre16(seg[:, :, : int((WIN[0] - 1.0) * 100)])[:, :, 32:-32] for seg, _h in segs], -1)
    lk = loud_keep(raw16, np.ones((raw16.shape[0], 1, raw16.shape[-1])))
    print(f"card 19.8 same-date reference: share of samples in loud stretches (> {LOUD_X:g}x the station floor) "
          f"{1.0 - float(lk.mean()):.3f} (not masked: no catalogue mask beyond the V-3 isolation rule)")
    out = {}
    for fc, st in S.items():
        v = []
        for seg, have in segs:
            p16 = N.pre16(seg[:, :, : int((WIN[0] - 1.0) * 100)])
            v.append(N.peak_vectors(st["mf"](p16) / st["sd"][:, None, None])[:, 32:-32])
        Vn = np.concatenate(v, axis=1)
        rng = np.random.default_rng(seed)
        o_n = np.sort(rng.choice(Vn.shape[1] - 240, min(n_orig, Vn.shape[1] - 240), replace=False)).astype(float)
        out[fc] = dict(st, Vn=Vn, o_n=o_n)
    return out


def hinet_window(W, e, listed):
    """(7, 3, n) E, N, U on [t - WIN[0], t + WIN[1]) from the V-3 window file of event e, in the fetch tool's units,
    and the stations with a complete trace. The file must be listed in windows.sha256 with the same hash."""
    import hashlib
    t0w = float(e["t"]) + HN_WIN0
    f = Path(W) / "win" / f"win_{int(round(t0w))}.npz"
    if not f.exists():
        return None, None
    if listed.get(f.name) != hashlib.sha256(f.read_bytes()).hexdigest():
        raise SystemExit(f"{f.name}: missing from windows.sha256 or hash differs: stop")
    z = np.load(f)
    if "unit" not in z.files or str(z["unit"]) != "nm/s":                  # section 16.2: declared by the fetch tool
        raise SystemExit(f"{f.name}: no unit field 'nm/s' (counts or unknown units): stop and declare")
    if list(z["codes"]) != HN_STATIONS or abs(float(z["t0"]) - t0w) > 1e-3:
        raise SystemExit(f"{f.name}: station codes or start time differ from the fetch tool: stop")
    k0 = int(round((float(e["t"]) - WIN[0] - t0w) * 100.0))
    n = int(round((WIN[0] + WIN[1]) * 100.0))
    seg = np.asarray(z["data"], float)[:, :, k0:k0 + n]
    if seg.shape[-1] != n:
        raise SystemExit(f"{f.name}: shorter than the read window: stop")
    have = np.isfinite(seg).all(axis=(1, 2))
    seg = np.where(have[:, None, None], np.where(np.isfinite(seg), seg, 0.0), 0.0)   # incomplete: zeros, as Ridgecrest
    seg[have] = hinet_match_tune(seg[have])
    return seg, have


def confirm_ext_hinet_stage(a):
    """sections 16 and 16.1: the confirm_ext statistic on the gcal half of the V-3 Hi-net isolated events (laptop
    download, raw files outside the repository), each method with its matched filter chosen on Hi-net tune."""
    from ttmt import datasets as DS
    N = n1()
    W = Path(a.work)
    var = json.load(open(a.select2))["frozen"]
    if not var:
        raise SystemExit("select2 froze nothing: stop")
    iso = json.load(open(W / "isolated.json"))
    if iso["rule"].get("split") != "d3-split-v1":
        raise SystemExit("isolated.json was not built with the d3-split-v1 rule: stop")
    _ln = [ln.split("  ", 1)[1] for ln in (W / "windows.sha256").read_text().split("\n") if ln]
    if len(_ln) != len(set(_ln)):                       # card 19.10: one window file per event
        raise SystemExit("windows.sha256 lists a window name twice: two events share a file: stop")
    listed = dict(reversed(ln.split("  ", 1)) for ln in (W / "windows.sha256").read_text().split("\n") if ln)
    t0_tune = __import__("obspy").UTCDateTime(DS.HINET.t0_utc).timestamp
    seen = [t0_tune + r["t"] for r in json.load(open(a.confirm))["rows"] if r["set_id"] == HN_SET]
    sample, n_elig = hinet_sample(iso["isolated"], seen, n=a.n)
    print(f"sample: {len(sample)} of {n_elig} eligible gcal-half Hi-net events; frozen variant {var}; matched filter "
          f"candidate {a.cand_fc} Hz, 1-D ray {a.ray_fc} Hz")
    S = {fc: _kstate(fc, var, HN_SET) for fc in sorted({2.0, a.cand_fc, a.ray_fc})}
    rd, STA, model = S[2.0]["rd"], S[2.0]["STA"], S[2.0]["model"]
    names = list(rd.man["stations"])
    if names != HN_STATIONS:
        raise SystemExit("station order of the set differs from the fetch tool: stop")
    rec_end = t0_tune + DS.HINET.eval[1]                 # whole tune record (cal + eval), 2012-09-02
    if any(t0_tune - 60.0 <= float(e["t"]) <= rec_end + 60.0 for e in sample):
        raise SystemExit("a sampled event falls inside the tune record (EGF sources): stop")
    centre = DS.HINET.frame()
    xy = np.array([[float(v) for v in DS.HINET.to_xy(iso["stations"][s][0], iso["stations"][s][1], centre)]
                   for s in names])
    if np.max(np.hypot(*(xy - STA[:, :2]).T)) > 0.5:
        raise SystemExit("station coordinates of the NIED list differ from the set by more than 0.5 km: stop")
    tune_rms = noise_floor(N.pre16(S[2.0]["noise"]))       # card 19.6: quiet floor, not the std of the block
    _x = N.pre16(S[2.0]["noise"]) * S[2.0]["keep"]          # catalogued events masked, as the noise reference
    _k = _x.shape[-1] // 32
    _r = np.sqrt((_x[..., : _k * 32].reshape(_x.shape[:-1] + (_k, 32)) ** 2).mean(-1))
    _r = _r[_r > 0]                                        # windows fully masked are left out
    print(f"tune noise floor {tune_rms:.4g}; share of unmasked 2 s windows above 10x the floor: "
          f"{float(np.mean(_r > 10 * tune_rms)):.3f} (card 19.6, descriptive)")
    loud_share = float(np.mean(_r > 10 * tune_rms))
    ratios, ratio_ids = [], []

    def items():
        for e in sample:
            seg, have = hinet_window(W, e, listed)
            if seg is None:
                continue
            if have.any():                                # sections 16 and 16.2: units, on every file read
                ratio = float(noise_floor(N.pre16(seg[have])) / tune_rms)
                ratios.append(ratio); ratio_ids.append(e["id"])
                if not UNIT_RATIO[0] <= ratio <= UNIT_RATIO[1]:
                    raise SystemExit(f"{e['id']}: pre-origin noise RMS / tune noise RMS = {ratio:.3g}, outside "
                                     f"{UNIT_RATIO}: units or gain differ from the tune record: stop and declare")
            X, Y = DS.HINET.to_xy(float(e["lat"]), float(e["lon"]), centre)
            yield e["id"], float(e["t"]), e.get("mag"), np.array([float(X), float(Y), float(e["dep"])]), seg, have
        if ratios:
            i_lo, i_hi = int(np.argmin(ratios)), int(np.argmax(ratios))   # card 19.11: which files set the range
            print(f"unit check extremes: lowest {ratio_ids[i_lo]} {ratios[i_lo]:.3g}, highest {ratio_ids[i_hi]} "
                  f"{ratios[i_hi]:.3g}")
            print(f"unit check on {len(ratios)} files: noise RMS / tune, median {np.median(ratios):.3g}, range "
                  f"[{min(ratios):.3g}, {max(ratios):.3g}]")

    _ext_measure(a, var, S, STA, model, items(), "id", n_elig, "Hi-net")
    if getattr(a, "primary_only", False):                # card 19.14 drop-one reading: reference (a) only
        return
    if loud_share > LOUD_SHARE or getattr(a, "force_loudmask", False):
        lk = loud_keep(N.pre16(S[2.0]["noise"]), S[2.0]["keep"], names=names)     # same mask for every filter
        S2 = {fc: dict(st, Vn=N.peak_vectors(st["mfn"] * lk / st["sd"][:, None, None])) for fc, st in S.items()}
        a2 = __import__("types").SimpleNamespace(**{**vars(a), "out": str(a.out).replace(".json", "_loudmask.json")})
        print(f"card 19.6 sensitivity (descriptive): loud stretches masked in the noise reference -> {a2.out}")
        _ext_measure(a2, var, S2, STA, model, items(), "id", n_elig, "Hi-net, loud stretches masked (descriptive)")
    # card 19.8: third reference, always read (descriptive): same-date noise from the sampled windows themselves
    segs = [(seg, have) for _i, _t, _m, _x, seg, have in items()]
    if segs:
        S3 = same_date_state(S, segs)
        a3 = __import__("types").SimpleNamespace(**{**vars(a), "out": str(a.out).replace(".json", "_samedate.json")})
        print(f"card 19.8 same-date noise reference (descriptive), {S3[2.0]['Vn'].shape[1]} noise samples -> {a3.out}")
        _ext_measure(a3, var, S3, STA, model, items(), "id", n_elig, "Hi-net, same-date noise (descriptive)")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="stage", required=True)
    c = sub.add_parser("controls"); c.add_argument("--out", default="controls.json")
    c = sub.add_parser("count"); c.add_argument("--out", default="count.json")
    c = sub.add_parser("select"); c.add_argument("--out", default="select.json"); c.add_argument("--sets", nargs="+", default=SETS)
    c = sub.add_parser("select2"); c.add_argument("--out", default="select2.json"); c.add_argument("--sets", nargs="+", default=SETS)
    c.add_argument("--no-egf", action="store_true")
    c = sub.add_parser("confirm"); c.add_argument("--select", default="select.json"); c.add_argument("--out", default="confirm.json")
    c = sub.add_parser("confirm_ext"); c.add_argument("--select2", default="select2.json")
    c.add_argument("--confirm", default="confirm.json"); c.add_argument("--work", required=True)
    c.add_argument("--out", default="confirm_ext.json"); c.add_argument("--n", type=int, default=N_EXT)
    c.add_argument("--cand-fc", type=float, default=2.0); c.add_argument("--ray-fc", type=float, default=2.0)
    c.add_argument("--set", choices=["ridgecrest", "hinet"], default="ridgecrest")
    c = sub.add_parser("confirm_calfile"); c.add_argument("--files", nargs="+", required=True)
    c.add_argument("--confirm", default="confirm.json"); c.add_argument("--confirm-ext", default="confirm_ext.json")
    c.add_argument("--lag", default="lag_confirm.json"); c.add_argument("--work", required=True)
    c.add_argument("--out", default="confirm_calfile.json"); c.add_argument("--n", type=int, default=150)
    c.add_argument("--seed", type=int, default=20261232)
    c.add_argument("--cand-fc", type=float, default=2.0); c.add_argument("--ray-fc", type=float, default=4.0)
    a = p.parse_args()
    if a.stage == "confirm_ext" and a.set == "hinet":
        a.stage = "confirm_ext_hinet"
    {"confirm_ext": confirm_ext_stage, "confirm_calfile": confirm_calfile_stage, "confirm_ext_hinet": confirm_ext_hinet_stage, "controls": controls_stage, "count": count_stage, "select": select_stage, "select2": select2_stage,
     "confirm": confirm_stage}[a.stage](a)
