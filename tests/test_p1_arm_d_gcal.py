"""Arm D with the GCAL operator (draft, off by default; GCAL card, draft ADR-0014), known-truth tests (rules 39-40).

1. Equivalence (negative): with unit gains, the identity law (a = bP = bS = 0, r = 1) and zero delays, "gcal_c4t"
   equals the 1-D ray with free surface node by node, and the travel times are unchanged.
2. Commutation: per-(phase, station) row factors commute with the per-station M0 whitening.
3. Delays: the file's delays move the node travel times exactly; onset terms together with gcal delays are refused
   (no double count); a matched_fc different from the file's, or a file not declared free of P1 targets, is refused.
4. Filter: kernel_for(2.0) is the LEGACY kernel itself (registered path untouched) and Kernel(fc=2.0) matches it.
5. Known truth (positive and negative): records generated with a known C4t operator (non-uniform gains, a law and
   station delays) at 3 isolated sources. Arm D with the true file hits >= 0.9 of them; with the delays of the file
   set to zero, the best hit score drops on at least 2 of the 3 sources (the delays matter).
6. Lag per phase (draft, GCAL p1_cal_card §12): lag_ps=(0.25, 0.25) gives the same detections as the default
   (negative/equivalence); malformed lag_ps, lag_ps beside a file lag_s, and lag_ps measured at another filter frequency are refused; on records generated with
   the measured Ridgecrest lags (P 0.125 s, S 0.19 s), reading with those lags hits >= 0.9 of the sources and beats
   the frozen 0.25 s on at least 2 of 3 (positive).
"""
import json
from pathlib import Path

import numpy as np
import pytest

from ttmt.kernel import LEGACY, Kernel, ricker
from ttmt.p1.arm_d import ArmD, ArmDConfig, front_end, gcal_operator, kernel_for, load_gcal, operators, travel_times
from ttmt.ray_operator import ray_operator
from ttmt.stats import TOL_KM, TOL_S, label_voronoi
from ttmt.synth.realdata import pred_model
from ttmt.v2.m0 import whiten_operators

SEED = 20261227
FS, DUR, LAG, SNR = 100.0, 48.0, 0.25, 12.0
ORIGINS = (8.0, 20.0, 33.0)
CFG = dict(depths_km=(4.0, 8.0, 12.0), node_step_km=3.0, kmax=4)


def _file(tmp_path, ns, c4=None, p3=(0.0, 0.0, 0.0, 1.0), delays=None, fc=2.0, name="cal.json", clean=True,
          lag=None, excluded=None):
    d = {"lag_s": lag} if lag is not None else {}
    if excluded is not None:
        d["excluded"] = excluded
    d |= {"c4": (np.ones(6 * ns) if c4 is None else np.asarray(c4)).tolist(), "p3": list(p3),
         "delays": (np.zeros((ns, 2)) if delays is None else np.asarray(delays)).tolist(), "matched_fc": fc,
         "stations": [f"S{i}" for i in range(ns)], "calibration_events": "test", "not_p1_targets": clean}
    p = tmp_path / name
    p.write_text(json.dumps(d))
    return str(p)


@pytest.fixture(scope="module")
def net():
    rng = np.random.default_rng(SEED)
    return np.c_[rng.uniform(-12, 12, (6, 2)), np.zeros(6)], pred_model("ridgecrest_2019")


def test_identity_file_equals_ray_with_free_surface(net, tmp_path):
    STA, model = net
    cfg = ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=_file(tmp_path, len(STA)))
    arm = ArmD(STA, model, cfg=cfg)
    ref = np.stack([ray_operator(x, STA, model, free_surface=True) for x in arm.XN])
    assert np.max(np.abs(arm.G - ref)) <= 1e-12 * np.max(np.abs(ref))
    assert np.array_equal(arm.tt, travel_times(arm.XN, STA, model))


def test_row_factors_commute_with_whitening(net):
    STA, model = net
    rng = np.random.default_rng([SEED, 2])
    ns = len(STA)
    A = rng.normal(size=(ns, 3, 3))
    L = A @ A.transpose(0, 2, 1) + 3 * np.eye(3)
    XN = np.array([[1.0, 2.0, 6.0], [-3.0, 0.5, 9.0]])
    G = operators(XN, STA, model, "ray")
    c = np.repeat(rng.uniform(0.5, 2.0, 2 * ns), 3)
    Gw = whiten_operators(G, L)[0]
    Gcw = whiten_operators(c[None, :, None] * G, L)[0]
    assert np.allclose(Gcw, c[None, :, None] * Gw, rtol=1e-12, atol=1e-14)


def test_delays_and_refusals(net, tmp_path):
    STA, model = net
    ns = len(STA)
    d = np.random.default_rng([SEED, 3]).uniform(-0.3, 0.3, (ns, 2))
    arm = ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=_file(tmp_path, ns, delays=d)))
    assert np.allclose(arm.tt - travel_times(arm.XN, STA, model), d.T[None], atol=1e-15)
    with pytest.raises(ValueError):                                   # two sets of station terms
        ArmD(STA, model, terms=np.full((ns, 2), 0.1),
             cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=_file(tmp_path, ns, delays=d)))
    with pytest.raises(ValueError):                                   # filter differs from the file's
        ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", matched_fc=4.5, gcal_file=_file(tmp_path, ns)))
    with pytest.raises(ValueError):                                   # 4.5 Hz file without its measured lag
        load_gcal(_file(tmp_path, ns, fc=4.5), ns)
    f45 = _file(tmp_path, ns, fc=4.5, lag=0.12, name="c45.json")
    with pytest.raises(ValueError):                                   # 4.5 Hz with the 2 Hz lag of the config
        ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", matched_fc=4.5, gcal_file=f45))
    with pytest.raises(ValueError):                                   # lag of the config differs from the file's
        ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", matched_fc=4.5, lag_s=0.2, gcal_file=f45))
    with pytest.raises(ValueError):                                   # 4.5 Hz on the straight operator, 2 Hz lag
        ArmD(STA, model, cfg=ArmDConfig(**CFG, matched_fc=4.5))
    bad = np.ones(6 * ns); bad[1] = 1.2                               # components of one (phase, station) differ
    with pytest.raises(ValueError):
        load_gcal(_file(tmp_path, ns, c4=bad, name="bad.json"), ns)
    with pytest.raises(ValueError):                                   # calibration not declared free of P1 targets
        load_gcal(_file(tmp_path, ns, clean=False), ns)
    with pytest.raises(ValueError):                                   # wrong number of stations
        load_gcal(_file(tmp_path, ns), ns + 1)
    with pytest.raises(ValueError):                                   # no file
        operators(arm.XN, STA, model, "gcal_c4t")


def test_kernel_2hz_is_legacy():
    assert kernel_for(2.0) is LEGACY and kernel_for(4.5).fc == 4.5
    x = np.random.default_rng([SEED, 4]).normal(size=(3, 3, 800))
    assert np.allclose(Kernel(fc=2.0).matched(x)[0], LEGACY.matched(x)[0], rtol=0, atol=1e-12)
    raw = np.random.default_rng([SEED, 5]).normal(size=(3, 3, 4000))
    assert np.array_equal(front_end(raw), front_end(raw, kernel_for(2.0)))


def _record(rng, STA, model, sources, cal, lags=(LAG, LAG), drop=None):
    """drop (station index, phase index): that arrival is left out of the data after the scaling, which is the same
    as with it (for the excluded-row test)."""
    ns, n = len(STA), int(DUR * FS)
    t = np.arange(n) / FS
    noise = rng.normal(size=(ns, 3, n))
    zsd = float(np.median(np.abs(front_end(noise))) / 0.6745)
    raw, prob = noise.copy(), np.zeros((ns, n, 2))
    for src, tau in sources:
        tt0 = travel_times(src[None], STA, model)[0]                       # (2, ns)
        on = tau + tt0 + cal["delays"].T
        g = (gcal_operator(src, STA, model, tt0, cal) @ rng.normal(size=6)).reshape(2, ns, 3)
        w = np.zeros((ns, 3, n))
        for b in range(2):
            for i in range(ns):
                w[i] += g[b, i][:, None] * ricker(t - on[b, i] - lags[b], 2.0)[None]
        w[:, 2] *= -1.0
        pk = np.linalg.norm(front_end(w), axis=1).max(-1)
        if drop is not None:
            i, b = drop
            dw = g[b, i][:, None] * ricker(t - on[b, i] - lags[b], 2.0)[None]
            dw[2] *= -1.0
            w = w.copy(); w[i] -= dw
        raw += w * SNR * zsd / np.median(np.sort(pk)[-max(3, ns // 2):])
        e = on + rng.normal(0, 0.02, on.shape)
        for b in range(2):
            for i in range(ns):
                prob[i, :, b] = np.maximum(prob[i, :, b], 0.9 * np.exp(-0.5 * ((t - e[b, i]) / 0.04) ** 2))
    return raw, prob


def _best(det, sources):
    out = np.full(len(sources), -np.inf)
    if len(det):
        lab = label_voronoi(det.s, det.xyz[:, :2], det.t, np.array([s[0][:2] for s in sources]),
                            np.array([s[1] for s in sources]), TOL_KM, TOL_S)
        for k, v in enumerate(lab):
            if v >= 0:
                out[v] = max(out[v], det.s[k])
    return out


def test_known_truth_positive_and_delays_matter(net, tmp_path):
    STA, model = net
    ns = len(STA)
    rng = np.random.default_rng([SEED, 6])
    c4 = np.repeat(rng.uniform(0.5, 1.8, 2 * ns), 3)
    c4 /= np.sqrt(np.mean(c4 ** 2))
    d = rng.uniform(-0.35, 0.35, (ns, 2))
    p3 = (1.0, 0.1, 0.2, 2.0)
    f_true = _file(tmp_path, ns, c4=c4, p3=p3, delays=d, name="true.json")
    f_nod = _file(tmp_path, ns, c4=c4, p3=p3, name="nodelay.json")
    src = [(np.array([rng.uniform(-8, 8), rng.uniform(-8, 8), rng.uniform(4, 12)]), tau) for tau in ORIGINS]
    raw, prob = _record(rng, STA, model, src, load_gcal(f_true, ns))
    best_true = _best(ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=f_true))
                      .run(raw, 0.0, prob, 1.0 / FS, 0.0), src)
    best_nod = _best(ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=f_nod))
                     .run(raw, 0.0, prob, 1.0 / FS, 0.0), src)
    assert np.isfinite(best_true).sum() >= 0.9 * len(src), best_true
    assert (best_nod < best_true).sum() >= 2, (best_true, best_nod)


def test_lag_per_phase(net, tmp_path):
    STA, model = net
    ns = len(STA)
    rng = np.random.default_rng([SEED, 7])
    f_id = _file(tmp_path, ns, name="id.json")
    src = [(np.array([rng.uniform(-8, 8), rng.uniform(-8, 8), rng.uniform(4, 12)]), tau) for tau in ORIGINS]
    base = dict(**CFG, operator="gcal_c4t", gcal_file=f_id)
    a0, a1 = ArmD(STA, model, cfg=ArmDConfig(**base)), ArmD(STA, model, cfg=ArmDConfig(**base, lag_ps=(0.25, 0.25)))
    assert np.array_equal(a0.lag, a1.lag) and a0.nt == a1.nt
    raw, prob = _record(rng, STA, model, src, load_gcal(f_id, ns))
    d0, d1 = a0.run(raw, 0.0, prob, 1.0 / FS, 0.0), a1.run(raw, 0.0, prob, 1.0 / FS, 0.0)
    assert np.array_equal(d0.s, d1.s) and np.array_equal(d0.t, d1.t)
    for bad in ((0.1,), (0.1, -0.1), (0.1, 2.5)):
        with pytest.raises(ValueError):
            ArmD(STA, model, cfg=ArmDConfig(**base, lag_ps=bad))
    f_lag = _file(tmp_path, ns, lag=0.25, name="lag.json")
    with pytest.raises(ValueError):
        ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=f_lag, lag_ps=(0.125, 0.19)))
    with pytest.raises(ValueError):                                   # 2 Hz lags with a 4.5 Hz filter
        ArmD(STA, model, cfg=ArmDConfig(**CFG, lag_ps=(0.125, 0.19), matched_fc=4.5))
    a2 = ArmD(STA, model, cfg=ArmDConfig(**base, lag_ps=(0.125, 0.19)))
    assert np.allclose(a2.lag[:, 0] * 0.0625, 0.125) and np.allclose(a2.lag[:, 1] * 0.0625, 0.19)
    rng = np.random.default_rng([SEED, 8])
    raw, prob = _record(rng, STA, model, src, load_gcal(f_id, ns), lags=(0.125, 0.19))
    best_ps = _best(a2.run(raw, 0.0, prob, 1.0 / FS, 0.0), src)
    best_25 = _best(a0.run(raw, 0.0, prob, 1.0 / FS, 0.0), src)
    assert np.isfinite(best_ps).sum() >= 0.9 * len(src), best_ps
    assert (best_25 < best_ps).sum() >= 2, (best_ps, best_25)


def test_excluded_rows_in_the_file(net, tmp_path):
    """p1_cal_card §16 (owner 2026-12-26: TOW2 S out): an excluded (station, phase) must carry gain 0 in the file, and
    its operator rows are then 0; a file without the field behaves as before (default equivalence)."""
    STA, model = net
    ns = len(STA)
    c4 = np.ones(6 * ns)
    c4[3 * ns + 3: 3 * ns + 6] = 0.0                                  # station S1, phase S
    f_ex = _file(tmp_path, ns, c4=c4, excluded=[["S1", "S"]], name="ex.json")
    cal = load_gcal(f_ex, ns)
    assert cal["excluded"] == [("S1", "S")]
    x = np.array([1.0, 2.0, 8.0])
    tt = travel_times(x[None], STA, model)[0]
    Gx = gcal_operator(x, STA, model, tt, cal)
    assert np.all(Gx[3 * ns + 3: 3 * ns + 6] == 0) and np.any(Gx[3 * ns: 3 * ns + 3] != 0)
    with pytest.raises(ValueError):                                   # excluded rows with a non-zero gain
        load_gcal(_file(tmp_path, ns, excluded=[["S1", "S"]], name="bad.json"), ns)
    with pytest.raises(ValueError):                                   # unknown station
        load_gcal(_file(tmp_path, ns, c4=c4, excluded=[["ZZ", "S"]], name="bad2.json"), ns)
    assert load_gcal(_file(tmp_path, ns, name="plain.json"), ns)["excluded"] == []


def test_excluded_row_counts_as_absent_without_penalty(net, tmp_path):
    """p1_cal_card §17.6 (review 12-26): with S1 S excluded (gain 0), a real S arrival at S1 in the data does not
    lower the scores: the same sources score at least as well as on the record without that arrival (same noise and
    draws), i.e. the excluded row is not read as a misfit. Control: with the full file the same arrival is modelled
    and the scores change accordingly."""
    STA, model = net
    ns = len(STA)
    rng0 = np.random.default_rng([SEED, 8])
    c4 = np.repeat(rng0.uniform(0.7, 1.4, 2 * ns), 3)
    c4 /= np.sqrt(np.mean(c4 ** 2))
    c4x = c4.copy(); c4x[3 * ns + 3: 3 * ns + 6] = 0.0                  # S1, phase S
    p3 = (1.0, 0.1, 0.2, 2.0)
    f_ex = _file(tmp_path, ns, c4=c4x, p3=p3, excluded=[["S1", "S"]], name="ex.json")
    f_full = _file(tmp_path, ns, c4=c4, p3=p3, name="full.json")
    src = [(np.array([rng0.uniform(-8, 8), rng0.uniform(-8, 8), rng0.uniform(4, 12)]), tau) for tau in ORIGINS]
    rec_with = _record(np.random.default_rng([SEED, 9]), STA, model, src, load_gcal(f_full, ns))
    rec_without = _record(np.random.default_rng([SEED, 9]), STA, model, src, load_gcal(f_full, ns), drop=(1, 1))
    arm = ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=f_ex))
    b_with = _best(arm.run(rec_with[0], 0.0, rec_with[1], 1.0 / FS, 0.0), src)
    b_without = _best(arm.run(rec_without[0], 0.0, rec_without[1], 1.0 / FS, 0.0), src)
    print("excluded row: with S1 S arrival", b_with, "without", b_without)
    assert np.isfinite(b_with).all() and np.isfinite(b_without).all(), (b_with, b_without)
    # no penalty: the unmodelled arrival never lowers a score (it can raise one: its energy is still in the data and
    # other rows can read it, measured +9 % to +93 % here; p1_cal_card §17.6)
    assert np.all(b_with >= 0.95 * b_without), (b_with, b_without)
    # control: with the full file (S1 S read), the same arrival changes the scores
    arm_f = ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=f_full))
    f_with = _best(arm_f.run(rec_with[0], 0.0, rec_with[1], 1.0 / FS, 0.0), src)
    f_without = _best(arm_f.run(rec_without[0], 0.0, rec_without[1], 1.0 / FS, 0.0), src)
    print("full file: with", f_with, "without", f_without)
    assert np.all(f_with > f_without), (f_with, f_without)


V4X = Path(__file__).resolve().parents[1] / "experiments/exploratory/GCAL/diag/s176/V4x.cal.json"


@pytest.fixture(scope="module")
def v4x():
    """p1_cal_card 17.10: the confirmed P1 calibration file V4x (11 stations, TOW2 S excluded, SRT S delay exempt),
    lag per network and phase as approved (P 0.125 s, S 0.19 s). Sources at |x| >= 4 km so that the mirrored
    geometry moves every one of them beyond the location tolerance."""
    d = json.loads(V4X.read_text())
    ns = len(d["stations"])
    rng = np.random.default_rng([SEED, 17])
    STA = np.c_[rng.uniform(-15, 15, (ns, 2)), np.zeros(ns)]
    model = pred_model("ridgecrest_2019")
    cal = load_gcal(str(V4X), ns)
    cfg = ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=str(V4X), lag_ps=(0.125, 0.19))
    src = [(np.array([sg * rng.uniform(4, 8), rng.uniform(-8, 8), rng.uniform(4, 12)]), tau)
           for sg, tau in zip((1, -1, 1), ORIGINS)]
    raw, prob = _record(rng, STA, model, src, cal, lags=(0.125, 0.19))
    best = _best(ArmD(STA, model, cfg=cfg).run(raw, 0.0, prob, 1.0 / FS, 0.0), src)
    return dict(STA=STA, model=model, cal=cal, cfg=cfg, src=src, raw=raw, prob=prob, best=best)


def test_v4x_positive_hits_the_sources(v4x):
    assert [list(e) for e in v4x["cal"]["excluded"]] == [["TOW2", "S"]]
    assert np.isfinite(v4x["best"]).sum() >= 0.9 * len(v4x["src"]), v4x["best"]


def test_v4x_negative_noise_only_picker_silent(v4x):
    noise = np.random.default_rng([SEED, 18]).normal(size=v4x["raw"].shape)
    det0 = ArmD(v4x["STA"], v4x["model"], cfg=v4x["cfg"]).run(noise, 0.0, np.zeros_like(v4x["prob"]), 1.0 / FS, 0.0)
    assert len(det0) == 0 or np.all(det0.s < np.min(v4x["best"])), (det0.s, v4x["best"])


def test_v4x_negative_a2_noise_with_the_picks_kept(v4x):
    """(a2) as test_p1_arm_d.py: the picks of the three sources kept, waveforms replaced by noise. The picker alone
    must not produce scores at the level of a true hit, and this negative can fail (the picker is not silent)."""
    noise = np.random.default_rng([SEED, 19]).normal(size=v4x["raw"].shape)
    det0 = ArmD(v4x["STA"], v4x["model"], cfg=v4x["cfg"]).run(noise, 0.0, v4x["prob"], 1.0 / FS, 0.0)
    print("V4x pick-only scores", np.sort(det0.s)[::-1][:5], "lowest true hit", np.min(v4x["best"]))
    assert len(det0) > 0, "with the picks kept the arm must still propose candidates, or the negative is empty"
    assert np.all(det0.s < np.min(v4x["best"])), (det0.s, v4x["best"])


def test_v4x_negative_b_mirrored_geometry_loses_the_sources(v4x):
    STA = v4x["STA"] * np.array([-1.0, 1.0, 1.0])
    best = _best(ArmD(STA, v4x["model"], cfg=v4x["cfg"]).run(v4x["raw"], 0.0, v4x["prob"], 1.0 / FS, 0.0),
                 v4x["src"])
    assert not np.isfinite(best).any(), best


def test_unconfirmed_lag_is_refused(tmp_path):
    """p1_cal_card §17.11 review: a file whose lag_s is a network median not yet confirmed (lag_confirmed false) is
    refused, and so is one with no flag at fc != 2 Hz; only lag_confirmed true loads."""
    ns = 3
    d = json.loads(Path(_file(tmp_path, ns, fc=4.5, lag=0.132)).read_text())
    bad = tmp_path / "bad.json"; bad.write_text(json.dumps(dict(d, lag_confirmed=False)))
    with pytest.raises(ValueError, match="lag_confirmed"):
        load_gcal(str(bad), ns)
    ok = tmp_path / "ok.json"; ok.write_text(json.dumps(dict(d, lag_confirmed=True)))
    assert load_gcal(str(ok), ns)["lag_s"] == 0.132
    with pytest.raises(ValueError, match="lag_confirmed"):      # no flag at fc != 2 Hz: refused (review 01-01)
        load_gcal(_file(tmp_path, ns, fc=4.5, lag=0.132, name="plain.json"), ns)
    with pytest.raises(ValueError, match="lag_confirmed"):
        load_gcal(str(Path(__file__).resolve().parents[1] / "experiments/exploratory/GCAL/diag/s45/V4x45i.cal.json"), 11)


def test_station_subset_of_the_file(net, tmp_path):
    """a record's subset takes the file's rows for its stations, in the record's order (P block then S block)"""
    STA, model = net
    nf = 6
    c4 = np.repeat(np.arange(1.0, 2 * nf + 1), 3)                     # distinct gain per (phase, station)
    d = np.arange(2.0 * nf).reshape(nf, 2) / 100
    f = _file(tmp_path, nf, c4=c4, delays=d)
    codes = ["S3", "S0", "S5"]
    cal = load_gcal(f, 3, codes)
    assert cal["stations"] == codes
    assert np.array_equal(cal["c4"], np.repeat([4.0, 1.0, 6.0, 10.0, 7.0, 12.0], 3))
    assert np.array_equal(cal["delays"], d[[3, 0, 5]])
    arm = ArmD(STA[[3, 0, 5]], model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=f), codes=codes)
    assert arm.G.shape[1] == 18
    full = ArmD(STA, model, cfg=ArmDConfig(**CFG, operator="gcal_c4t", gcal_file=f))
    assert np.array_equal(full.cal["c4"], c4)                          # no codes: the whole file, as before
    with pytest.raises(ValueError):                                   # a station the file does not hold
        load_gcal(f, 2, ["S0", "X9"])
    with pytest.raises(ValueError):                                   # a subset without its codes
        load_gcal(f, 3)
    ex = _file(tmp_path, nf, c4=np.where(np.arange(6 * nf) // 3 == nf + 4, 0.0, 1.0), excluded=[["S4", "S"]],
               name="ex.json")
    assert load_gcal(ex, 2, ["S4", "S1"])["excluded"] == [("S4", "S")]
    assert load_gcal(ex, 2, ["S2", "S1"])["excluded"] == []
