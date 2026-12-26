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
"""
import json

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
          lag=None):
    d = {"lag_s": lag} if lag is not None else {}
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


def _record(rng, STA, model, sources, cal):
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
                w[i] += g[b, i][:, None] * ricker(t - on[b, i] - LAG, 2.0)[None]
        w[:, 2] *= -1.0
        pk = np.linalg.norm(front_end(w), axis=1).max(-1)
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
