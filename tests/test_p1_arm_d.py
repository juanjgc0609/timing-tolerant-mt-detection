"""Arm D of P1 (ttmt.p1.arm_d), known-truth tests on generated records (rules 39 and 40; pre-P1 checklist B2).

Generator: stations in +-12 km at z 0, Hadley-Kanamori 1-D model (the Ridgecrest prediction model), isolated
double-couple-free random moment tensors at random positions (not on lattice nodes), P and S Ricker pulses of 2 Hz
centred at onset + 0.25 s (so the filtered peak lags the onset by the runner's lag_s), polarised by the straight-ray
operator, white Gaussian noise at 100 Hz, every source scaled to a median strong-block peak of SNR times the robust
sd of the noise through the same front end. Picker: Gaussian bumps (sd 0.04 s, height 0.9) at the true onsets with
an onset error N(0, 0.02 s).

Positive control: every isolated source is hit under LOC+T-V (ttmt.stats.label_voronoi, 5 km and 0.5 s) by a
detection of arm D, scored over all its detections (recall >= 0.9 of the sources).
Negative controls: (a) noise only, picker silent: no detection scores at or above the lowest score of a true hit of
the positive record; (a2) noise-only waveforms with the picks of the three sources kept: same criterion (the waveform
stage rejects pick-only evidence); (b) the positive record with the station coordinates mirrored (x -> -x) in the
runner: no hit among the sources whose mirror image is farther than TOL_KM from the source (|x| > TOL_KM / 2); the
others are excluded, since their mirror image is a correct location (the detector depends on the geometry, not only
on the picks). Criteria (a2) and (b) as recommended by the independent review of c927edd, declared before running.
Default configuration (ArmDConfig()): the positive criterion, with its runtime and windows at kmax reported.
Every test runs twice (draft P1 amendment 2, GCAL p1_cal_card §12): with the registered lag (records at 0.25 s, the
default config) and with the Ridgecrest lags (records with P at onset + 0.125 s and S at onset + 0.19 s, the config
with lag_ps=(0.125, 0.19)). The criteria are the same. A third world (P1 amendment 2 part C, cell D-ray) makes the
records with the 1-D ray operator and runs arm D with operator="ray" at the registered lag; and arm D with
operator="ray" in a homogeneous half-space gives the straight-ray detections.
"""
import numpy as np
import pytest

from ttmt.kernel import ricker
from dataclasses import replace

from ttmt.p1.arm_d import ArmD, ArmDConfig, front_end
from ttmt.radiation import radiation_operator
from ttmt.ray_operator import ray_operator
from ttmt.synth.media import LayeredModel
from ttmt.stats import TOL_KM, TOL_S, label_voronoi
from ttmt.synth.media import first_arrival
from ttmt.synth.realdata import pred_model

SEED = 20261206
FS = 100.0
DUR = 48.0
LAG = 0.25
SNR = 12.0
ORIGINS = (8.0, 20.0, 33.0)


def _network(rng, ns=6):
    return np.c_[rng.uniform(-12, 12, (ns, 2)), np.zeros(ns)]


def _onsets(src, STA, model):
    X = np.hypot(STA[:, 0] - src[0], STA[:, 1] - src[1])
    return np.stack([first_arrival(model, max(src[2], 0.5), X, ph)[0] for ph in ("P", "S")])   # (2, ns)


GEN = {"straight": lambda src, STA, model: radiation_operator(src, STA),
       "ray": lambda src, STA, model: ray_operator(src, STA, model)}          # the record's true operator


def _record(rng, STA, model, sources, waves=True, lags=(LAG, LAG), op="straight"):
    """raw (ns, 3, n), picker prob (ns, n, 2), noise robust sd through the front end; waves False keeps the picks of
    the sources and leaves their waveforms out (the random draws are the same)."""
    ns, n = len(STA), int(DUR * FS)
    t = np.arange(n) / FS
    noise = rng.normal(size=(ns, 3, n))
    zsd = float(np.median(np.abs(front_end(noise))) / 0.6745)
    raw = noise.copy()
    prob = np.zeros((ns, n, 2))
    for src, tau in sources:
        on = tau + _onsets(src, STA, model)
        g = (GEN[op](src, STA, model) @ rng.normal(size=6)).reshape(2, ns, 3)
        w = np.zeros((ns, 3, n))
        for b in range(2):
            for i in range(ns):
                w[i] += g[b, i][:, None] * ricker(t - on[b, i] - lags[b], 2.0)[None]
        w[:, 2] *= -1.0                                                     # Z up in the raw data, the front end flips it
        pk = np.linalg.norm(front_end(w), axis=1).max(-1)
        raw += waves * w * SNR * zsd / np.median(np.sort(pk)[-max(3, ns // 2):])
        e = on + rng.normal(0, 0.02, on.shape)
        for b in range(2):
            for i in range(ns):
                prob[i, :, b] = np.maximum(prob[i, :, b], 0.9 * np.exp(-0.5 * ((t - e[b, i]) / 0.04) ** 2))
    return raw, prob


def _sources(rng):
    return [(np.array([rng.uniform(-8, 8), rng.uniform(-8, 8), rng.uniform(4, 12)]), tau) for tau in ORIGINS]


def _hits(det, sources):
    if len(det) == 0:
        return np.array([], int), set()
    lab = label_voronoi(det.s, det.xyz[:, :2], det.t, np.array([s[0][:2] for s in sources]),
                        np.array([s[1] for s in sources]), TOL_KM, TOL_S)
    return lab, {int(v) for v in lab if v >= 0}


CFG = ArmDConfig(depths_km=(4.0, 8.0, 12.0), node_step_km=3.0, kmax=4)


@pytest.fixture(scope="module", params=[("straight", ()), ("straight", (0.125, 0.19)), ("ray", ())],
                ids=["lag0.25", "lag_ridgecrest", "ray_lag0.25"])
def world(request):
    op, lag_ps = request.param                 # "ray": records made by the 1-D ray operator, arm D with operator="ray"
    lags = lag_ps or (LAG, LAG)
    cfg = replace(CFG, lag_ps=lag_ps, operator=op)
    rng = np.random.default_rng(SEED)
    STA = _network(rng)
    model = pred_model("ridgecrest_2019")
    src = _sources(rng)
    raw, prob = _record(rng, STA, model, src, lags=lags, op=op)
    arm = ArmD(STA, model, cfg=cfg)
    det = arm.run(raw, 0.0, prob, 1.0 / FS, 0.0)
    return dict(rng=rng, STA=STA, model=model, src=src, raw=raw, prob=prob, det=det, cfg=cfg, lags=lags, op=op)


def test_positive_isolated_sources_are_hit(world):
    lab, hit = _hits(world["det"], world["src"])
    assert len(hit) >= 0.9 * len(world["src"]), (sorted(hit), world["det"].t, world["det"].xyz)


def test_negative_noise_only_scores_below_true_hits(world):
    lab, hit = _hits(world["det"], world["src"])
    s_true = world["det"].s[lab >= 0]
    rng = np.random.default_rng([SEED, 1])
    raw, prob = _record(rng, world["STA"], world["model"], [], lags=world["lags"], op=world["op"])
    det0 = ArmD(world["STA"], world["model"], cfg=world["cfg"]).run(raw, 0.0, prob, 1.0 / FS, 0.0)
    assert len(s_true) and np.all(det0.s < s_true.min()), (det0.s, s_true)


def test_negative_wrong_geometry_loses_the_sources(world):
    STA = world["STA"] * np.array([-1.0, 1.0, 1.0])
    det = ArmD(STA, world["model"], cfg=world["cfg"]).run(world["raw"], 0.0, world["prob"], 1.0 / FS, 0.0)
    _lab, hit = _hits(det, world["src"])
    far = {j for j, (s, _tau) in enumerate(world["src"]) if abs(s[0]) > TOL_KM / 2}
    assert far and not (hit & far), (sorted(hit), sorted(far))


def test_negative_picks_without_waveforms_score_below_true_hits(world):
    lab, hit = _hits(world["det"], world["src"])
    s_true = world["det"].s[lab >= 0]
    raw, prob = _record(np.random.default_rng([SEED, 2]), world["STA"], world["model"], world["src"], waves=False,
                        lags=world["lags"], op=world["op"])
    det0 = ArmD(world["STA"], world["model"], cfg=world["cfg"]).run(raw, 0.0, prob, 1.0 / FS, 0.0)
    print("pick-only scores", np.sort(det0.s)[::-1][:5], "lowest true hit", s_true.min())
    assert len(s_true) and np.all(det0.s < s_true.min()), (det0.s, s_true)


def test_default_configuration_hits_the_sources(world):
    import time
    t = time.time()
    det = ArmD(world["STA"], world["model"], cfg=ArmDConfig(lag_ps=world["cfg"].lag_ps,
                                                           operator=world["cfg"].operator)).run(world["raw"], 0.0, world["prob"], 1.0 / FS, 0.0)
    _lab, hit = _hits(det, world["src"])
    print(f"default config: {time.time() - t:.0f} s, {len(det)} detections, hits {sorted(hit)}, "
          f"windows at kmax {det.meta['windows_at_kmax']} of {len(det.meta['atoms_per_window'])}")
    assert len(hit) >= 0.9 * len(world["src"]), (sorted(hit), det.t, det.xyz)


def test_detections_fall_in_the_record_and_once_per_window(world):
    det = world["det"]
    assert np.all((det.t >= 0.0) & (det.t < DUR))
    assert det.meta["method"] == "arm_d" and len(det.meta["atoms"]) == len(det)
    ws = det.meta["window_scores"]
    assert [len(w) for w in ws] == det.meta["atoms_per_window"]
    assert set(np.round(det.s, 9)) <= {round(v, 9) for w in ws for v in w}


def test_tuning_record_adapter_reads_the_subset_and_matches_the_direct_run(world, tmp_path):
    """the adapter keeps the record's station subset, reads the probabilities by code and gives the same detections
    as the direct run (fake reader over the generated record, two extra stations that the subset leaves out)."""
    import types

    from ttmt.associate import pickers
    STA, ns = world["STA"], len(world["STA"])
    extra = np.zeros((2, 3, world["raw"].shape[-1]))
    raw = np.concatenate([world["raw"], extra])
    codes = [f"S{i}" for i in range(ns + 2)]
    prob = np.concatenate([world["prob"], np.zeros((2,) + world["prob"].shape[1:])]).astype(np.float32)
    pickers.save_probabilities(str(tmp_path / "p.npz"), prob[::-1], 1.0 / FS, 0.0, codes[::-1], "PhaseNet", "original")
    sub = list(range(ns))
    rec = {"name": "lab__k6", "set_id": "fake", "label": "lab", "k": ns, "dataset": "ridgecrest_2019",
           "stations": {"code": codes, "xyz": np.concatenate([STA, np.zeros((2, 3))]).tolist()},
           "subsets": [sub, sub], "prob": {"original": "p.npz"}}
    reader = types.SimpleNamespace(set_id="fake", partition="tune", data=lambda lab: raw,
                                   truth=lambda lab: types.SimpleNamespace(t0=0.0, t1=DUR))
    from ttmt.p1.arm_d import run_tuning_record
    det, _arm = run_tuning_record(rec, str(tmp_path), reader, cfg=world["cfg"])
    assert np.allclose(det.t, world["det"].t) and np.allclose(det.s, world["det"].s)
    assert det.meta["record"] == "lab__k6"
    with pytest.raises(ValueError):
        run_tuning_record(dict(rec, set_id="other"), str(tmp_path), reader, cfg=world["cfg"])


def test_ray_equals_straight_in_a_homogeneous_medium():
    """arm D with operator="ray" in a homogeneous half-space gives the same detections as the straight ray (the
    two operators coincide there, test_ray_operator)."""
    rng = np.random.default_rng([SEED, 3])
    STA = _network(rng)
    m = LayeredModel(thickness=(), vp=(6.0,), vs=(6.0 / 1.73,), rho=(2.7,))
    src = _sources(rng)
    raw, prob = _record(rng, STA, m, src)
    d0 = ArmD(STA, m, cfg=CFG).run(raw, 0.0, prob, 1.0 / FS, 0.0)
    d1 = ArmD(STA, m, cfg=replace(CFG, operator="ray")).run(raw, 0.0, prob, 1.0 / FS, 0.0)
    # the operators agree to 1e-15; the iterative fit carries that to ~1e-5 relative in the scores (measured 8.7e-6)
    assert len(d0) == len(d1) and np.allclose(d0.t, d1.t) and np.allclose(d0.s, d1.s, rtol=1e-4, atol=0.0)
    assert np.allclose(d0.xyz, d1.xyz)
