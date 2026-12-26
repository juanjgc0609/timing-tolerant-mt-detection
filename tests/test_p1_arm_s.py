"""Arm S of P1 (ttmt.p1.arm_s), known-truth tests on generated records (rules 39 and 40; pre-P1 checklist B3).
Generator, picker and hit rule of tests/test_p1_arm_d.py. Seed and criteria declared before the first run.

Positive: three close pairs (3 km apart, same depth, dtau 0.5 s), each given to arm S as ONE merged comparator
detection at the pair's midpoint (epicentre and origin); the merged detections hit no source under LOC+T-V, arm S
hits at least 4 of the 6 sources.
Negative (a): three isolated sources, each given as a comparator detection at the truth: no detection is split.
Negative (b), control 2 of the P1 card: with the test off, arm S returns the comparator's detections bit for bit.
Negative (c), review of 9ff1e73: with the test ON and thr = +inf (the whole path runs, no split can pass), arm S
returns the comparator's detections bit for bit, on the merged-pair record of the positive test.
"""
import numpy as np
import pytest

from test_p1_arm_d import CFG, FS, ORIGINS, _hits, _network, _record
from ttmt.atlas.schema import Detections
from ttmt.p1.arm_d import ArmD
from ttmt.p1.arm_s import ArmS, ArmSConfig
from ttmt.synth.realdata import pred_model

SEED = 20261207


def _pairs(rng, dtau=0.5, sep=3.0):
    out = []
    for tau in ORIGINS:
        x1 = np.array([rng.uniform(-6, 6), rng.uniform(-6, 6), rng.uniform(4, 12)])
        ang = rng.uniform(0, 2 * np.pi)
        out += [(x1, tau), (x1 + sep * np.array([np.cos(ang), np.sin(ang), 0.0]), tau + dtau)]
    return out


def _det(points):
    return Detections(np.array([p[1] for p in points]), np.array([p[0] for p in points]),
                      np.arange(len(points), 0, -1, dtype=float), {"method": "comparator"})


@pytest.fixture(scope="module")
def world():
    rng = np.random.default_rng(SEED)
    STA = _network(rng)
    model = pred_model("ridgecrest_2019")
    return dict(rng=rng, STA=STA, model=model, arm=ArmD(STA, model, cfg=CFG))


def test_positive_merged_pairs_are_split(world):
    src = _pairs(world["rng"])
    raw, prob = _record(world["rng"], world["STA"], world["model"], src)
    det = _det([((src[2 * k][0] + src[2 * k + 1][0]) / 2, (src[2 * k][1] + src[2 * k + 1][1]) / 2) for k in range(3)])
    out = ArmS(world["arm"]).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    _l0, hit0 = _hits(det, src)
    _l, hit = _hits(out, src)
    print("gains", [m["gain"] for m in out.meta["tests"]], "hits", sorted(hit))
    assert not hit0 and len(hit) >= 4, (sorted(hit0), sorted(hit), out.t, out.xyz)


def test_negative_isolated_sources_are_not_split(world):
    rng = np.random.default_rng([SEED, 1])
    src = [(np.array([rng.uniform(-8, 8), rng.uniform(-8, 8), rng.uniform(4, 12)]), tau) for tau in ORIGINS]
    raw, prob = _record(rng, world["STA"], world["model"], src)
    det = _det(src)
    out = ArmS(world["arm"]).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    assert not any(m["split"] for m in out.meta["tests"]), out.meta["tests"]
    assert np.array_equal(out.t, det.t) and np.array_equal(out.xyz, det.xyz) and np.array_equal(out.s, det.s)


def test_off_returns_the_comparator_bit_for_bit(world):
    rng = np.random.default_rng([SEED, 2])
    src = _pairs(rng)
    raw, prob = _record(rng, world["STA"], world["model"], src)
    det = _det(src[::2])
    out = ArmS(world["arm"], ArmSConfig(test=False)).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    assert np.array_equal(out.t, det.t) and np.array_equal(out.xyz, det.xyz) and np.array_equal(out.s, det.s)
    assert out.meta["tests"] == []


def test_on_with_infinite_threshold_returns_the_comparator_bit_for_bit(world):
    rng = np.random.default_rng([SEED, 3])
    src = _pairs(rng)
    raw, prob = _record(rng, world["STA"], world["model"], src)
    det = _det([((src[2 * k][0] + src[2 * k + 1][0]) / 2, (src[2 * k][1] + src[2 * k + 1][1]) / 2) for k in range(3)])
    out = ArmS(world["arm"], ArmSConfig(thr=np.inf)).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    assert len(out.meta["tests"]) == 3 and all(m["gain"] is not None and not m["split"] for m in out.meta["tests"])
    assert np.array_equal(out.t, det.t) and np.array_equal(out.xyz, det.xyz) and np.array_equal(out.s, det.s)
