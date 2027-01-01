"""DRAFT dead-station guard of arm D (p1_cal_card §17.17; not adopted, off by default). Known-truth records of
tests/test_p1_arm_d.py:
- frozen path: with no dead sample, guard on and off give identical detections and the default meta is unchanged;
  with a dead station and the guard off, arm D still raises (the frozen behaviour, documented);
- positive: one station all zeros, guard on: 3/3 sources hit, the station is dropped;
- partial gap: a 10 s hole (station kept, hole left out of the noise fit) and a station live on 40 % (dropped): 3/3;
- negative: noise only, no picks, one dead station: no detection."""
from dataclasses import replace

import numpy as np
import pytest

import test_p1_arm_d as T
from ttmt.p1.arm_d import ArmD

GUARD = replace(T.CFG, dead_guard=True)


@pytest.fixture(scope="module")
def world():
    rng = np.random.default_rng([T.SEED, 7])
    STA = T._network(rng)
    model = T.pred_model("ridgecrest_2019")
    src = T._sources(rng)
    raw, prob = T._record(rng, STA, model, src)
    noise, prob0 = T._record(rng, STA, model, src, waves=False)
    return dict(STA=STA, model=model, src=src, raw=raw, prob=prob, noise=noise,
                arm_off=ArmD(STA, model, cfg=T.CFG), arm_on=ArmD(STA, model, cfg=GUARD))


def _run(arm, raw, prob):
    return arm.run(raw, 0.0, prob, 1.0 / T.FS, 0.0)


def test_frozen_path_identical(world):
    a = _run(world["arm_off"], world["raw"], world["prob"])
    b = _run(world["arm_on"], world["raw"], world["prob"])
    assert np.array_equal(a.t, b.t) and np.array_equal(a.xyz, b.xyz) and np.array_equal(a.s, b.s)
    assert "dead_guard" not in a.meta and "dead_guard" not in a.meta["config"]
    raw = world["raw"].copy(); raw[0] = 0.0
    with pytest.raises(Exception):
        _run(world["arm_off"], raw, world["prob"])


def test_dead_station_positive(world):
    raw = world["raw"].copy(); raw[0] = 0.0
    prob = world["prob"].copy(); prob[0] = 0.0
    det = _run(world["arm_on"], raw, prob)
    assert det.meta["dead_guard"]["dropped"] == [0]
    assert len(T._hits(det, world["src"])[1]) == 3


def test_partial_gap(world):
    raw = world["raw"].copy(); prob = world["prob"].copy()
    raw[1, :, 500:1500] = 0.0                                  # 10 s hole: kept
    raw[2, :, : int(0.6 * raw.shape[-1])] = np.nan             # live on 40 %: dropped
    prob[2, : int(0.6 * raw.shape[-1])] = 0.0
    det = _run(world["arm_on"], raw, prob)
    assert det.meta["dead_guard"]["dropped"] == [2]
    assert 0.75 < det.meta["dead_guard"]["live_fraction"][1] < 0.85
    assert len(T._hits(det, world["src"])[1]) == 3


def test_dead_station_noise_only(world):
    raw = world["noise"].copy(); raw[0] = 0.0
    det = _run(world["arm_on"], raw, np.zeros_like(world["prob"]))
    assert len(det) == 0


def test_hole_edges_negative(world):
    """review 1: a kept station with a hole and a DC offset plus slow drift: no detection from the hole's edges."""
    raw = world["noise"].copy(); n = raw.shape[-1]
    raw[1] += 50.0 + 20.0 * np.sin(2 * np.pi * 0.05 * np.arange(n) / T.FS)[None]
    raw[1, :, 1200:2200] = 0.0
    det = _run(world["arm_on"], raw, np.zeros_like(world["prob"]))
    assert det.meta["dead_guard"]["dropped"] == [] and len(det) == 0


def test_single_dead_component(world):
    """review 2: one component all zeros marks the station dead (no singular covariance, no inf); positive 3/3."""
    raw = world["raw"].copy(); raw[3, 1] = 0.0
    prob = world["prob"].copy(); prob[3] = 0.0
    det = _run(world["arm_on"], raw, prob)
    assert det.meta["dead_guard"]["dropped"] == [3]
    assert np.all(np.isfinite(det.s)) and len(T._hits(det, world["src"])[1]) == 3


def test_all_dropped(world):
    """review 3: every station dead: no detection, no NaN."""
    det = _run(world["arm_on"], np.zeros_like(world["raw"]), np.zeros_like(world["prob"]))
    assert len(det) == 0 and len(det.meta["dead_guard"]["dropped"]) == len(world["STA"])
