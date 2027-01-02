"""LIMITS runners (experiments/exploratory/LIMITS/run_e1p.py, run_e2.py): arm D scan span, operating point and the
rule-26 gate, with known answers (review of e8d0eb0)."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "experiments" / "exploratory" / "LIMITS"
sys.path.insert(0, str(HERE))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


E = _load("run_e1p")
E2 = _load("run_e2")
from ttmt.atlas.schema import Detections  # noqa: E402


def test_scan_span_matches_hours():
    # arm D emits origins in [0, SCAN_HI); with uniform false detections over [0, 24) s the old code kept 24 s of
    # origins but counted 12 s of hours (rate x2). restrict_scan must keep exactly SCAN s.
    t = np.arange(0.0, 24.0, 0.01)
    d = E.restrict_scan(Detections(t, np.zeros((t.size, 3)), np.ones(t.size)))
    span = d.t.max() - d.t.min() + 0.01
    assert E.SCAN_HI - E.SCAN_LO == E.SCAN
    assert abs(span - E.SCAN) < 1e-6
    assert d.t.min() >= E.SCAN_LO and d.t.max() < E.SCAN_HI
    # the event origin (SL_PRE) is inside the kept span with the matching tolerance on both sides
    assert E.SCAN_LO <= E.SL_PRE - 2 and E.SL_PRE + 2 < E.SCAN_HI


def test_operating_point_known_threshold():
    # 300 slices x 12 s = 1 h -> at 30/h at most 30 false; scores 1..100 -> threshold 71 (71..100 = 30 detections)
    th, hours = E.noise_threshold(list(np.arange(1.0, 101.0)), 300)
    assert hours == pytest.approx(1.0)
    assert th == 71.0
    t_true = E.SL_PRE
    pos = Detections([t_true], [[0, 0, 5]], [80.0])    # above threshold, right time: hit
    neg = Detections([t_true], [[0, 0, 5]], [70.0])    # below threshold: no hit
    late = Detections([t_true + 5.0], [[0, 0, 5]], [99.0])  # right score, wrong time: no hit
    hit = lambda d: bool(np.any((d.s >= th) & (np.abs(d.t - t_true) <= 2.0)))  # noqa: E731
    assert hit(pos) and not hit(neg) and not hit(late)


def test_empty_noise_needs_audit():
    with pytest.raises(SystemExit):
        E.noise_threshold([], 300)
    th, _ = E.noise_threshold([], 300, accept_empty=True)
    assert th == -np.inf


def test_rule26_gate(tmp_path, monkeypatch):
    out = tmp_path / "e2.json"
    m = "phasenet+gamma"
    monkeypatch.setattr(E2, "head_commit", lambda: "abc")
    with pytest.raises(SystemExit):
        E2.check_gate(out, m)                                          # no file
    json.dump(dict(method=m, diff=2e-6, commit="abc"), open(E2.gate_path(out, m), "w"))
    with pytest.raises(SystemExit):
        E2.check_gate(out, m)                                          # fails the tolerance
    json.dump(dict(method=m, diff=0.0, commit="old"), open(E2.gate_path(out, m), "w"))
    with pytest.raises(SystemExit):
        E2.check_gate(out, m)                                          # another commit
    json.dump(dict(method=m, diff=0.0, commit="abc"), open(E2.gate_path(out, m), "w"))
    assert E2.check_gate(out, m)["diff"] == 0.0                        # passes
