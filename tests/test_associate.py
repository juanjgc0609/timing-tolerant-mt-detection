"""Unit tests of the comparator package (ttmt.associate): the shared random search, the append-only ledger, the
tuning objective under LOC+T-V, the picker peak extraction, the 1-D model handed to every program, and (when the
programs are installed) the GaMMA, PyOcto and REAL wrappers on a toy network."""
import json
import os
from pathlib import Path

import numpy as np
import pytest

from ttmt import traveltime as TT
from ttmt.associate import ledger as L
from ttmt.associate import pickers as PK
from ttmt.associate import provenance as PV
from ttmt.associate import space as SP
from ttmt.associate import tune as TU
from ttmt.associate.base import Frame
from ttmt.associate.velocity import Velocity1D
from ttmt.atlas.schema import Detections, Picks, Stations, Truth

V = Velocity1D.hadley_kanamori()


def ring(n=8, r=20.0):
    a = np.arange(n) * 2 * np.pi / n
    return np.c_[r * np.cos(a), r * np.sin(a), np.zeros(n)]


def toy_truth(rng, n_pairs=15, n_iso=15, sep=0.3, span=1200.0, sta=None):
    """pairs at origin separation sep (1 km apart) and isolated events at least 6 s from any other event."""
    sta = ring() if sta is None else sta
    t1 = 20 + np.arange(n_pairs) * (span - 60) / (2 * max(n_pairs, 1))
    start = (t1[-1] + 30) if n_pairs else 20.0
    ti = start + np.arange(n_iso) * (span - 40 - start) / max(n_iso, 1)
    t = np.r_[t1, t1 + sep, ti]
    xy = rng.uniform(-8, 8, (len(t), 2))
    xy[n_pairs:2 * n_pairs] = xy[:n_pairs] + [1.0, 0.0]
    xyz = np.c_[xy, np.full(len(t), 8.0)]
    arr = np.stack([np.stack([t[e] + V.times(xyz[e], sta)[p] for p in (0, 1)], -1) for e in range(len(t))])
    m = len(t)
    pair = np.r_[np.arange(n_pairs), np.arange(n_pairs), -np.ones(n_iso, int)]
    return Truth(np.arange(m), t, xyz, np.full(m, 1.5), arr, np.full((m, len(sta)), 10.0), 0.0, span, pair=pair)


def toy_record(truth, name="toy", n_blocks=4, data=None):
    n = truth.arr_t.shape[1]
    return TU.TuningRecord(name, truth, 8, [np.arange(n)] * truth.n_events, (0.0, 0.0),
                           np.linspace(truth.t0, truth.t1, n_blocks + 1), "tune", data=data)


def toy_picks(truth, rng, sd=0.02, drop_second=False):
    st, ph, tt = [], [], []
    for e in range(truth.n_events):
        for i in range(truth.arr_t.shape[1]):
            for p in (0, 1):
                st.append(i), ph.append(p), tt.append(truth.arr_t[e, i, p] + rng.normal(0, sd))
    o = np.argsort(tt)
    return Picks(np.array(st)[o], np.array(ph)[o], np.array(tt)[o], np.full(len(tt), 0.9))


# ------------------------------------------------------------------------------------------------- search
def test_seeds_and_draws_are_fixed_and_shared():
    assert len(SP.SEEDS) == SP.N_TRIALS == 60 and len(set(SP.SEEDS)) == 60
    a, b = SP.trials("phasenet+gamma"), SP.trials("phasenet+gamma")
    assert a == b
    sp = SP.space_of("phasenet+gamma")
    assert set(sp) == set(SP.PHASENET) | set(SP.GAMMA)
    for _i, _s, cfg in a:
        SP.check(sp, cfg)
    # the same seed list for every method: the picker draws of two pipelines with the same picker coincide in name
    # order only through the seed, and the trial seeds are identical
    assert [s for _i, s, _c in SP.trials("eqnet")] == [s for _i, s, _c in a]
    with pytest.raises(ValueError):
        SP.check(sp, dict(a[0][2], as_min_picks=9))
    with pytest.raises(ValueError):
        SP.check(sp, {k: v for k, v in a[0][2].items() if k != "pk_threshold"})


def test_gamma_amendment3_pins_bgmm_and_keeps_the_registered_draws():
    # E63: trial i of amendment 3 is trial i of registration 1 with as_method = BGMM; the registered ledger rows are
    # redrawn from the registration-1 space
    reg, a3 = SP.trials("phasenet+gamma", reg1=True), SP.trials("phasenet+gamma", a3=True)
    assert sum(c["as_method"] == "GMM" for _i, _s, c in reg) == 37
    assert {c["as_method"] for _i, _s, c in a3} == {"BGMM"}
    for (i, s, r), (j, t, c) in zip(reg, a3):
        assert (i, s) == (j, t) and {**r, "as_method": "BGMM"} == c
        SP.check(SP.space_of("phasenet+gamma", a3=True), c)
    with pytest.raises(ValueError):
        SP.check(SP.space_of("phasenet+gamma", a3=True), dict(a3[0][2], as_method="GMM"))
    rows = [r for r in L.read(L.LEDGER) if r["method"] == "phasenet+gamma"]
    assert len(rows) == 60 and all(json.loads(r["params"]) == reg[int(r["trial"])][2] for r in rows)


def test_gamma_amendment4_tunes_dbscan(tmp_path):
    from ttmt.associate import gamma_assoc as G
    tr = SP.trials("phasenet+gamma")
    assert {"as_dbscan_eps", "as_dbscan_min_samples"} <= set(tr[0][2]) and len(SP.GAMMA) == 5
    assert len([k for k in SP.GAMMA if k != "as_method"]) == len(SP.PYOCTO) == 4     # same number tuned
    assert {c["as_method"] for _i, _s, c in tr} == {"BGMM"}
    e = np.array([c["as_dbscan_eps"] for _i, _s, c in tr]); m = np.array([c["as_dbscan_min_samples"] for _i, _s, c in tr])
    assert e.min() >= 3.0 and e.max() <= 20.0 and m.min() >= 3 and m.max() <= 20
    c = G.config_for(_frame(tmp_path), dict(tr[0][2]))
    assert c["dbscan_eps"] == tr[0][2]["as_dbscan_eps"] and c["dbscan_min_samples"] == tr[0][2]["as_dbscan_min_samples"]
    c0 = G.config_for(_frame(tmp_path), dict(as_min_picks=5, as_max_sigma11=1.0, as_method="BGMM"))
    assert (c0["dbscan_eps"], c0["dbscan_min_samples"]) == (10.0, 3)                  # fixed values without them


def test_gamma_runs_and_freezes_only_in_the_a4_ledger(tmp_path):
    # without --ledger tuning_ledger_a4.csv a run would skip the 60 registered rows (or mix the stopped amendment-3
    # rows) silently and a freeze would label another space's best as amendment 4
    for led in (L.LEDGER, L.LEDGER_A3, tmp_path / "other.csv"):
        with pytest.raises(ValueError, match="amendment 4"):
            TU.run("phasenet+gamma", lambda c, r: None, [object()], ledger=led, log=lambda *_: None)
        with pytest.raises(ValueError, match="amendment 4"):
            L.freeze("phasenet+gamma", tmp_path / "f.json", led)
    L.require_a4("phasenet+gamma", L.LEDGER_A4, "run")
    L.require_a4("phasenet+pyocto", L.LEDGER, "run")


def test_trials_with_station_terms_use_only_the_a6_ledger(tmp_path, monkeypatch):
    # ATLAS-0 amendment 6: a trial with terms must not land in a registered ledger, nor one without in the new one
    for m in ("phasenet+pyocto", "phasenet+gamma"):
        for led in (L.LEDGER, L.LEDGER_A4, tmp_path / "other.csv"):
            with pytest.raises(ValueError, match="station terms"):
                TU.run(m, lambda c, r: None, [object()], ledger=led, log=lambda *_: None, terms=True)
        with pytest.raises(ValueError, match="station terms"):
            TU.run(m, lambda c, r: None, [object()], ledger=L.LEDGER_A6, log=lambda *_: None)
        L.require_ledger(m, L.LEDGER_A6, "run", True)
        L.require_ledger(m, L.LEDGER_A6, "freeze")                       # freeze reads the mode from the path
    L.require_ledger("phasenet+pyocto", L.LEDGER, "run", False)
    with pytest.raises(ValueError, match="amendment 4"):
        L.require_ledger("phasenet+gamma", L.LEDGER, "run", False)
    # a comparator of amendment 5 (HARPA) takes terms only once its search without terms is complete in LEDGER_A5
    monkeypatch.setattr(L, "LEDGER_A5", tmp_path / "a5.csv")
    with pytest.raises(ValueError, match="without terms"):
        L.require_ledger("phasenet+harpa", L.LEDGER_A6, "run", True)
    monkeypatch.setattr(L, "done", lambda m, path=None: set(range(60)))
    (tmp_path / "a5.csv").write_text("")
    L.require_ledger("phasenet+harpa", L.LEDGER_A6, "run", True)


def test_pipeline_subtracts_station_terms_from_the_picks(monkeypatch):
    from ttmt.associate import pipeline as PL2
    from ttmt.atlas.schema import Picks
    seen = {}

    class Fake:
        @staticmethod
        def associate(frame, picks, a):
            seen["t"] = picks.t.copy()
            return None, picks

    class Frame:
        codes = ["A", "B"]

    pk = Picks(np.array([0, 1, 1]), np.array([0, 0, 1]), np.array([10.0, 11.0, 12.0]), np.ones(3))
    monkeypatch.setattr(PL2.pickers, "load_probabilities", lambda path, codes: (None, 0.01, 0.0, {}))
    monkeypatch.setattr(PL2.pickers, "picks_from_probabilities", lambda *a: pk)
    monkeypatch.setattr(PL2, "associator", lambda name: Fake)
    cfg = {"pk_threshold": 0.1, "pk_peak_distance": 0.5, "as_min_picks": 6}
    PL2.run_pipeline("phasenet+pyocto", cfg, Frame(), "x")
    assert np.array_equal(seen["t"], [10.0, 11.0, 12.0])
    PL2.run_pipeline("phasenet+pyocto", cfg, Frame(), "x", terms=np.array([[0.1, 0.0], [0.2, -0.3]]))
    assert np.allclose(seen["t"], [9.9, 10.8, 12.3])


def test_gamma_eikonal_zmax_deepens_only_the_travel_time_grid(tmp_path):
    from ttmt.associate import gamma_assoc as G
    cfg = dict(as_min_picks=5, as_max_sigma11=1.0, as_method="BGMM")
    c0 = G.config_for(_frame(tmp_path), cfg)
    assert c0["eikonal"]["zlim"] == [0.0, 20.0] and "eikonal_zmax" not in c0         # registered default
    c1 = G.config_for(_frame(tmp_path, gamma={"eikonal_zmax": 60.0}), cfg)
    assert c1["eikonal"]["zlim"] == [0.0, 60.0] and c1["z(km)"] == c0["z(km)"] and c1["bfgs_bounds"] == c0["bfgs_bounds"]
    assert max(c1["eikonal"]["vel"]["z"]) > max(c0["eikonal"]["vel"]["z"])


def test_gamma_wrapper_refuses_gmm(tmp_path):
    from ttmt.associate import gamma_assoc as G
    with pytest.raises(ValueError, match="E63"):
        G.associate(None, None, dict(as_min_picks=5, as_max_sigma11=1.0, as_method="GMM"))


def test_gamma_80394dd_gmm_still_broken(tmp_path):
    # documents E63 on the pinned GaMMA: if this starts to pass the call, the pin changed and amendment 3 is revisited
    pytest.importorskip("gamma")
    import pandas as pd
    from gamma.utils import association

    from ttmt.associate import gamma_assoc as G
    rng = np.random.default_rng(3)
    pk = toy_picks(toy_truth(rng, n_pairs=0, n_iso=4, span=100.0), rng)
    fr = _frame(tmp_path)
    df = pd.DataFrame({"id": [fr.codes[i] for i in pk.sta], "type": ["p" if p == 0 else "s" for p in pk.phase],
                       "timestamp": pd.to_datetime(pk.t + 1.6e9, unit="s"), "prob": pk.p, "amp": 1.0})
    st = pd.DataFrame({"id": fr.codes, "x(km)": fr.stations.xyz[:, 0], "y(km)": fr.stations.xyz[:, 1],
                       "z(km)": fr.stations.xyz[:, 2]})
    c = G.config_for(fr, dict(as_min_picks=5, as_max_sigma11=1.0, as_method="GMM"))
    with pytest.raises(AttributeError, match="covariance_prior"):
        association(df.sort_values("timestamp"), st, c, method="GMM")


def test_log_uniform_covers_its_range():
    x = np.array([SP.draw({"x": SP.LogUniform(0.05, 0.5)}, s)["x"] for s in range(4000)])
    assert x.min() >= 0.05 and x.max() <= 0.5
    assert abs(np.mean(x < np.sqrt(0.05 * 0.5)) - 0.5) < 0.04      # half below the geometric midpoint


# ------------------------------------------------------------------------------------------------- ledger
def test_ledger_is_append_only_and_freezes_the_best(tmp_path):
    p = tmp_path / "ledger.csv"
    for i, obj in enumerate([0.4, 0.7, float("nan"), 0.7]):
        L.append(dict(method="m", trial=i, seed=i, params=L.params_json({"a": i}), objective=obj, recall_T=obj,
                      recall_C=obj, status="ok" if not np.isnan(obj) else "error"), p)
    with pytest.raises(ValueError):
        L.append(dict(method="m", trial=1, params="{}"), p)
    h = L.sha256(p)
    assert L.done("m", p) == {0, 1, 2, 3}
    b = L.best("m", p)
    assert b["trial"] == "1"                                         # tie at 0.7: the lower trial
    rec = L.freeze("m", tmp_path / "frozen.json", p)
    assert rec["params"] == {"a": 1} and rec["trials_in_ledger"] == 4 and rec["trials_ok"] == 3
    assert rec["ledger_sha256"] == h
    s = L.sensitivity("m", p)
    assert "a" in s and np.isfinite(s["a"]["spearman"])


def test_ledger_rejects_foreign_columns(tmp_path):
    p = tmp_path / "x.csv"
    p.write_text("a,b\n1,2\n")
    with pytest.raises(ValueError):
        L.read(p)


# ------------------------------------------------------------------------------------------------- objective
def test_objective_and_partition_guard():
    rng = np.random.default_rng(0)
    tr = toy_truth(rng)
    rec = toy_record(tr)
    perfect = Detections(tr.t + rng.normal(0, 0.02, tr.n_events), tr.xyz, np.full(tr.n_events, 10.0))
    obj, rT, rC, nT, nC, hours = TU.objective([rec], [perfect])
    assert rT == 1.0 and rC == 1.0 and obj == 1.0 and nT == 30 and nC == 15 and abs(hours - 1200 / 3600) < 1e-12
    # a merger that reports one detection per pair loses the second event of every pair in T only
    keep = np.r_[np.ones(15, bool), np.zeros(15, bool), np.ones(15, bool)]
    merged = Detections(tr.t[keep], tr.xyz[keep], np.full(keep.sum(), 10.0))
    obj, rT, rC, *_ = TU.objective([rec], [merged])
    assert rT == 0.5 and rC == 1.0 and obj == 0.75
    with pytest.raises(ValueError):
        TU.TuningRecord("r", tr, 8, [np.arange(8)] * tr.n_events, (0, 0), [0, 1200], "read")


def test_tuning_split_is_the_generator_rule():
    from ttmt.synth.realdata import tune_read
    starts = np.arange(2000) * 300.0
    s = [TU.tuning_split("altotiberina_days", a) for a in starts]
    assert s == [tune_read("altotiberina_days", a) for a in starts]
    assert abs(np.mean([x == "tune" for x in s]) - 0.30) < 0.03


def test_run_is_resumable_and_records_failures(tmp_path):
    rng = np.random.default_rng(1)
    tr = toy_truth(rng)
    rec = toy_record(tr)
    p = tmp_path / "ledger.csv"

    def runner(cfg, record):
        if cfg["wf_threshold"] > 0.65:
            raise RuntimeError("boom")
        k = record.truth.t < 600 + 1000 * cfg["wf_threshold"]
        return Detections(record.truth.t[k], record.truth.xyz[k], np.ones(k.sum()))

    rows = TU.run("eqnet", runner, [rec], ledger=p, trials=SP.trials("eqnet")[:10], log=lambda *_: None)
    assert len(rows) == 10
    rows = TU.run("eqnet", runner, [rec], ledger=p, n_trials=12, log=lambda *_: None)
    assert [int(r["trial"]) for r in rows] == list(range(12))
    err = [r for r in rows if r["status"] == "error"]
    assert all(json.loads(r["params"])["wf_threshold"] > 0.65 for r in err)
    assert all(r["partition"] == rows[0]["partition"] and r["code"] for r in rows)
    ok = [r for r in rows if r["status"] == "ok"]
    top = max(float(r["objective"]) for r in ok)
    b = L.best("eqnet", p)
    assert float(b["objective"]) == top
    assert int(b["trial"]) == min(int(r["trial"]) for r in ok if float(r["objective"]) == top)


# ------------------------------------------------------------------------------------------------- pickers
def test_picks_from_probabilities_threshold_and_distance():
    dt, n = 0.01, 2000
    t = np.arange(n) * dt
    pr = np.zeros((2, n, 2), np.float32)
    bump = lambda c, h: h * np.exp(-0.5 * ((t - c) / 0.03) ** 2)
    pr[0, :, 0] = bump(5.0, 0.9) + bump(5.15, 0.6) + bump(12.0, 0.1)
    pr[1, :, 1] = bump(7.0, 0.5)
    pk = PK.picks_from_probabilities(pr, dt, threshold=0.3, peak_distance=0.1, t0=100.0)
    assert sorted(np.round(pk.t, 2).tolist()) == [105.0, 105.15, 107.0]
    assert pk.phase[np.argmin(np.abs(pk.t - 107.0))] == 1 and pk.sta[np.argmin(np.abs(pk.t - 107.0))] == 1
    pk = PK.picks_from_probabilities(pr, dt, threshold=0.3, peak_distance=0.5)
    assert sorted(np.round(pk.t, 2).tolist()) == [5.0, 7.0]       # the 0.15 s neighbour is suppressed
    pk = PK.picks_from_probabilities(pr, dt, threshold=0.05, peak_distance=0.5)
    assert 12.0 in np.round(pk.t, 2)


def test_probability_file_roundtrip(tmp_path):
    pr = np.random.default_rng(0).random((3, 50, 2)).astype(np.float32)
    PK.save_probabilities(tmp_path / "p.npz", pr, 0.01, 5.0, ["A", "B", "C"], "PhaseNet", "original")
    got, dt, t0, meta = PK.load_probabilities(tmp_path / "p.npz", ["C", "A"])
    assert np.array_equal(got, pr[[2, 0]]) and dt == 0.01 and t0 == 5.0 and meta["weights"] == "original"


# ------------------------------------------------------------------------------------------------- velocity
def test_velocity_model_forms():
    one = Velocity1D(((0.0, 6.0),), vpvs=1.75)
    assert np.allclose(one.mean_velocities(10.0), (6.0, 6.0 / 1.75))
    vp, _vs = V.mean_velocities(16.0)
    assert np.isclose(16.0 / vp, 5.5 / 5.5 + 10.5 / 6.3)
    z, p, s = V.profile(20.0)
    assert z[0] == 0 and np.all(np.diff(z) >= 0) and np.allclose(p / s, V.vpvs)
    with pytest.raises(ValueError):
        Velocity1D(((1.0, 6.0),))


def test_real_table_matches_first_arrival(tmp_path):
    path = V.real_ttdb(tmp_path / "ttdb.txt", 0.2, 10.0, dx_deg=0.02, dz=2.0)
    a = np.loadtxt(path, usecols=range(8))
    assert np.isfinite(a).all() and a.shape == (10 * 6, 8)
    row = a[(np.isclose(a[:, 0], 0.1)) & (a[:, 1] == 6.0)][0]
    x = 0.1 * 111.19
    assert np.isclose(row[2], TT.first_arrival(list(V.layers), 6.0, [x])[0], atol=1e-5)
    assert np.isclose(row[3], TT.first_arrival(list(V.layers), 6.0, [x], V.vpvs)[0], atol=1e-5)
    # REAL's linear correction t + dGCarc * prayp + ddep * hslow predicts the neighbouring entries
    nxt = a[(np.isclose(a[:, 0], 0.12)) & (a[:, 1] == 6.0)][0]
    assert abs(row[2] + 0.02 * row[4] - nxt[2]) < 0.01
    deeper = a[(np.isclose(a[:, 0], 0.1)) & (a[:, 1] == 8.0)][0]
    assert abs(row[2] + 2.0 * row[6] - deeper[2]) < 0.05


def test_tables_avoid_layer_tops_e65(tmp_path):
    # E65: first_arrival with the source exactly on a layer top (Hadley-Kanamori 16 km) misses the head wave along it
    from ttmt.associate.velocity import table_depth
    m, x = list(V.layers), np.array([100.0])
    for z in (5.5, 16.0, 32.0):                                    # fixed in first_arrival: continuous at the tops
        for dz in (0.0, 1e-6, -1e-6):
            assert abs(TT.first_arrival(m, z + dz, x)[0] - TT.first_arrival(m, z + 0.013, x)[0]) < 0.005
    assert table_depth(m, 16.0) == pytest.approx(16.01) and table_depth(m, 15.0) == 15.0 and table_depth(m, 0.0) == 0.01
    a = np.loadtxt(V.real_ttdb(tmp_path / "ttdb.txt", 1.0, 16.0, dx_deg=0.1, dz=1.0), usecols=range(8))
    on, ok = a[np.isclose(a[:, 0], 0.9) & (a[:, 1] == 16.0)][0], a[np.isclose(a[:, 0], 0.9) & (a[:, 1] == 15.0)][0]
    assert abs(on[2] - TT.first_arrival(m, 16.013, [0.9 * 111.19])[0]) < 0.005
    assert abs(on[2] - (ok[2] + ok[6])) < 0.05                                             # continuous in depth


# ------------------------------------------------------------------------------------------------- provenance
def test_provenance_declares_known_overlaps():
    ov = PV.overlaps()
    assert ov["phasenet/instance"]["altotiberina_days"] == "period"
    assert ov["phasenet/scedc"]["ridgecrest_2019"] == "period"
    assert ov["phasenet/original"]["ridgecrest_2019"] == ""
    assert "phasenet/instance" in PV.table_markdown()


# ------------------------------------------------------------------------------------------------- wrappers
def _frame(tmp_path, **fixed):
    sta = ring()
    return Frame.around(Stations([f"S{i}" for i in range(8)], sta), V, zmax=20.0, workdir=str(tmp_path),
                        fixed=fixed)


def _recall(det, truth, tol=0.5):
    return np.mean([np.min(np.abs(det.t - t)) <= tol if len(det) else False for t in truth.t])


def test_gamma_wrapper_serial_and_deterministic(tmp_path):
    pytest.importorskip("gamma")
    from ttmt.associate import gamma_assoc as G
    rng = np.random.default_rng(3)
    tr = toy_truth(rng, n_pairs=0, n_iso=12, span=400.0)
    pk = toy_picks(tr, rng)
    fr = _frame(tmp_path, gamma={"ncpu": 8})
    c = G.config_for(fr, dict(as_min_picks=5, as_max_sigma11=1.0, as_method="BGMM"))
    assert c["ncpu"] == 1                                              # cannot be overridden
    cfg = dict(as_min_picks=5, as_max_sigma11=1.0, as_method="BGMM")
    d1, p1 = G.associate(fr, pk, cfg)
    d2, p2 = G.associate(fr, pk, cfg)
    assert np.array_equal(d1.t, d2.t) and np.array_equal(p1.det, p2.det)
    assert _recall(d1, tr) >= 0.9
    assert (p1.det >= 0).mean() > 0.8 and p1.det.max() < len(d1)
    assert np.allclose(d1.s, np.bincount(p1.det[p1.det >= 0], minlength=len(d1)))


def test_pyocto_wrapper(tmp_path):
    pytest.importorskip("pyocto")
    pytest.importorskip("pyrocko")                    # PyOcto's 1-D tables need it (comparator env, not core)
    from ttmt.associate import pyocto_assoc as PO
    rng = np.random.default_rng(4)
    tr = toy_truth(rng, n_pairs=0, n_iso=12, span=400.0)
    d, p = PO.associate(_frame(tmp_path), toy_picks(tr, rng),
                        dict(as_min_picks=6, as_tolerance=0.5, as_pick_match_tolerance=1.0))
    assert _recall(d, tr) >= 0.9 and (p.det >= 0).mean() > 0.8
    assert np.median([np.min(np.hypot(*(d.xyz[:, :2] - x[:2]).T)) for x in tr.xyz]) < 2.0


@pytest.mark.skipif(not (os.environ.get("TTMT_REAL_BIN") and os.path.exists(os.environ["TTMT_REAL_BIN"])),
                    reason="REAL binary not built (TTMT_REAL_BIN)")
def test_real_wrapper(tmp_path):
    from ttmt.associate import real_assoc as RE
    rng = np.random.default_rng(5)
    tr = toy_truth(rng, n_pairs=0, n_iso=10, span=400.0)
    d, p = RE.associate(_frame(tmp_path), toy_picks(tr, rng), dict(as_np0=3, as_nps0=6, as_tint=1.5))
    assert _recall(d, tr) >= 0.8 and (p.det >= 0).mean() > 0.7
    assert not [x for x in os.listdir(tmp_path) if x.startswith("real_") and os.path.isdir(tmp_path / x)]


def test_pipeline_trial_end_to_end(tmp_path):
    pytest.importorskip("pyocto")
    pytest.importorskip("pyrocko")
    from ttmt.associate import pipeline as PL
    rng = np.random.default_rng(6)
    tr = toy_truth(rng, n_pairs=4, n_iso=8, span=400.0)
    dt = 0.01
    n = int(tr.t1 / dt)
    t = np.arange(n) * dt
    prob = np.zeros((8, n, 2), np.float32)
    for e in range(tr.n_events):
        for i in range(8):
            for k in (0, 1):
                prob[i, :, k] = np.maximum(prob[i, :, k], 0.9 * np.exp(-0.5 * ((t - tr.arr_t[e, i, k]) / 0.05) ** 2))
    PK.save_probabilities(tmp_path / "orig.npz", prob, dt, 0.0, [f"S{i}" for i in range(8)], "PhaseNet", "original")
    fr = _frame(tmp_path)
    rec = toy_record(tr, data={"frame": fr, "prob": lambda w: tmp_path / "orig.npz"})
    cfg = dict(pk_peak_distance=0.1, pk_threshold=0.3, pk_weights="original", as_min_picks=6, as_tolerance=0.5,
               as_pick_match_tolerance=1.0)
    mr = PL.run_pipeline("phasenet+pyocto", cfg, fr, rec.data["prob"])
    assert mr.min_picks == 6 and len(mr.picks) >= 0.95 * tr.n_events * 16
    obj, rT, rC, *_ = TU.objective([rec], [mr.det])
    assert rC >= 0.9 and 0.0 <= rT <= 1.0


def test_manifest_roundtrip(tmp_path):
    rng = np.random.default_rng(7)
    tr = toy_truth(rng, n_pairs=2, n_iso=3, span=300.0)
    np.savez(tmp_path / "truth.npz", id=tr.id, t=tr.t, xyz=tr.xyz, mag=tr.mag, arr_t=tr.arr_t, snr=tr.snr, t0=tr.t0,
             t1=tr.t1, pair=tr.pair)
    man = {"records": [{"name": "r0", "partition": "tune", "truth": "truth.npz", "k": 8,
                        "stations": {"code": [f"S{i}" for i in range(8)], "xyz": ring().tolist()},
                        "subsets": [list(range(8))] * tr.n_events, "centroid": [0, 0],
                        "block_edges": [0, 150, 300], "prob": {"original": "p.npz"},
                        "frame": {"xlim": [-30, 30], "ylim": [-30, 30], "zlim": [0, 20]}}]}
    (tmp_path / "m.json").write_text(json.dumps(man))
    (rec,) = TU.load_manifest(tmp_path / "m.json", "phasenet+pyocto")
    assert rec.truth.n_events == tr.n_events and np.array_equal(rec.truth.pair, tr.pair)
    assert rec.data["frame"].zlim == (0, 20) and str(rec.data["prob"]("original")).endswith("p.npz")
    assert rec.block(160.0) == 1 and np.allclose(rec.block_hours, 150 / 3600)
    # Hi-net: no noise block hashes below 0.3, so the block at 0 s is "tune" only by the ADR-0009 fallback; the
    # generator's label is accepted as written
    from ttmt.synth.realdata import tune_read
    hinet = [0.0, 600.0, 1200.0, 1500.0]
    assert all(tune_read("hinet_2012", b) == "read" for b in hinet)
    man["records"][0].update(dataset="hinet_2012", noise_blocks=hinet[:1])
    (tmp_path / "m.json").write_text(json.dumps(man))
    assert len(TU.load_manifest(tmp_path / "m.json", "phasenet+pyocto")) == 1
    man["records"][0]["partition"] = "read"
    (tmp_path / "m.json").write_text(json.dumps(man))
    with pytest.raises(ValueError):
        TU.load_manifest(tmp_path / "m.json", "phasenet+pyocto")


def test_seeds_are_the_anchored_atlas_list():
    from ttmt.atlas.seeds import tuning_seeds
    stored = json.load(open(L.REPO_ROOT / "experiments" / "exploratory" / "ATLAS-0" / "seeds.json"))["tuning_seeds"]
    assert list(SP.SEEDS) == tuning_seeds() == stored
    i, s, cfg = SP.trials("phasenet+pyocto")[7]
    rng = np.random.default_rng(stored[7])
    sp = SP.space_of("phasenet+pyocto")
    assert cfg == {k: sp[k].draw(rng) for k in sorted(sp)} and s == stored[7]


def test_amendment_1_spaces_and_objective_guard(tmp_path):
    assert SP.REAL["as_tint"] == SP.LogUniform(0.1, 5.0)
    assert SP.PYOCTO["as_min_interevent_time"] == SP.LogUniform(0.1, 5.0)
    rng = np.random.default_rng(8)
    only_c = toy_record(toy_truth(rng, n_pairs=0, n_iso=6, span=300.0))
    with pytest.raises(ValueError):
        TU.objective([only_c], [Detections(only_c.truth.t, only_c.truth.xyz, np.ones(only_c.truth.n_events))])
    with pytest.raises(ValueError):                 # refused before any trial is spent
        TU.run("eqnet", lambda c, r: None, [only_c], ledger=tmp_path / "l.csv", log=lambda *_: None)
    assert not (tmp_path / "l.csv").exists()


def test_records_from_a_generator_set(tmp_path):
    from ttmt.associate import records as R
    from ttmt.atlas import cells as C
    rng = np.random.default_rng(3)
    sta = ring(7)
    tr = toy_truth(rng, n_pairs=2, n_iso=3, span=300.0, sta=sta)

    class Reader:                                       # the SetReader interface write_manifest uses
        set_id, partition = "ss_toy_v1", "tune"
        man = {"dataset": "hinet_2012", "fs": 100.0, "catalogue_centroid": [1.0, -2.0], "stations": [f"S{i}" for i in range(7)], "xyz": sta.tolist(),
               "realisations": [{"label": "a", "partition": "tune", "block_index": 0, "r": 0},
                                {"label": "b", "partition": "read", "block_index": 1, "r": 0}]}

        def __iter__(self):
            return iter(["a"])

        def truth(self, label):
            assert label == "a"
            return tr

        def data(self, label):
            return np.zeros((7, 3, 3000))

    def annotate(stream, codes, model, weights, t0):
        assert len(stream) == 21 and stream[0].stats.sampling_rate == 100.0
        return np.zeros((len(codes), 3000, 2), np.float32), 0.01, t0

    paths = R.write_manifest(Reader(), str(tmp_path), annotate, log=lambda *_: None)
    recs = TU.load_manifest(paths["PhaseNet"], "phasenet+pyocto")
    assert [r.k for r in recs] == [4, 6] and all(r.partition == "tune" for r in recs)
    assert [r.name for r in recs] == ["a__k4", "a__k6"] and recs[0].centroid == (1.0, -2.0)
    full = {k: C.station_subset(sta, Reader.man["stations"], np.ones(7, bool), k).tolist() for k in (4, 6)}
    assert all(len(r.subsets) == tr.n_events and all(list(s) == full[r.k] for s in r.subsets) for r in recs)
    assert all(r.stratum == 0 for r in recs)
    assert recs[0].data["frame"].velocity.name.startswith("JMA2001")
    for w in ("original", "instance"):
        assert str(recs[0].data["prob"](w)).endswith(f"prob_a_PhaseNet_{w}.npz")
    nocen = Reader()
    nocen.man = {k: v for k, v in Reader.man.items() if k != "catalogue_centroid"}
    with pytest.raises(KeyError):
        R.write_manifest(nocen, str(tmp_path), annotate)
    bad = Reader()
    bad.partition = "read"
    with pytest.raises(ValueError):
        R.write_manifest(bad, str(tmp_path), annotate)


def test_reproduction_gate(tmp_path):
    import importlib
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "exploratory" / "COMPARATORS"))
    G = importlib.import_module("gate")
    from repro_puente import S10
    runs = [dict(method=m, n_events=n, noise=z, recall=v[1] * 1.01, status="ok")
            for m in ("pyocto", "gamma") for (n, z), v in S10[m].items() if v is not None]
    import repro_puente as RP
    scedc = dict(RP.QUERY, box_lonlat=list(RP.query_box()))
    for src, want in ((None, False), (scedc, True)):
        (tmp_path / "p.json").write_text(json.dumps(dict(stations=54, station_file="s.csv", station_source=src,
                                                         runs=runs)))
        g = G.build(str(tmp_path / "p.json"))
        assert g["targets"]["puente_pyocto"]["passed"] is want and g["targets"]["puente_gamma"]["passed"] is want
    (tmp_path / "p.json").write_text(json.dumps(dict(stations=54, station_file="s.csv", station_source=scedc,
                                                     post_hoc=True, runs=runs)))
    g = G.build(str(tmp_path / "p.json"))                     # a post hoc run never passes
    assert not g["targets"]["puente_gamma"]["passed"] and "post hoc" in g["targets"]["puente_gamma"]["evidence"]
    assert not RP.is_scenario_query(dict(RP.QUERY_ALL, box_lonlat=list(RP.query_box())))
    runs[0]["recall"] *= 1.1
    (tmp_path / "p.json").write_text(json.dumps(dict(stations=54, station_file="s.csv", station_source=scedc,
                                                     runs=runs)))
    g = G.build(str(tmp_path / "p.json"))
    assert not g["targets"]["puente_pyocto"]["passed"] and g["passed"] == 1
    (tmp_path / "e.json").write_text(json.dumps(dict(conditions=[dict(name="P F1", value=0.97, published=0.98)])))
    g = G.build(ethz=str(tmp_path / "e.json"))
    assert g["targets"]["ethz_phasenet"]["passed"] and g["targets"]["quakemigrate_example"]["evidence"] == "not run"
    sta = tmp_path / "s.csv"
    sta.write_text("code,latitude,longitude,elevation_m\nA,35,-117,0\n")
    (tmp_path / "s.csv.source.json").write_text(json.dumps(dict(scedc, sha256=RP.file_sha256(sta))))
    assert RP.station_source(sta)["network"] == "CI"
    assert not RP.is_scenario_query(dict(scedc, channel="HH?,BH?,EH?"))
    assert not RP.is_scenario_query(dict(scedc, pad_km=80))
    sta.write_text("code,latitude,longitude,elevation_m\nB,35,-117,0\n")
    assert RP.station_source(sta) is None


def test_quakemigrate_target_counts(tmp_path):
    import importlib
    import sys

    import pandas as pd
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "exploratory" / "COMPARATORS"))
    Q = importlib.import_module("repro_quakemigrate")
    pub = json.load(open(Q.PUBLISHED))
    assert pub["verified"] and pub["metrics"] == {"triggered": 49249, "located": 47354, "filtered": 20015}
    assert Q.matched_fraction([0.0, 10.0, 20.0], [0.05, 10.3, 19.95]) == 2 / 3
    run = tmp_path / "outputs" / "runs" / Q.RUN
    (run / "trigger" / "events").mkdir(parents=True)
    pd.DataFrame({"EventID": [1, 2, 3]}).to_csv(run / "trigger" / "events" / "r_2009_020_TriggeredEvents.csv")
    with pytest.raises(SystemExit, match="locate"):
        Q.counts(tmp_path)
    (run / "locate" / "events").mkdir(parents=True)
    for i, (err, coa) in enumerate(((0.1, 6.0), (0.15, 5.5), (0.2, 9.0))):
        pd.DataFrame({"DT": [f"2009-01-20T00:00:0{i}Z"], "COV_Err_XYZ": [err], "COA": [coa]}).to_csv(
            run / "locate" / "events" / f"e{i}.event", index=False)
    n, cat, filt = Q.counts(tmp_path)
    assert (n, len(cat), len(filt)) == (3, 3, 2)
    ms = tmp_path / "mseed"
    assert len(Q.missing_waveforms(ms, ["A", "B"])) == 2 * 3 * 4
    for y, d in (("2009", "019"), ("2009", "020"), ("2009", "021"), ("2009", "022")):
        (ms / y / d).mkdir(parents=True)
        for n in "AB":
            for c in "123":
                (ms / y / d / f"{n}_{c}.m").write_bytes(b"")
    (ms / "2009" / "021" / "B_3.m").unlink()
    assert Q.missing_waveforms(ms, ["A", "B"]) == [str(ms / "2009" / "021" / "B_3.m")]


def test_stage_loss_oracle_and_match():
    """experiments/exploratory/STAGE-LOSS: oracle picks hold every finite arrival, each matches its own event once,
    and the SNR gate drops the weak ones."""
    import importlib.util
    import os
    from ttmt.atlas.schema import Truth
    p = os.path.join(os.path.dirname(__file__), "..", "experiments", "exploratory", "STAGE-LOSS", "stage_loss.py")
    spec = importlib.util.spec_from_file_location("stage_loss", p)
    SL = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(SL)
    arr = np.array([[[1.0, 2.0], [1.5, np.nan]], [[1.3, 2.4], [1.8, 3.0]]])
    tr = Truth(np.array(["a", "b"]), np.array([0.0, 0.3]), np.zeros((2, 3)), np.ones(2), arr,
               np.array([[3.0, 0.5], [3.0, 3.0]]), 0.0, 10.0)
    pk = SL.oracle_picks(tr)
    assert len(pk) == 7
    ev, n = SL.match(pk, tr)
    assert (ev >= 0).all() and n.tolist() == [3, 4]
    assert len(SL.oracle_picks(tr, snr_min=1.0)) == 6


def test_harpa_space_and_ledger_rule(tmp_path):
    # HARPA was added after registration 1: three associator parameters on ranges the card already uses, and only
    # the ledger of the proposed amendment 5
    sp = SP.space_of("phasenet+harpa")
    assert set(sp) == set(SP.PHASENET) | set(SP.HARPA) and len(SP.HARPA) == 3
    for _i, _s, c in SP.trials("phasenet+harpa"):
        SP.check(sp, c)
    for led in (L.LEDGER, L.LEDGER_A4, tmp_path / "other.csv"):
        with pytest.raises(ValueError, match="amendment 5"):
            TU.run("phasenet+harpa", lambda c, r: None, [object()], ledger=led, log=lambda *_: None)
    L.require_a4("phasenet+harpa", L.LEDGER_A5, "run")
    L.require_a4("eqnet2", L.LEDGER_A5, "run")


def test_harpa_travel_time_table_matches_first_arrival():
    torch = pytest.importorskip("torch")
    from ttmt.associate import harpa_assoc as HA
    tab = HA.TravelTimeTable(V, 60.0, 25.0, h=0.5)
    rng = np.random.default_rng(8)
    r, z = rng.uniform(1, 55, 200), rng.uniform(0.5, 22, 200)
    for k, ratio in ((0, 1.0), (1, V.vpvs)):
        ref = np.array([TT.first_arrival(list(V.layers), zz, [rr], ratio)[0] for rr, zz in zip(r, z)])
        got = tab(torch.tensor(r), torch.tensor(z), k).numpy()
        assert np.max(np.abs(got - ref)) < 0.05                              # bilinear on a 0.5 km grid
    z5 = torch.tensor([5.5])                                                 # a layer top of Hadley-Kanamori (E65)
    below = TT.first_arrival(list(V.layers), 5.51, [55.0])[0]
    assert abs(float(tab(torch.tensor([55.0]), z5, 0)) - below) < 0.01
    x = torch.tensor([20.0], requires_grad=True)
    tab(x, torch.tensor([8.0]), 0).sum().backward()
    assert 0.1 < float(x.grad) < 0.3                                         # s/km, a crustal slowness


@pytest.mark.slow
def test_harpa_wrapper_serial_and_deterministic(tmp_path):
    pytest.importorskip("harpa")
    from ttmt.associate import harpa_assoc as HA
    rng = np.random.default_rng(4)
    tr = toy_truth(rng, n_pairs=0, n_iso=12, span=400.0)
    pk = toy_picks(tr, rng)
    fr = _frame(tmp_path, harpa={"ncpu": 8})
    c, _fx = HA.config_for(fr, dict(as_min_picks=6, as_max_time_residual=0.5, as_dbscan_eps=10.0))
    assert c["ncpu"] == 1 and c["S_phase"] and c["P_phase"]
    cfg = dict(as_min_picks=6, as_max_time_residual=0.5, as_dbscan_eps=10.0)
    d1, p1 = HA.associate(fr, pk, cfg)
    d2, p2 = HA.associate(fr, pk, cfg)
    assert np.array_equal(d1.t, d2.t) and np.array_equal(p1.det, p2.det)
    assert _recall(d1, tr) >= 0.9 and (p1.det >= 0).mean() > 0.8
    assert np.allclose(d1.s, np.bincount(p1.det[p1.det >= 0], minlength=len(d1)))


@pytest.mark.slow
def test_harpa_no_event_is_empty_not_error(tmp_path, monkeypatch):
    # positive control: picks scattered at random (no event behind them) make every HARPA slice associate nothing;
    # HARPA 0.1.0 then raises in reindex_picks_and_events (a6 smoke trial 2, a5 trial 2); the wrapper returns empty
    pytest.importorskip("harpa")
    from ttmt.associate import harpa_assoc as HA
    rng = np.random.default_rng(7)
    n = 40
    pk = Picks(rng.integers(0, 8, n), np.arange(n) % 2, np.sort(rng.uniform(0.0, 4000.0, n)), np.full(n, 0.9))
    fr = _frame(tmp_path)
    cfg = dict(as_min_picks=6, as_max_time_residual=0.1, as_dbscan_eps=0.5)
    d, p = HA.associate(fr, pk, cfg)
    assert len(d) == 0 and (p.det < 0).all()
    monkeypatch.setattr(HA, "_empty_catalog_error", lambda e: False)
    with pytest.raises((ValueError, TypeError)):              # the library defect itself is what was exercised
        HA.associate(fr, pk, cfg)


def test_harpa_other_value_errors_are_raised():
    # negative control: only the empty-catalog ValueError of reindex_picks_and_events is mapped to "no detections"
    from ttmt.associate import harpa_assoc as HA

    import pandas as pd

    def make(cat, err):
        def reindex_picks_and_events():
            catalog_out_df = cat                                # noqa: F841  (read from the frame)
            raise err
        return reindex_picks_and_events

    def elsewhere():
        catalog_out_df = None                                   # noqa: F841
        raise ValueError("min() iterable argument is empty")
    one = pd.DataFrame({"event_index": [0]})
    cases = ((make(None, TypeError("x")), True), (make(pd.DataFrame({"event_index": []}), ValueError("x")), True),
             (make(one, ValueError("min() iterable argument is empty")), False), (make(None, KeyError("x")), False),
             (elsewhere, False))
    for f, want in cases:
        try:
            f()
        except Exception as e:                                  # noqa: BLE001
            assert HA._empty_catalog_error(e) is want, f


def test_r1_model_is_frozen_e65():
    # the registered R1 path keeps the travel times of before the E65 fix; every other model gets the fixed ones
    from ttmt import r1
    m, X = list(TT.JMA2001), np.arange(0.0, 120.25, 0.25)
    assert getattr(r1.MODEL, "legacy_e65", False) and list(r1.MODEL) == m
    assert np.max(np.abs(TT.first_arrival(r1.MODEL, 3.0, X, TT.R_VPVS) - TT.first_arrival(m, 3.0, X, TT.R_VPVS))) > 1e-3
    hk = list(TT.HK)
    old = TT.first_arrival(TT.frozen(hk), 16.0, [100.0])[0]
    assert old - TT.first_arrival(hk, 16.0, [100.0])[0] > 0.3                # the defect, kept only in Frozen


# ------------------------------------------------------------------------------------------------- EQNet2
def _eqnet2_scores(events, sta, dt=0.16, n=2000, width=0.3):
    """synthetic stage-1 output: per station a score bump at origin + travel time, with the exact travel time,
    distance and azimuth of each event (what a perfect EQNet2 would return)."""
    from ttmt.associate import eqnet2_assoc as EQ
    t = np.arange(n) * dt
    sc = {k: np.zeros((len(sta), n), np.float32) for k in ("score", "tt", "dist", "az", "dz")}
    for t0, xyz in events:
        tp = V.times(xyz, sta)[0]
        for i in range(len(sta)):
            g = 0.9 * np.exp(-0.5 * ((t - t0 - tp[i]) / width) ** 2)
            m = g > sc["score"][i]
            sc["score"][i, m] = g[m]
            sc["tt"][i, m] = tp[i]
            dx, dy = xyz[0] - sta[i, 0], xyz[1] - sta[i, 1]
            sc["dist"][i, m], sc["az"][i, m], sc["dz"][i, m] = np.hypot(dx, dy), np.arctan2(dx, dy), xyz[2]
    return {**sc, "dt": dt, "t0": 0.0}


def test_eqnet2_detect_recovers_events_and_resolves_pairs_only_with_a_short_bin(tmp_path):
    from ttmt.associate import eqnet2_assoc as EQ
    sta = ring()
    iso = [(20.0 + 30 * k, np.array([2.0 * k - 4, 1.0, 8.0])) for k in range(5)]
    sc = _eqnet2_scores(iso, sta)
    d = EQ.detect(sc, sta, dict(wf_threshold=0.3, wf_min_interevent=2.0))
    assert len(d) == 5 and np.max(np.abs(np.sort(d.t) - [e[0] for e in iso])) < 0.1
    assert np.max(np.abs(d.xyz[np.argsort(d.t)] - np.array([e[1] for e in iso]))) < 0.5
    pair = [(100.0, np.array([0.0, 0.0, 8.0])), (101.5, np.array([1.0, 0.0, 8.0]))]
    sp = _eqnet2_scores(pair, sta, width=0.15)
    assert len(EQ.detect(sp, sta, dict(wf_threshold=0.3, wf_min_interevent=2.0))) == 1     # published scale merges
    assert len(EQ.detect(sp, sta, dict(wf_threshold=0.3, wf_min_interevent=0.5))) == 2
    EQ.save_scores(tmp_path / "s.npz", sc, [f"S{i}" for i in range(8)])
    back = EQ.load_scores(tmp_path / "s.npz", [f"S{i}" for i in range(8)][::-1])
    assert np.array_equal(back["score"], sc["score"][::-1])


def test_eqnet2_cluster_follows_published_rules_and_azimuth_convention():
    from ttmt.associate import eqnet2_assoc as EQ
    # azimuth in radians clockwise from north, station -> event (extract_events at 40a48ed1)
    sc = {"score": np.zeros((3, 50), np.float32), "tt": np.zeros((3, 50), np.float32), "dt": 0.16, "t0": 0.0}
    sc.update(dist=np.full((3, 50), 10.0, np.float32), az=np.full((3, 50), np.pi / 2, np.float32),
              dz=np.full((3, 50), 5.0, np.float32))
    sc["score"][:, 20] = 0.9
    c = EQ.candidates(sc, np.zeros((3, 3)), 0.3, 1.0)
    assert np.allclose(c[:, 1:4], [10.0, 0.0, 5.0], atol=1e-5)               # due east, 5 km below the station
    # two equal neighbouring bins are both peaks (max pool with ties); later, lower peaks overwrite
    one = np.array([[0.1, 0, 0, 0, 1.0]] * 3 + [[1.1, 0, 0, 0, 1.0]] * 3)
    assert len(EQ.cluster(one, 1.0)) == 2
    # top K = int(span / 5): a 4 s record keeps no event, as published
    assert len(EQ.cluster(one, 1.0, span=4.0)) == 0 and len(EQ.cluster(one, 1.0, span=10.0)) == 2
    # median, not mean, of the members
    med = np.array([[5.0, 0, 0, 0, 1.0], [5.1, 0, 0, 0, 1.0], [5.2, 9, 9, 9, 1.0]])
    d = EQ.cluster(med, 2.0)
    assert len(d) == 1 and abs(d.t[0] - 5.1) < 1e-9 and np.allclose(d.xyz[0], 0.0)


def test_eqnet2_space_and_windows():
    from ttmt.associate import eqnet2_assoc as EQ
    sp = SP.space_of("eqnet2")
    assert set(sp) == {"wf_threshold", "wf_min_interevent"}
    for _i, _s, c in SP.trials("eqnet2"):
        SP.check(sp, c)
    assert EQ.windows(100) == [0] and EQ.windows(4096) == [0]
    w = EQ.windows(10000)
    assert w[0] == 0 and w[-1] == 10000 - 4096 and all(b - a <= 2048 for a, b in zip(w, w[1:]))


def test_eqnet2_annotate_layout_with_a_stub_model():
    torch = pytest.importorskip("torch")
    from ttmt.associate import eqnet2_assoc as EQ

    class Stub(torch.nn.Module):          # event score = channel-0 mean per (time block, station); hypocentre = index
        def forward(self, b):
            x = b["data"]                                                  # (1, 3, 4096, ns)
            assert x.shape[1:3] == (3, 4096) and x.shape[3] % 16 == 0
            assert b["station_location"].shape == (1, x.shape[3], 3)
            e = x[:, 0].reshape(1, 256, 16, -1).mean(2)
            h = torch.zeros(1, 5, 256, x.shape[3]); h[:, 0] = 1.5
            return {"event": torch.logit(e.clamp(1e-4, 1 - 1e-4)), "hypocenter": h}
    ns, n = 5, 9000
    wave = np.zeros((ns, 3, n), np.float32)
    wave[2, 0, 4992:5008] = 0.8                                            # one block on station 2
    sc = EQ.annotate(Stub(), "cpu", wave, np.zeros((ns, 3)), t0=10.0)
    assert sc["score"].shape == (ns, -(-n // 16)) and sc["dt"] == 0.16 and sc["t0"] == 10.0
    j = int(np.argmax(sc["score"][2]))
    assert j == 4992 // 16 and sc["score"][2, j] == pytest.approx(0.8, abs=1e-3) and sc["score"][0].max() < 1e-3
    assert np.allclose(sc["tt"], 1.5)


def test_eqnet2_stage1_inputs_order_units_and_manifest(tmp_path):
    import importlib
    import sys
    from types import SimpleNamespace
    torch = pytest.importorskip("torch")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "exploratory" / "COMPARATORS"))
    S1 = importlib.import_module("eqnet2_stage1")
    from ttmt import datasets as DS
    centre = (35.7, -117.5)
    ll = np.array([[-117.6, 35.6, 0.0], [-117.4, 35.8, 0.2]])
    x, y = DS.Dataset.to_xy(ll[:, 1], ll[:, 0], centre)
    assert np.allclose(S1.lonlat_depth(np.c_[x, y, ll[:, 2]], centre), ll)        # inverse of to_xy

    class Stub(torch.nn.Module):          # score from the data; travel time = log10 of the mean |amplitude|
        def forward(self, b):
            x, amp = b["data"], b["amplitude"]
            e = x[:, 0].reshape(1, 256, 16, -1).abs().mean(2)
            h = torch.zeros(1, 5, 256, x.shape[3])
            h[:, 0] = torch.log10(amp[:, 2].abs().reshape(1, 256, 16, -1).mean(2) + 1e-12)
            return {"event": torch.logit(e.clamp(1e-4, 1 - 1e-4)), "hypocenter": h}
    codes = [f"S{i}" for i in range(7)]
    xyz = np.c_[np.linspace(-20, 20, 7), np.linspace(10, -10, 7), np.zeros(7)]
    n = 6000
    wave = np.zeros((7, 3, n), np.float32)
    wave[:, 2] = 1e-6                                          # 1 um/s on Z once scaled
    wave[3, 0, 2992:3008] = 0.8e-6
    reader = SimpleNamespace(partition="tune", labels=["b0"], man={"fs": 100.0, "stations": codes, "xyz": xyz.tolist()},
                             data=lambda lab: wave, truth=lambda lab: SimpleNamespace(t0=5.0))
    man = tmp_path / "tune_phasenet.json"
    man.write_text(json.dumps({"set_id": "x", "records": [{"label": "b0", "dataset": "ridgecrest_2019", "k": 4},
                                                          {"label": "b0", "dataset": "ridgecrest_2019", "k": 6}]}))
    rev = lambda p, k: np.arange(len(p))[::-1]                 # a stand-in clustering that reverses the order
    with pytest.raises(SystemExit):
        S1.run_manifest(str(man), Stub(), "cpu", {}, centre_of=lambda d: centre, reader_of=lambda s: reader)
    out = S1.run_manifest(str(man), Stub(), "cpu", {"ridgecrest_2019": 1e6}, centre_of=lambda d: centre,
                          reader_of=lambda s: reader, cluster=rev, log=lambda *_: None)
    m2 = json.load(open(out))
    assert [r["eqnet2"] for r in m2["records"]] == ["eqnet2_b0.npz"] * 2 and m2["eqnet2"]["scale_um_per_s"] == 1e6
    order = S1.station_order(S1.lonlat_depth(xyz, centre), rev)
    assert m2["eqnet2"]["station_order"] == [codes[i] for i in order]
    from ttmt.associate import eqnet2_assoc as EQ
    sc = EQ.load_scores(tmp_path / "eqnet2_b0.npz", codes)                  # back in the frame's order
    j = int(np.argmax(sc["score"].max(1)))
    assert j == 3 and sc["t0"] == 5.0
    assert np.allclose(sc["tt"][:, 10], 0.0, atol=1e-3)                      # log10(1 um/s) = 0: units applied


def test_eqnet2_stage1_run_attaches_scores_in_manifest_order(tmp_path, monkeypatch):
    import importlib
    import sys
    from types import SimpleNamespace
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "exploratory" / "COMPARATORS"))
    S1 = importlib.import_module("eqnet2_stage1")
    m = tmp_path / "tune_eqnet2.json"
    m.write_text(json.dumps({"records": [{"eqnet2": "eqnet2_a.npz"}, {"eqnet2": "eqnet2_b.npz"}]}))
    monkeypatch.setattr(TU, "load_manifest", lambda p, meth: [SimpleNamespace(data={}), SimpleNamespace(data={})])
    recs = S1.load_records([str(m)])
    assert [os.path.basename(r.data["eqnet2"]) for r in recs] == ["eqnet2_a.npz", "eqnet2_b.npz"]
    monkeypatch.setattr(TU, "load_manifest", lambda p, meth: [SimpleNamespace(data={})])
    with pytest.raises(SystemExit):
        S1.load_records([str(m)])


def test_eqnet2_signal_check_positive_and_negative_controls(tmp_path):
    """stop condition of EQNet2 stage 1: a score peak at the true origin passes (positive control); a score that
    ignores the origins (flat, or peaked far from them) does not (negative controls); the manifest path reads the
    score files and the truth of the tuning partition only."""
    import importlib
    import json
    import sys
    from types import SimpleNamespace
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "exploratory" / "COMPARATORS"))
    C = importlib.import_module("eqnet2_signal_check")
    dt, t0, m = 0.16, 100.0, 1875                                # 300 s at the stage-1 output rate
    t = t0 + dt * np.arange(m)
    origins = [150.0, 260.0]
    rng = np.random.default_rng(0)
    base = rng.uniform(0.0, 0.1, (5, m))
    good = base.copy()
    for o in origins:
        good[2, np.abs(t - o) < 1.0] = 0.9
    near, noise = C.record_maxima(good, dt, t0, origins)
    assert near >= 0.9 > noise
    flat = np.full((5, m), 0.3)
    far = base.copy()
    far[1, np.abs(t - 380.0) < 1.0] = 0.9                        # peak 120 s from every origin
    res = [C.decide([C.record_maxima(good, dt, t0, origins)] * 3),
           C.decide([C.record_maxima(flat, dt, t0, origins)] * 3),
           C.decide([C.record_maxima(far, dt, t0, origins)] * 3)]
    assert [r["passes"] for r in res] == [True, False, False]
    assert np.isnan(C.record_maxima(good, dt, t0, [t0 + 1e4])[0])  # no sample near an origin
    np.savez(tmp_path / "eqnet2_b0.npz", score=good, dt=dt, t0=t0)
    (tmp_path / "tune_eqnet2.json").write_text(json.dumps(
        {"set_id": "s", "records": [{"label": "b0", "eqnet2": "eqnet2_b0.npz"}]}))
    reader = SimpleNamespace(partition="tune", truth=lambda lab: SimpleNamespace(t=np.array(origins)))
    out = C.check_manifest(tmp_path / "tune_eqnet2.json", reader_of=lambda sid: reader)
    assert out["passes"] and out["n_records"] == 1
    with pytest.raises(SystemExit):
        C.check_manifest(tmp_path / "tune_eqnet2.json",
                         reader_of=lambda sid: SimpleNamespace(partition="eval", truth=reader.truth))


def test_eqnet2_signal_reads_score_in_origin_frame():
    """the 7b statistic reads EQNet2's event-centre score at origin = peak - tt, not at the origin in station time
    (frame check 2026-12-26): a peak 5 s after the origin with tt = 5 s is found; the station-time reading misses it."""
    import importlib.util
    from pathlib import Path
    from ttmt.associate import eqnet2_assoc as EQ
    dt, t0, te = 0.16, 100.0, 150.0
    ts = t0 + dt * np.arange(1000)
    score = np.zeros((2, 1000)); score[1, np.argmin(np.abs(ts - (te + 5.0)))] = 0.9
    sc = {"score": score, "tt": np.full((2, 1000), 5.0), "dt": dt, "t0": t0}
    assert EQ.near_origin_max(sc, te) == 0.9
    assert score[:, np.abs(ts - te) <= 3.0].max() == 0.0          # the old station-time reading
    assert EQ.near_origin_max(sc, te + 80.0) == 0.0                # negative: no event there
    assert np.isnan(EQ.near_origin_max(sc, t0 - 50.0))             # no sample maps there
    p = Path(__file__).resolve().parents[1] / "experiments/exploratory/COMPARATORS/eqnet2_same_context.py"
    spec = importlib.util.spec_from_file_location("eqnet2_same_context", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    assert m.near_max(sc, te) == 0.9


def test_eqnet2_group_counterfactual_removes_every_injected_event_within_the_window():
    """attempt 4 of amendment 7b: the counterfactual of a target removes every injected event within +-3 s (partner
    included); attempts 1-3 removed the target alone."""
    import importlib.util
    from pathlib import Path
    p = Path(__file__).resolve().parents[1] / "experiments/exploratory/COMPARATORS/eqnet2_same_context.py"
    spec = importlib.util.spec_from_file_location("eqnet2_same_context_g", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    t = [10.0, 10.4, 12.9, 13.2, 40.0]
    assert m.group_of(t, 10.0, True) == [0, 1, 2]                  # 3.2 s away is out
    assert m.group_of(t, 40.0, True) == [4]                        # isolated: the target alone
    assert m.group_of(t, 10.4, False) == [1]
