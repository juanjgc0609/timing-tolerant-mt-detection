"""GCAL card: calibrated radiation operators (ttmt.gcal), known-truth tests."""
import numpy as np

import ttmt.gcal as GC
from ttmt.radiation import basis
from ttmt.synth.realdata import pred_model

RNG = np.random.default_rng(7)
STA = np.c_[RNG.uniform(-30, 30, (8, 2)), np.zeros(8)]
MODEL = pred_model("ridgecrest_2019")


def _events(n, fac=None, rng=None):
    rng = rng or np.random.default_rng(11)
    Gs, vs = [], []
    for _ in range(n):
        x = np.r_[rng.uniform(-8, 8, 2), rng.uniform(2, 12)]
        G = GC.base("ray_fs", x, STA, MODEL)
        Gs.append(G)
        vs.append((fac if fac is not None else 1.0) * (G @ rng.normal(size=6)))
    return Gs, vs


def test_gains_recover_known_truth():
    c = np.repeat(np.exp(np.random.default_rng(3).normal(0, 0.5, 16)), 3)
    Gs, vs = _events(12, c)
    ch = GC.fit_gains(Gs, vs, len(STA))
    assert np.corrcoef(np.log(np.abs(ch[::3])), np.log(c[::3]))[0, 1] > 0.99
    Gt, vt = _events(1, c, np.random.default_rng(99))
    assert GC.frac(basis(ch[:, None] * Gt[0]), vt[0]) > 0.999


def test_no_gains_stay_at_one_with_and_without_ridge():
    Gs, vs = _events(10)
    for ridge in (0.0, 0.1):
        assert np.max(np.abs(GC.fit_gains(Gs, vs, len(STA), ridge=ridge) - 1)) < 1e-6


def test_attenuation_rows_and_grid_recovery():
    x = np.array([1.0, 2.0, 6.0])
    d = np.linalg.norm(STA - x, axis=1)
    tt = np.stack([d / 6.0, d / 3.5])
    r = GC.attenuation_rows(d, tt, (1.0, 0.2, 0.4, 4.0))
    assert r.shape == (6 * len(STA),) and abs(np.mean(r * r) - 1) < 1e-12
    assert np.allclose(GC.attenuation_rows(d, tt, (0.0, 0.0, 0.0, 1.0)), 1.0)
    p = (1.5, 0.4, 0.2, 2.0)
    Gs, vs, D, T = [], [], [], []
    rng = np.random.default_rng(5)
    for _ in range(6):
        y = np.r_[rng.uniform(-8, 8, 2), rng.uniform(2, 12)]
        dy = np.linalg.norm(STA - y, axis=1); ty = np.stack([dy / 6.0, dy / 3.5])
        G = GC.base("ray_fs", y, STA, MODEL)
        Gs.append(G); D.append(dy); T.append(ty)
        vs.append(GC.attenuation_rows(dy, ty, p) * (G @ rng.normal(size=6)))
    ph = GC.fit_attenuation(Gs, vs, D, T)
    assert all(GC.frac(basis(GC.attenuation_rows(d_, t_, ph)[:, None] * G), v) > 0.999
               for G, v, d_, t_ in zip(Gs, vs, D, T))


def test_top_station_share_bounds():
    G = GC.base("ray", np.array([0.0, 0.0, 8.0]), STA, MODEL)
    s = GC.top_station_share(basis(G), len(STA))
    assert 1 / len(STA) - 1e-12 <= s <= 1.0
    one = np.zeros_like(G); one[0:3, :3] = np.eye(3); one[3 * len(STA):3 * len(STA) + 3, 3:] = np.eye(3)
    assert abs(GC.top_station_share(basis(one), len(STA)) - 1.0) < 1e-12


def _gcal_run():
    import importlib.util
    from pathlib import Path
    p = Path(__file__).resolve().parents[1] / "experiments/exploratory/GCAL/run.py"
    spec = importlib.util.spec_from_file_location("gcal_run", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_source_exclusion_positive_and_negative():
    """review B (rules 16, 40): every injected source is excluded, and a format mismatch stops the run."""
    import pytest
    R = _gcal_run()
    cat = [{"t": 182.54}, {"t": 300.0}, {"t": 619.8201}]
    kept, ex = R.split_sources("ridgecrest_2019", cat, ["ridgecrest_2019:182.54", "ridgecrest_2019:619.82"])
    assert ex == {"ridgecrest_2019:182.54", "ridgecrest_2019:619.82"} and kept == [{"t": 300.0}]
    with pytest.raises(SystemExit):                       # wrong format: the source would leak as a new event
        R.split_sources("ridgecrest_2019", cat, ["ridgecrest_2019:182.5", "ridgecrest_2019:619.82"])
    with pytest.raises(SystemExit):                       # a source absent from the catalogue
        R.split_sources("ridgecrest_2019", cat, ["ridgecrest_2019:999.00"])


def test_widened_sample_split_and_exclusions():
    """card section 15 (rules 16, 40): the declared D-3 split is reproduced; a split column that disagrees stops the
    run; only gcal-half events with enough picks and SNR enter; excluded origins never enter; the draw is fixed."""
    import pytest
    R = _gcal_run()
    assert R.d3_split("38638839") == "gcal" and R.d3_split("38638871") == "v3"      # rows of the PR #94 list
    ids = [str(38000000 + i) for i in range(400)]
    ev = [{"scsn_id": i, "origin_utc_epoch": str(1.564e9 + 100 * k), "snr_med": "9.0", "split": R.d3_split(i)}
          for k, i in enumerate(ids)]
    pk = [{"scsn_id": i} for i in ids for _ in range(6)]
    ev[0]["snr_med"] = "4.0"
    pk = [p for p in pk if p["scsn_id"] != ids[1]] + [{"scsn_id": ids[1]}] * 5
    excl = [float(ev[2]["origin_utc_epoch"]) + 0.3]
    s1, n1 = R.ext_sample(ev, pk, excl, n=50)
    s2, _ = R.ext_sample(ev, pk, excl, n=50)
    gc = [e for e in ev if e["split"] == "gcal"]
    drop = {ids[0], ids[1], ids[2]} & {e["scsn_id"] for e in gc}
    assert n1 == len(gc) - len(drop) and len(s1) == 50 and s1 == s2
    assert all(e["split"] == "gcal" for e in s1) and not drop & {e["scsn_id"] for e in s1}
    bad = [dict(e) for e in ev]
    j = next(k for k, e in enumerate(bad) if e["split"] == "v3")
    bad[j]["split"] = "gcal"                              # a v3 event labelled gcal must stop the run
    with pytest.raises(SystemExit):
        R.ext_sample(bad, pk, excl, n=50)


def test_hinet_sample_and_window(tmp_path):
    """card section 16.1 (rules 16, 40): Hi-net sample on the V-3 list (split recomputed from the JMA id, a split field
    that disagrees stops, JMA picks counted at the 7 stations, excluded origins never enter, fixed draw), and the
    window reader (the read slice, missing traces, a hash or start-time mismatch stops)."""
    import hashlib
    import pytest
    R = _gcal_run()
    st = R.HN_STATIONS
    ev = []
    for k in range(300):
        i = f"jma:2012090{3 + k % 7}{k:08d}"
        ev.append({"id": i, "t": 1.3466e9 + 200 * k, "lat": 35.0, "lon": 137.0, "dep": 5.0, "mag": 1.0,
                   "snr_med": 9.0, "split": R.d3_split(i), "picks": {s: {"P": 1.0, "S": 2.0} for s in st[:3]}})
    ev[0]["picks"] = {s: {"P": 1.0} for s in st[:5]}                 # 5 picks: out
    ev[1]["picks"]["XXXX"] = {"P": 1.0}                              # foreign station does not count: still 6
    ex = [ev[2]["t"] + 0.4]
    s1, n1 = R.hinet_sample(ev, ex, n=40)
    s2, _ = R.hinet_sample(ev, ex, n=40)
    gc = [e for e in ev if e["split"] == "gcal"]
    drop = {ev[0]["id"], ev[2]["id"]} & {e["id"] for e in gc}
    assert n1 == len(gc) - len(drop) and len(s1) == 40 and s1 == s2
    assert all(e["split"] == "gcal" for e in s1) and not drop & {e["id"] for e in s1}
    bad = [dict(e) for e in ev]
    j = next(k for k, e in enumerate(bad) if e["split"] == "v3")
    bad[j]["split"] = "gcal"
    with pytest.raises(SystemExit):
        R.hinet_sample(bad, ex, n=40)
    # window reader
    e = s1[0]
    t0w = e["t"] + R.HN_WIN0
    (tmp_path / "win").mkdir()
    data = np.arange(7 * 3 * 15000, dtype=float).reshape(7, 3, 15000)
    data[4, 1, 3100] = np.nan                                         # one incomplete station
    f = tmp_path / "win" / f"win_{int(round(t0w))}.npz"
    np.savez_compressed(f, data=data, t0=t0w, codes=np.array(st), unit="nm/s")
    listed = {f.name: hashlib.sha256(f.read_bytes()).hexdigest()}
    seg, have = R.hinet_window(tmp_path, e, listed)
    k0 = int(round((-R.WIN[0] - R.HN_WIN0) * 100))
    assert seg.shape == (7, 3, 9000) and np.allclose(seg[0], R.hinet_match_tune(data[0, :, k0:k0 + 9000]))
    assert not seg[4].any()                                           # incomplete station: zeros
    assert list(have) == [True] * 4 + [False] + [True] * 2 and np.isfinite(seg).all()
    with pytest.raises(SystemExit):                                   # hash mismatch
        R.hinet_window(tmp_path, e, {f.name: "0" * 64})
    np.savez_compressed(f, data=data, t0=t0w, codes=np.array(st))           # no unit field
    with pytest.raises(SystemExit):
        R.hinet_window(tmp_path, e, {f.name: hashlib.sha256(f.read_bytes()).hexdigest()})
    np.savez_compressed(f, data=data, t0=t0w, codes=np.array(st), unit="counts")
    with pytest.raises(SystemExit):
        R.hinet_window(tmp_path, e, {f.name: hashlib.sha256(f.read_bytes()).hexdigest()})
    np.savez_compressed(f, data=data, t0=t0w + 1.0, codes=np.array(st), unit="nm/s")
    with pytest.raises(SystemExit):                                   # start time differs
        R.hinet_window(tmp_path, e, {f.name: hashlib.sha256(f.read_bytes()).hexdigest()})
    assert R.hinet_window(tmp_path, dict(e, t=e["t"] + 7.0), listed) == (None, None)   # no file: skipped


def test_hinet_tune_band_match():
    """card 16.2: the new windows get the tune record's band (zero-phase 4-pole 2-8 Hz): a 4 Hz tone passes with gain
    ~1 and no lag, a 0.5 Hz and a 20 Hz tone are cut; the unit is kept (no scaling in band)."""
    R = _gcal_run()
    t = np.arange(9000) / 100.0
    def gain(f):
        y = R.hinet_match_tune(np.sin(2 * np.pi * f * t)[None])[0][1000:-1000]
        return np.std(y) / np.std(np.sin(2 * np.pi * f * t)[1000:-1000])
    assert abs(gain(4.0) - 1.0) < 0.05 and gain(0.5) < 0.01 and gain(20.0) < 0.05
    from scipy.signal import butter, sosfreqz                       # the transfer measured on the tune (ATLAS-0)
    sos = butter(R.HN_TUNE_BAND[2], R.HN_TUNE_BAND[:2], btype="band", fs=100.0, output="sos")
    h2 = np.abs(sosfreqz(sos, worN=[1.95, 8.0], fs=100.0)[1]) ** 2  # zero phase: |H|^2
    assert abs(h2[0] - 0.41) <= 0.02 and abs(h2[1] - 0.50) <= 0.02
    x = np.sin(2 * np.pi * 4.0 * t)
    y = R.hinet_match_tune(x[None])[0]
    assert np.argmax(np.correlate(y[1000:-1000], x[1000:-1000], "full")) == 6999        # zero lag


def test_excluded_rows():
    """p1_cal_card §16: rows of an excluded (station, phase) in the 6 ns operator order (P block, then S block)."""
    import pytest
    from ttmt.gcal import excluded_rows
    names = ["A", "B", "C"]
    assert excluded_rows(names, [("B", "S")]) == [12, 13, 14]
    assert excluded_rows(names, [("A", "P"), ("C", "S")]) == [0, 1, 2, 15, 16, 17]
    assert excluded_rows(names, []) == []
    for bad in ([("D", "S")], [("A", "X")]):
        with pytest.raises(ValueError):
            excluded_rows(names, bad)
