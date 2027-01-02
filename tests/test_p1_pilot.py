"""Runner of pilot P1 (ttmt.p1.pilot): known-truth tests on a small fake tuning world written to disk in the
manifest format of ttmt.associate.records (rules 39 and 40).

World: two datasets (8 stations "ridgecrest_2019", 6 stations "hinet_2012"), 1 h records, each with 4 close pairs
(origins 0.4 s apart at one place: regime T) and 4 isolated events 40 s apart (regime iso), arrivals from a
homogeneous medium. Methods are injected: an oracle arm that detects every catalogued event, a "weak" comparator that
detects the isolated events and only the first event of each pair, plus false detections at low score.

Positive controls: the oracle arm beats the weak comparator in T (dT > 0, interval above 0) with dC >= 0; control 1
passes when the frozen numbers are those of the same comparator re-run.
Negative controls: an arm that copies the comparator gives dT = dC = 0 exactly (interval [0, 0]); control 1 fails when
a frozen number differs in the 6th decimal, and then nothing else is read. Control 5 both ways: it passes for the
weak comparator (its duplicates gain nothing in T), and it reports the gain of a comparator that puts one detection
at the midpoint of each pair (no hit), whose duplicates, half the separation either side, land on both events.
Plumbing: smoke selection (first five k = 8 by name), resumability (a second run calls nothing; another key stops),
refusal of frozen ArmDConfig overrides, calibration-file subsetting, and the real arm D on one generated record.
"""
import json
import os

import numpy as np
import pytest

from ttmt.associate import pickers
from ttmt.associate import records as R
from ttmt.atlas.schema import Detections, Truth
from ttmt.p1 import pilot as P

VP, VS = 6.0, 3.5
DUR = 3600.0                                       # 1 h per record: budget 30 false detections each


def _truth(rng, STA):
    t, xyz = [], []
    for j in range(4):                                             # close pairs (T)
        x = np.r_[rng.uniform(-5, 5, 2), 8.0]
        t0 = 20.0 + 40.0 * j
        t += [t0, t0 + 0.4]
        xyz += [x, x + np.r_[0.3, 0.0, 0.0]]
    for j in range(4):                                             # isolated (iso)
        t.append(180.0 + 30.0 * j)
        xyz.append(np.r_[rng.uniform(-5, 5, 2), 8.0])
    t, xyz = np.array(t), np.array(xyz)
    d = np.linalg.norm(xyz[:, None, :] - STA[None], axis=-1)
    arr = np.stack([t[:, None] + d / VP, t[:, None] + d / VS], -1)
    m = len(t)
    pair = np.r_[np.repeat(np.arange(4), 2), -np.ones(4, int)]
    return Truth(np.arange(m), t, xyz, np.full(m, 2.0), arr, np.full((m, len(STA)), 10.0), 0.0, DUR,
                 np.ones(m, bool), pair, np.full(m, np.nan), arr.copy())


def _write_set(root, set_id, dataset, ns, labels, ks, rng):
    d = os.path.join(root, set_id)
    os.makedirs(d, exist_ok=True)
    STA = np.c_[rng.uniform(-15, 15, (ns, 2)), np.zeros(ns)]
    codes = [f"{set_id[:2].upper()}{i}" for i in range(ns)]
    recs = []
    for lab in labels:
        tr = _truth(rng, STA)
        R.save_truth(os.path.join(d, f"truth_{lab}.npz"), tr)
        pickers.save_probabilities(os.path.join(d, f"prob_{lab}.npz"), np.zeros((ns, 10, 2), np.float32), 0.01, 0.0,
                                   codes, "PhaseNet", "original")
        for k in ks:
            recs.append({"name": R.run_name(lab, k), "partition": "tune", "truth": f"truth_{lab}.npz", "k": k,
                         "stations": {"code": codes, "xyz": STA.tolist()}, "subsets": [list(range(k))] * len(tr.t),
                         "centroid": [0.0, 0.0], "block_edges": [0.0, DUR], "stratum": 0,
                         "prob": {"original": f"prob_{lab}.npz"}, "velocity": R.VELOCITY[dataset],
                         "dataset": dataset, "set_id": set_id, "label": lab})
    p = os.path.join(d, "tune_phasenet.json")
    json.dump({"set_id": set_id, "records": recs}, open(p, "w"))
    return p


@pytest.fixture()
def world(tmp_path):
    rng = np.random.default_rng(20270102)
    m1 = _write_set(str(tmp_path), "ss_rc", "ridgecrest_2019", 8, [f"r{i}" for i in range(6)], (4, 8), rng)
    m2 = _write_set(str(tmp_path), "ss_hn", "hinet_2012", 6, [f"h{i}" for i in range(3)], (4, 6), rng)
    return dict(root=str(tmp_path), manifests=[m1, m2], records=P.load_records([m1, m2]))


def _oracle(truth, idx=None, s=10.0):
    idx = np.arange(truth.n_events) if idx is None else np.asarray(idx, int)
    return truth.t[idx], truth.xyz[idx], np.full(len(idx), s)


def _with_false(truth, t, x, s, rng_seed):
    rng = np.random.default_rng(rng_seed)
    tf = rng.uniform(0, DUR, 3)
    return Detections(np.r_[t, tf], np.r_[x, np.c_[rng.uniform(30, 40, (3, 2)), np.full(3, 5.0)]],
                      np.r_[s, np.full(3, 0.5)])


def _weak(truth, seed=1):
    keep = [e for e in range(truth.n_events) if truth.pair[e] < 0 or e % 2 == 0]
    return _with_false(truth, *_oracle(truth, keep, 5.0), seed)


def _weak_runner(method):
    return lambda cfg, rec: _weak(rec.truth, seed=int(cfg.get("seed", 1)))


def _cells(tmp, name="cells.json", primary="D-a", cells=("D-a",), overrides=None):
    d = {"cells": [{"name": c, "primary": c == primary,
                    "datasets": {ds: {"overrides": dict(overrides or {}), "terms": None}
                                 for ds in ("ridgecrest_2019", "hinet_2012")}} for c in cells]}
    p = os.path.join(tmp, name)
    json.dump(d, open(p, "w"))
    return P.load_cells(p)


def _cells_multi(tmp):
    """the shape of amendment 2: a Ridgecrest-only primary and cells that also read Hi-net, with a contrast."""
    both = {ds: {"overrides": {}, "terms": None} for ds in ("ridgecrest_2019", "hinet_2012")}
    d = {"cells": [{"name": "P-rc", "primary": True, "datasets": {"ridgecrest_2019": {"overrides": {}, "terms": None}}},
                   {"name": "Q-both", "primary": False, "datasets": both}],
         "contrasts": [["P-rc", "Q-both"]]}
    p = os.path.join(tmp, "cells_multi.json")
    json.dump(d, open(p, "w"))
    return P.load_cells(p)


def _frozen(tmp, recs, name="fake+weak_a6", tweak=0.0):
    from ttmt.associate import tune as TU
    obj, rT, rC, *_ = TU.objective([r for _a, _m, r in recs], [_weak(r.truth) for _a, _m, r in recs])
    p = os.path.join(tmp, name + ".json")
    json.dump({"method": "fake+weak", "params": {"seed": 1}, "objective": round(obj, 6),
               "recall_T": round(rT + tweak, 6), "recall_C": round(rC, 6)}, open(p, "w"))
    return p


def _arm_runner(kind, calls=None):
    def run(raw, mdir, reader, weights, terms, cfg, arm):
        if calls is not None:
            calls.append(raw["name"])
        tr = reader.truth(raw["label"])
        if kind == "oracle":
            det = _with_false(tr, *_oracle(tr), 7)
        else:
            det = _weak(tr)
        det.meta.update(window_scores=[[20.0] * 6, [0.01] * 6, [20.0]], record=raw["name"])
        return det, arm
    return run


class _Reader:
    def __init__(self, recs):
        self.by = {a["label"]: r.truth for a, _m, r in recs}

    def truth(self, label):
        return self.by[label]


def _run(world, kind, cells, tmp, frozen_tweak=0.0, smoke=False, calls=None, **kw):
    recs = world["records"]
    fp = _frozen(tmp, recs, tweak=frozen_tweak)
    store = P.Store(os.path.join(tmp, "out"))
    frozen, dets = P.run_comparators([fp], recs, {}, store, world["root"], log=lambda m: None, runner_of=_weak_runner)
    sm = P.select(recs, P.smoke_names(recs))
    run_recs = sm if smoke else recs
    dets.update(P.run_arm(cells, run_recs, lambda sid: _Reader(recs), store, world["root"], "test",
                          log=lambda m: None, run_record=_arm_runner(kind, calls)))
    return P.score(cells, recs, run_recs, dets, frozen, list(frozen), smoke, sm, n_boot=200, seed=1, **kw)


def test_smoke_selection_is_the_first_five_k8_by_name(world):
    assert P.smoke_names(world["records"]) == [f"r{i}__k8" for i in range(5)]


def test_positive_oracle_arm_beats_the_weak_comparator(world, tmp_path):
    rep = _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path))
    assert rep["control1_passes"], rep["control1"]
    dT, dC = rep["cells"]["D-a"]["delta_T"], rep["cells"]["D-a"]["delta_C"]
    assert dT["diff"] > 0.3 and dT["lo"] > 0, dT
    assert dC["diff"] >= 0, dC
    assert rep["recalls"]["D-a"]["recall_T"] == 1.0
    assert rep["control4"]["D-a"]["passes"] and rep["validity"]["noninferiority_C"]
    assert rep["loss_table_primary"]["T"]["hit"] == rep["recalls"]["D-a"]["n_T"]


def test_negative_copy_of_the_comparator_gives_zero(world, tmp_path):
    rep = _run(world, "copy", _cells(str(tmp_path)), str(tmp_path))
    for k in ("delta_T", "delta_C"):
        v = rep["cells"]["D-a"][k]
        assert v["diff"] == 0.0 and v["lo"] == 0.0 and v["hi"] == 0.0 and v["only_a"] == v["only_b"] == 0, v
    assert rep["loss_table_primary"]["T"]["resolution"] + rep["loss_table_primary"]["T"]["budget"] + \
        rep["loss_table_primary"]["T"]["proposal"] == rep["recalls"]["D-a"]["n_T"] // 2


def test_negative_control1_fails_on_a_changed_frozen_number(world, tmp_path):
    rep = _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path), frozen_tweak=1e-6)
    assert not rep["control1_passes"] and "stop" in rep and "cells" not in rep


def _mid(truth):
    """one detection at the midpoint (time and place) of each pair, and every isolated event."""
    t, x = [], []
    for p in range(4):
        e = np.flatnonzero(truth.pair == p)
        t.append(truth.t[e].mean())
        x.append(truth.xyz[e].mean(0))
    iso = np.flatnonzero(truth.pair < 0)
    return Detections(np.r_[t, truth.t[iso]], np.r_[x, truth.xyz[iso]], np.full(4 + len(iso), 5.0))


def test_duplicator_control_passes_when_duplicates_do_not_gain(world, tmp_path):
    rep = _run(world, "copy", _cells(str(tmp_path)), str(tmp_path))
    assert not rep["control5"]["broken"] and rep["control5"]["passes"], rep["control5"]


def test_duplicator_control_flags_duplicates_that_gain(world):
    """a comparator whose pair detection sits at the pair's midpoint hits neither event (LOC+T-V dominance); its
    duplicates, half the separation either side, land on both: control 5 must report the gain."""
    recs = world["records"]
    dets = {m: {r.name: _mid(r.truth) for _a, _m, r in recs} for m in ("arm", "comp")}
    c5 = P.control5(recs, dets, "arm", "comp")
    assert c5["broken"] and not c5["passes"] and c5["diff"] > 0, c5


def test_smoke_run_reads_no_zone(world, tmp_path):
    rep = _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path), smoke=True)
    assert len(rep["records"]) == 5 and rep["reading"].startswith("smoke run")
    assert rep["control7"]["D-a"] == {f"r{i}__k8": 1 for i in range(5)}  # only the full window scored above thr


def test_resumable_and_key_checked(world, tmp_path):
    calls = []
    cells = _cells(str(tmp_path))
    _run(world, "oracle", cells, str(tmp_path), calls=calls)
    n = len(calls)
    assert n == len(world["records"])
    _run(world, "oracle", cells, str(tmp_path), calls=calls)
    assert len(calls) == n                                           # nothing recomputed
    other = _cells(str(tmp_path), name="cells2.json", overrides={"operator": "ray"})
    with pytest.raises(RuntimeError, match="another key"):
        _run(world, "oracle", other, str(tmp_path), calls=calls)


def test_every_method_reads_the_same_probability_files(world, tmp_path):
    _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path))
    store = P.Store(os.path.join(str(tmp_path), "out"))
    names = [r.name for _a, _m, r in world["records"]]
    sh = P.same_probabilities(store, ["fake+weak_a6", "D-a"], names)
    assert set(sh) == set(names) and all(len(v) == 64 for v in sh.values())
    pj = store._paths("D-a", names[0])[1]                              # an arm result made from another file
    side = json.load(open(pj))
    side["key"]["prob_sha256"] = "0" * 64
    json.dump(side, open(pj, "w"))
    with pytest.raises(RuntimeError, match="other picker probabilities"):
        P.same_probabilities(store, ["fake+weak_a6", "D-a"], names)


def test_probability_files_checked_against_the_registered_manifest(world, tmp_path):
    import hashlib
    files = {}
    for raw, mdir, _r in world["records"]:
        p = os.path.join(mdir, raw["prob"]["original"])
        files[f"{os.path.basename(mdir)}/{raw['prob']['original']}"] = {
            "sha256": hashlib.sha256(open(p, "rb").read()).hexdigest(), "bytes": os.path.getsize(p)}
    mp = os.path.join(str(tmp_path), "pm.json")
    json.dump({"files": files}, open(mp, "w"))
    assert P.check_prob_manifest(world["records"], mp) == 9                # 6 + 3 realisations
    k = next(iter(files))
    files[k]["sha256"] = "0" * 64
    json.dump({"files": files}, open(mp, "w"))
    with pytest.raises(RuntimeError, match="differs"):
        P.check_prob_manifest(world["records"], mp)
    del files[k]
    json.dump({"files": files}, open(mp, "w"))
    with pytest.raises(RuntimeError, match="not in the registered"):
        P.check_prob_manifest(world["records"], mp)


def test_primary_on_its_datasets_and_cells_compared_on_the_same_records(world, tmp_path):
    calls = []
    rep = _run(world, "oracle", _cells_multi(str(tmp_path)), str(tmp_path), calls=calls)
    rc = [r.name for a, _m, r in world["records"] if a["dataset"] == "ridgecrest_2019"]
    assert rep["primary_records"] == rc and rep["cells"]["P-rc"]["delta_T"]["n"] == 12 * 8
    assert len(calls) == len(rc) + len(world["records"])              # the primary skips the Hi-net records
    assert rep["cells"]["Q-both"]["delta_T"]["n"] == 12 * 8          # read on the primary's records
    assert set(rep["per_dataset"]["Q-both"]) == {"ridgecrest_2019", "hinet_2012"}
    assert rep["per_dataset"]["Q-both"]["hinet_2012"]["delta_T"]["n"] == 6 * 8
    c = rep["contrasts"]["P-rc - Q-both"]["T"]
    assert c["diff"] == 0.0 and c["lo"] == 0.0 == c["hi"]              # two identical oracle cells
    b = rep["best_of_cells"]
    assert b["diff"] == rep["cells"]["P-rc"]["delta_T"]["diff"] and b["optimism"] == 0.0
    assert b["cells"] == ["P-rc", "Q-both"]


def test_best_reselected_per_replicate(world, tmp_path):
    recs = world["records"]
    f1 = _frozen(str(tmp_path), recs, name="fake+weak_a6")
    f2 = _frozen(str(tmp_path), recs, name="fake+weak2_a6")
    store = P.Store(os.path.join(str(tmp_path), "out"))
    frozen, dets = P.run_comparators([f1, f2], recs, {}, store, world["root"], log=lambda m: None,
                                     runner_of=_weak_runner)
    cells = _cells(str(tmp_path))
    sm = P.select(recs, P.smoke_names(recs))
    dets.update(P.run_arm(cells, recs, lambda sid: _Reader(recs), store, world["root"], "test", log=lambda m: None,
                          run_record=_arm_runner("oracle")))
    rep = P.score(cells, recs, recs, dets, frozen, list(frozen), False, sm, n_boot=100, seed=1)
    r = rep["primary_vs_best_reselected"]                          # two identical comparators: same as fixed best
    assert r["diff"] == rep["cells"]["D-a"]["delta_T"]["diff"] and r["lo"] <= r["diff"] <= r["hi"]


def test_snr_bands_split_the_targets(world, tmp_path):
    rep = _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path))
    b = rep["snr_bands"]                                              # every fake event has SNR 10
    assert b["snr<=5_n"] == {"T": 0, "C": 0} and b["snr>5_n"]["T"] == rep["cells"]["D-a"]["delta_T"]["n"]
    assert b["snr>5"]["D-a"]["T"]["diff"] == rep["cells"]["D-a"]["delta_T"]["diff"] and b["snr<=5"] == {}


def test_a_cell_must_cover_the_primary_datasets(tmp_path):
    d = {"cells": [{"name": "A", "primary": True, "datasets": {"x": {}, "y": {}}},
                   {"name": "B", "primary": False, "datasets": {"x": {}}}]}
    p = os.path.join(str(tmp_path), "c.json")
    json.dump(d, open(p, "w"))
    with pytest.raises(ValueError, match="does not cover"):
        P.load_cells(p)


def test_hinet_check_record_is_the_first_of_the_largest_k(world):
    assert P.hinet_check_name(world["records"]) == "h0__k6"


def test_frozen_fields_cannot_be_overridden(tmp_path):
    with pytest.raises(ValueError, match="frozen ArmDConfig"):
        _cells(str(tmp_path), overrides={"kmax": 4})
    with pytest.raises(ValueError, match="exactly one cell"):
        _cells(str(tmp_path), primary="none")


def test_subset_gcal_rows_and_delays(tmp_path):
    ns = 11
    st = [f"S{i}" for i in range(ns)]
    c4 = np.repeat(np.arange(2 * ns, dtype=float) + 1, 3)
    dl = np.c_[np.arange(ns) * 0.1, np.arange(ns) * -0.1]
    c4[3 * ns + 3 * 7:3 * ns + 3 * 7 + 3] = 0.0                     # S of S7 excluded
    p = os.path.join(str(tmp_path), "cal.json")
    json.dump({"c4": c4.tolist(), "p3": [1, 1, 1, 1], "delays": dl.tolist(), "matched_fc": 2.0, "stations": st,
               "not_p1_targets": True, "calibration_events": "test", "excluded": [["S7", "S"]],
               "delay_exempt": [["S6", "S"]]}, open(p, "w"))
    codes = ["S7", "S2", "S10", "S0"]
    q = P.subset_gcal(p, codes, str(tmp_path / "d"))
    d = json.load(open(q))
    idx = [7, 2, 10, 0]
    want = np.r_[np.repeat(np.array(idx) + 1.0, 3), np.repeat(np.array(idx) + ns + 1.0, 3)]
    want[3 * 4:3 * 4 + 3] = 0.0
    assert np.array_equal(d["c4"], want) and np.allclose(d["delays"], dl[idx]) and d["stations"] == codes
    assert d["excluded"] == [["S7", "S"]] and d["delay_exempt"] == [] and len(d["parent_sha256"]) == 64
    assert P.subset_gcal(p, codes, str(tmp_path / "d")) == q              # idempotent
    with pytest.raises(ValueError):
        P.subset_gcal(p, ["S1", "X"], str(tmp_path / "d"))
    try:
        from ttmt.p1.arm_d import load_gcal
    except ImportError:
        return
    assert load_gcal(q, 4)["stations"] == codes


def test_real_arm_d_on_one_generated_record(tmp_path):
    """wiring of the real run_tuning_record through the runner and the store: the three isolated sources of the arm
    D known-truth record are hit under the pilot's scoring (small lattice as in tests/test_p1_arm_d.py)."""
    import importlib.util

    from ttmt.p1.arm_d import run_tuning_record
    from ttmt.synth.realdata import pred_model
    spec = importlib.util.spec_from_file_location("tad", os.path.join(os.path.dirname(__file__), "test_p1_arm_d.py"))
    tad = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tad)
    rng = np.random.default_rng(tad.SEED)
    STA = tad._network(rng)
    model = pred_model("ridgecrest_2019")
    src = tad._sources(rng)
    raw, prob = tad._record(rng, STA, model, src)
    ns = len(STA)
    codes = [f"S{i}" for i in range(ns)]
    t = np.array([s[1] for s in src])
    xyz = np.array([s[0] for s in src])
    arr = np.stack([np.stack([tau + tad._onsets(s, STA, model)[b] for b in range(2)], -1) for s, tau in src])
    tr = Truth(np.arange(3), t, xyz, np.full(3, 2.0), arr, np.full((3, ns), 12.0), 0.0, tad.DUR, np.ones(3, bool),
               -np.ones(3, int), np.full(3, np.nan), arr.copy())
    d = str(tmp_path)
    R.save_truth(os.path.join(d, "truth_x.npz"), tr)
    pickers.save_probabilities(os.path.join(d, "prob_x.npz"), prob.astype(np.float32), 1.0 / tad.FS, 0.0, codes,
                               "PhaseNet", "original")
    rec = {"name": "x__k6", "partition": "tune", "truth": "truth_x.npz", "k": 6,
           "stations": {"code": codes, "xyz": STA.tolist()}, "subsets": [list(range(ns))] * 3, "centroid": [0, 0],
           "block_edges": [0.0, tad.DUR], "stratum": 0, "prob": {"original": "prob_x.npz"},
           "velocity": "hadley_kanamori", "dataset": "ridgecrest_2019", "set_id": "ss_x", "label": "x"}
    mp = os.path.join(d, "tune_phasenet.json")
    json.dump({"records": [rec]}, open(mp, "w"))
    recs = P.load_records([mp])

    class Reader:
        set_id, partition = "ss_x", "tune"

        def truth(self, lab):
            return tr

        def data(self, lab):
            return raw

    def small(raw_, mdir, reader, weights, terms, cfg, arm):
        return run_tuning_record(raw_, mdir, reader, weights=weights, terms=terms, cfg=tad.CFG, arm=arm)

    cells = _cells(d)
    store = P.Store(os.path.join(d, "out"))
    dets = P.run_arm(cells, recs, lambda sid: Reader(), store, d, "test", log=lambda m: None, run_record=small)
    pool, _ = P.build_pool(recs, dets)
    got = P.F.hits(pool, "D-a", 1e9)                                 # every detection emitted
    assert got.sum() == 3, (dets["D-a"]["x__k6"].t, dets["D-a"]["x__k6"].xyz)


def test_subset_of_v4x_spans_the_same_operator(tmp_path):
    """with the GCAL operator code (branch p1/operador-senal) and V4x present: for every Ridgecrest tuning subset,
    the operator of the cut file equals the full file's rows of those stations times one constant (the attenuation
    law's RMS normalisation), so the span, and S_mt, are unchanged; delays are the full file's."""
    arm = pytest.importorskip("ttmt.p1.arm_d")
    if not hasattr(arm, "gcal_operator"):
        pytest.skip("GCAL operator not in this code")
    from ttmt.associate.records import subsets
    from ttmt.synth.realdata import pred_model
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    v4x = os.path.join(root, "experiments/exploratory/GCAL/diag/s176/V4x.cal.json")
    if not os.path.exists(v4x):
        pytest.skip("V4x not in this checkout")
    man = json.load(open(os.path.join(root, "data/manifests/synth/ss_ridgecrest_2019_egf_v1.json")))
    codes, xyz = man["stations"], np.asarray(man["xyz"], float)
    full, model = arm.load_gcal(v4x, len(codes)), pred_model("ridgecrest_2019")
    x = xyz.mean(0) + np.r_[2.0, 3.0, 8.0]
    Gf = arm.gcal_operator(x, xyz, model, arm.travel_times(x[None], xyz, model)[0], full)
    ns = len(codes)
    for k, v in subsets(xyz, codes).items():
        cs = [codes[i] for i in v]
        cut = arm.load_gcal(P.subset_gcal(v4x, cs, str(tmp_path)), len(v))
        if P._arm_cuts_gcal():                                       # the arm's own cut gives the same file rows
            own = arm.load_gcal(v4x, len(v), cs)
            assert np.array_equal(own["c4"], cut["c4"]) and np.array_equal(own["delays"], cut["delays"]), k
        Gs = arm.gcal_operator(x, xyz[v], model, arm.travel_times(x[None], xyz[v], model)[0], cut)
        rows = np.r_[[3 * i + j for i in v for j in range(3)], [3 * ns + 3 * i + j for i in v for j in range(3)]]
        ref = Gf[rows]
        nz = np.abs(ref) > 1e-9 * np.abs(ref).max()
        r = Gs[nz] / ref[nz]
        assert np.allclose(r, r[0], rtol=1e-9), k
        assert np.allclose(Gs[~nz], 0.0, atol=1e-9 * np.abs(ref).max()), k
        assert np.allclose(cut["delays"], full["delays"][v]), k


def test_count_power_counts_the_fake_world(world):
    import importlib.util
    spec = importlib.util.spec_from_file_location("cp", os.path.join(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))), "experiments/exploratory/P1/count_power.py"))
    cp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cp)
    c = cp.counts(world["records"])
    assert c["all"]["T"] == 18 * 8 and c["all"]["C"] == 18 * 4 == c["all"]["iso"]
    assert c["ridgecrest_2019"]["T"] == 12 * 8 and c["hinet_2012/k6"]["T"] == 3 * 8 and c["hinet_2012"]["records"] == 6
    row = next(r for r in cp.power(223) if r["p_d"] == 0.3 and r["deff"] == 1.0)
    assert abs(row["se"] - 0.0367) < 1e-3 and abs(row["P(est>=0.05|0.10)"] - 0.91) < 0.01   # the card's numbers
    assert abs(next(r for r in cp.power(223) if r["p_d"] == 0.3 and r["deff"] == 1.0)["P(est>0.02|0.05)"] - 0.79) < 0.01


def test_eqnet2_reads_stage1_scores_not_probabilities(world, tmp_path):
    recs = world["records"]
    tmp = str(tmp_path)
    fp = os.path.join(tmp, "eqnet2_a5.json")
    json.dump({"method": "eqnet2", "params": {"wf_threshold": 0.5}}, open(fp, "w"))
    scores, seen = {}, []
    for _a, _m, r in recs:
        sp = os.path.join(tmp, f"eqnet2_{r.name}.npz")
        open(sp, "wb").write(r.name.encode())
        scores[r.name] = sp

    def runner_of(method):
        assert method == "eqnet2"

        def run(cfg, rec):
            seen.append((rec.data["eqnet2"], rec.data.get("terms")))
            return _weak(rec.truth)
        return run
    store = P.Store(os.path.join(tmp, "out"))
    terms = {a["dataset"]: "some_terms.json" for a, _m, _r in recs}          # never applied to EQNet2
    P.run_comparators([fp], recs, terms, store, world["root"], log=lambda m: None, runner_of=runner_of,
                      eqnet2_scores=scores)
    assert [s for s, _t in seen] == [scores[r.name] for _a, _m, r in recs] and all(t is None for _s, t in seen)
    names = [r.name for _a, _m, r in recs]
    key = json.load(open(store._paths("eqnet2_a5", names[0])[1]))["key"]
    assert len(key["stage1_sha256"]) == 64 and "prob_sha256" not in key and key["terms_sha256"] is None
    _run(world, "oracle", _cells(tmp), tmp)                                  # picker methods in the same store
    assert set(P.same_probabilities(store, ["eqnet2_a5", "fake+weak_a6", "D-a"], names)) == set(names)
    with pytest.raises(RuntimeError, match="no stored EQNet2"):
        P.run_comparators([fp], recs, {}, P.Store(os.path.join(tmp, "o2")), world["root"], log=lambda m: None,
                          runner_of=runner_of, eqnet2_scores={})
    mp = os.path.join(tmp, "tune_eqnet2.json")
    json.dump({"records": [{"name": n, "eqnet2": os.path.basename(scores[n])} for n in names]}, open(mp, "w"))
    assert P.load_eqnet2_scores([mp]) == scores


def test_best_comparator_ties_go_to_the_higher_tuning_objective():
    rows = {"a": {"recall_T": 0.3}, "b": {"recall_T": 0.3}, "c": {"recall_T": 0.2}}
    assert P.best_comparator(rows, ["a", "b", "c"]) == "a"                        # no objective: name order
    assert P.best_comparator(rows, ["a", "b", "c"], {"a": 0.28, "b": 0.29, "c": 0.5}) == "b"
    assert P.best_comparator(rows, ["a", "c"], {"a": 0.1, "c": 0.9}) == "a"      # recall_T first


def test_registered_comparators_fixed_and_all_eligible(world, tmp_path):
    import hashlib
    tmp = str(tmp_path)
    fa, fb = os.path.join(tmp, "ca.json"), os.path.join(tmp, "cb.json")
    open(fa, "w").write("{}")
    open(fb, "w").write("{ }")
    sha = {f: hashlib.sha256(open(f, "rb").read()).hexdigest() for f in (fa, fb)}
    cells = {"comparators": {"files": {"ca": {"path": fa, "sha256": sha[fa]}, "cb": {"path": fb, "sha256": sha[fb]}}}}
    assert P.check_comparators(cells, [fa, fb], [], world["root"]) == ["ca", "cb"]
    with pytest.raises(RuntimeError, match="not-eligible"):
        P.check_comparators(cells, [fa, fb], ["cb"], world["root"])
    with pytest.raises(RuntimeError, match="not the registered"):
        P.check_comparators(cells, [fa], [], world["root"])                 # one missing
    open(fb, "w").write("{}\n")
    with pytest.raises(RuntimeError, match="sha256"):
        P.check_comparators(cells, [fa, fb], [], world["root"])
    assert P.check_comparators({}, [fa, fb], ["cb"], world["root"]) == ["ca"]  # no registered list: as before


def test_full_run_needs_a_passing_smoke_report(tmp_path):
    meta = {"run": "smoke", "code": "c1", "cells_sha256": "s", "partition": "p", "frozen_sha256": {"a": "x"},
            "prob_manifest_sha256": "m"}
    p = os.path.join(str(tmp_path), "report_smoke.json")
    json.dump({"run_meta": meta, "control1_passes": True, "smoke_passes": True}, open(p, "w"))
    full = dict(meta, run="full")
    assert len(P.check_smoke_report(p, full)) == 64
    with pytest.raises(RuntimeError, match="differs"):
        P.check_smoke_report(p, dict(full, cells_sha256="other"))
    json.dump({"run_meta": meta, "control1_passes": True, "smoke_passes": False}, open(p, "w"))
    with pytest.raises(RuntimeError, match="did not pass"):
        P.check_smoke_report(p, full)
    json.dump({"run_meta": dict(meta, run="full"), "control1_passes": True, "smoke_passes": True}, open(p, "w"))
    with pytest.raises(RuntimeError, match="not a smoke"):
        P.check_smoke_report(p, full)


def _coverage(sd, by_event=False, n=1000, seed=20270102, gain=0.6, fn="cr2"):
    """known truth for amendment 4: paired hits with a common difficulty per event, a difficulty per EGF source and a
    gain that varies by source (both sd on the logit scale); sizes of the 11 Ridgecrest sources with SNR_rec > 5
    (count_amend4_out.json). The truth is the population Δ over sources."""
    from scipy.special import expit
    sizes = [29, 17, 12, 11, 8, 5, 5, 5, 4, 3, 3]
    rng = np.random.default_rng(seed)
    g0 = np.random.default_rng(0)
    uu, vv = g0.normal(0, sd, 400000), g0.normal(0, sd, 400000)
    true = float((expit(-0.5 + gain + vv + uu) - expit(-0.5 + uu)).mean())
    src = np.repeat(np.arange(len(sizes)), sizes)
    ok = 0
    for _ in range(n):
        u, v = rng.normal(0, sd, len(sizes))[src], rng.normal(0, sd, len(sizes))[src]
        z = rng.random(len(src))
        a, b = z < expit(-0.5 + gain + v + u), z < expit(-0.5 + u)
        f = P.cr2_ik_diff if fn == "cr2" else P.jackknife_diff
        r = f(a, b, np.ones(len(src)), np.arange(len(src)) if by_event else src)
        ok += r["lo"] <= true <= r["hi"]
    return ok / n


def test_source_interval_covers_at_the_declared_rate():
    # amendment 4: >= 0.93 at nominal 0.95 over 1,000 simulated pilots, every source heterogeneity
    for seed in (20270102, 91):
        for sd in (0.0, 0.5, 1.0, 1.5):
            assert _coverage(sd, seed=seed) >= 0.93, (seed, sd)
    assert _coverage(1.0, by_event=True) < 0.90                     # negative: ignoring the sources under-covers
    assert _coverage(1.0, fn="jackknife") < 0.93                    # the jackknife with t(G - 1) falls short (recorded)


def test_jackknife_diff_basic():
    r = P.jackknife_diff([1, 1, 0, 0], [0, 0, 0, 0], [1, 1, 1, 1], ["a", "a", "b", "b"])
    assert r["diff"] == 0.5 and r["G"] == 2 and set(r["loo"]) == {"a", "b"}
    assert r["loo"] == {"a": 0.0, "b": 1.0} and r["se"] > 0
    assert np.isnan(P.jackknife_diff([1], [0], [1], ["a"])["se"])


def test_endpoint_without_the_low_snr_band_and_source_interval(world, tmp_path):
    recs = world["records"]
    snr = {r.name: np.where(np.arange(r.truth.n_events) % 3 == 0, 2.0, 20.0) for _a, _m, r in recs}
    src = {r.name: [f"s{e % 4}" for e in range(r.truth.n_events)] for _a, _m, r in recs}
    full = _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path))
    rep = _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path), snr_rec=snr, sources=src)
    ee = rep["endpoint_events"]
    assert ee["n_T"] < ee["n_T_all"] == full["endpoint_events"]["n_T"]             # the band is out of the endpoint
    assert rep["cells"]["D-a"]["delta_T"]["n"] == ee["n_T"]
    assert rep["recalls"]["D-a"]["n_T"] == ee["n_T"]                                # best chosen on the same events
    si = rep["primary_delta_T_by_source"]
    assert si["G"] == 4 and si["n"] == ee["n_T"] and si["lo"] <= si["diff"] <= si["hi"]
    assert si["diff"] > 0 and "jackknife" in si
    assert rep["reading_interval"].startswith("block bootstrap")           # until the owner approves CR2
    P.SOURCE_INTERVAL_DECIDES = True
    try:
        rep2 = _run(world, "oracle", _cells(str(tmp_path)), str(tmp_path), snr_rec=snr, sources=src)
    finally:
        P.SOURCE_INTERVAL_DECIDES = False
    assert rep2["reading_interval"].startswith("source-clustered")
    assert full["reading_interval"].startswith("block bootstrap")
    assert rep["snr_bands"]["definition"].startswith("SNR_rec")
