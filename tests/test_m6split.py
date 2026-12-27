"""Tests of ttmt.v2.m6split: the M6-SPLIT2b fix (review of PR #75). Both hypotheses refit their isolated events on
copies, so the master isolated fit is unchanged by the pair test, and converge_iso returns the RSS of its final state."""
import numpy as np

from test_m6 import _engine
from test_v2 import LAG_S, K, _q, _scene
from ttmt.v2 import m6, m6split as ms


def _setup():
    STA, _srcs, F = _scene(1, 0.0, 11)
    E = _engine(STA)
    lag = np.full((8, 2), LAG_S / K.dt)
    q = _q([F[0][2] - LAG_S], 8)
    Y = F[0][0]
    Yw = F[0][0] * 0.8
    aw = m6.adcg_loop(E, Yw, q, 1, lag, thr=None)
    for a in aw:
        a.update(anchor=a["T"].copy(), bound=np.full(a["T"].shape, 2.0), phi=np.zeros(E.ns), dl=np.zeros(E.ns))
    atoms = m6.adcg_loop(E, Y, q, 1, lag, thr=None)
    for a in atoms:
        a.update(anchor=a["T"].copy(), bound=np.full(a["T"].shape, 2.0), phi=np.zeros(E.ns), dl=np.zeros(E.ns))
    resp = ms._Resp(K)
    frames = ms.Frames(E.XN, E.STA)
    return E, Y, atoms, [(np.asarray(Yw, float), aw)], resp, frames


def _snap(iso):
    return [[(a["T"].copy(), a["m"].copy(), a["phi"].copy(), a["dl"].copy()) for a in aw] for _Yw, aw in iso]


def test_both_hypotheses_leave_the_master_isolated_fit_unchanged():
    E, Y, atoms, iso, resp, frames = _setup()
    dmax = ms.DMAX_S / K.dt
    before = _snap(iso)
    ms.free_one_event(Y, [], atoms[0], E.G, resp, frames, "station", dmax, iso=iso, converge=True)
    iso_t = ms.copy_iso(iso)
    trial = ms._copy_atoms(atoms)
    ms.joint_refit(Y, trial, E.G, resp, frames, "station", dmax, iso=iso_t)
    ms.converge_iso(iso_t, E.G, resp, frames)
    after = _snap(iso)
    for wb, wa in zip(before, after):
        for ab, aa in zip(wb, wa):
            for xb, xa in zip(ab, aa):
                assert np.array_equal(xb, xa)


def test_converge_iso_returns_the_rss_of_its_final_state():
    E, _Y, _atoms, iso, resp, frames = _setup()
    out = ms.converge_iso(iso, E.G, resp, frames)
    assert np.isclose(out, ms.iso_rss(iso, E.G, resp, frames), rtol=1e-12, atol=0)


def test_free_one_event_with_atom_start_nests_the_split_atom():
    """M6-SPLIT audit (23 Nov 2026): on noise-free data made by the split model itself, the free one-event alternative
    (a larger class) must fit at least as well as the atom; without atom_start its time search could stay at the
    unsplit optimum and fit much worse, which biased the pair gain upwards."""
    E, _Y, atoms, _iso, resp, frames = _setup()
    a = ms._copy_atoms(atoms)[0]
    a["anchor"], a["bound"] = a["T"].copy(), np.full(a["T"].shape, 2.0)
    r = np.random.default_rng(3)
    a["phi"], a["dl"] = r.uniform(0, np.pi, E.ns), r.uniform(0.05, 0.2, E.ns) / K.dt
    Y = ms.model([a], E.G, (E.ns, 3, _Y.shape[-1]), resp, frames)
    a0 = ms._copy_atoms([a])[0]
    a0["anchor"], a0["bound"] = a["anchor"], a["bound"]
    dmax = ms.DMAX_S / K.dt
    rss = ms.free_one_event(Y, [], a0, E.G, resp, frames, "fixed", dmax, atom_start=True)
    assert rss <= 1e-6 * float((Y * Y).sum())


def test_joint_time_search_recovers_a_known_splitting_noise_free():
    """M6-SPLIT-EST fix (JOINT_TS): noise-free events on grid nodes, matched pulse, the same splitting at every station
    for 4 events. The joint search of splitting and S block times recovers delta within 0.02 s at >= 7 of 8 stations;
    the alternation (times frozen at the unsplit optimum, then splitting) does not."""
    from ttmt.v2 import m6
    E, _Y, atoms, _iso, resp, frames = _setup()
    r = np.random.default_rng(11)
    phi, dl = r.uniform(0, np.pi, E.ns), r.uniform(0.08, 0.2, E.ns) / K.dt
    nt = _Y.shape[-1]
    windows = []
    for gi in [atoms[0]["gi"]] * 4:
        a = ms._copy_atoms(atoms)[0]
        a.update(gi=int(gi), m=r.normal(size=6), phi=phi.copy(), dl=dl.copy())
        Yw = ms.model([a], E.G, (E.ns, 3, nt), resp, frames)
        b = ms._copy_atoms([a])[0]
        b.update(phi=np.zeros(E.ns), dl=np.zeros(E.ns), anchor=a["T"].copy(), bound=np.full(a["T"].shape, 2.0))
        windows.append((Yw, [b]))
    dmax = ms.DMAX_S / K.dt
    res = {}
    for on in (False, True):
        iso = ms.copy_iso(windows)
        ms.JOINT_TS[0] = on
        try:
            for (Yw, aw) in iso:                     # start every event from its unsplit fit, as the loop does
                ms.fit_tensors(Yw, aw, E.G, resp, frames)
                ms.refine_block_times(Yw, aw, E.G, resp, frames)
            ms.joint_refit(np.zeros_like(windows[0][0]), [], E.G, resp, frames, "station", dmax, iso=iso)
        finally:
            ms.JOINT_TS[0] = False
        res[on] = int(np.sum(np.abs(iso[0][1][0]["dl"] - dl) * K.dt <= 0.02))
    assert res[True] >= 7, res
    assert res[False] < 7, res


def test_reacquire_repairs_a_gross_onset_misread_noise_free():
    """M6-SPLIT-EST2 fix: noise-free windows with a known splitting, one P onset misread by 1 s. The three-step
    estimate (estimate, re-acquire times, estimate) repairs it: its relative RSS is at least 10 times lower than the
    estimate alone, which is bounded to 2 samples around the misread."""
    E, _Y, atoms, _iso, resp, frames = _setup()
    r = np.random.default_rng(12)
    phi, dl = r.uniform(0, np.pi, E.ns), r.uniform(0.08, 0.2, E.ns) / K.dt
    nt = _Y.shape[-1]
    windows = []
    for w in range(4):
        a = ms._copy_atoms(atoms)[0]
        a.update(m=r.normal(size=6), phi=phi.copy(), dl=dl.copy())
        Yw = ms.model([a], E.G, (E.ns, 3, nt), resp, frames)
        b = ms._copy_atoms([a])[0]
        b.update(phi=np.zeros(E.ns), dl=np.zeros(E.ns), anchor=a["T"].copy(), bound=np.full(a["T"].shape, 2.0))
        if w == 0:
            b["T"][0, 3] += 16.0                                # P onset misread by 1 s at station 3
            b["anchor"] = b["T"].copy()
        windows.append((Yw, [b]))
    dmax = ms.DMAX_S / K.dt
    tot = sum(float((Yw * Yw).sum()) for Yw, _ in windows)
    res = {}
    for fix in (False, True):
        iso = ms.copy_iso(windows)
        ms.JOINT_TS[0], ms.TS_WIDE[0] = True, 8.0
        try:
            for (Yw, aw) in iso:
                ms.fit_tensors(Yw, aw, E.G, resp, frames)
            if fix:
                ms.estimate_iso_split(iso, E.G, resp, frames, dmax)
            else:
                ms.joint_refit(np.zeros_like(windows[0][0]), [], E.G, resp, frames, "station", dmax, iso=iso)
        finally:
            ms.JOINT_TS[0], ms.TS_WIDE[0] = False, 0.0
        res[fix] = ms.iso_rss(iso, E.G, resp, frames) / tot
    assert res[True] * 10 < res[False], res


def test_coarse_time_grid_only_inside_reacquire(monkeypatch):
    """review of 3eea917: with the fix off, a block bounded at 4 samples (bound_unread) takes the bounded search of
    every earlier run, never the coarse grid; the grid runs only inside reacquire_times, and the flag is restored."""
    E, Y, atoms, iso, resp, frames = _setup()
    calls = []
    orig = ms._coarse_bracket
    monkeypatch.setattr(ms, "_coarse_bracket", lambda *a: calls.append(1) or orig(*a))
    at = ms._copy_atoms(atoms)
    for a in at:
        a["bound"] = np.full(a["T"].shape, 4.0)
    ms.refine_block_times(Y, at, E.G, resp, frames)
    assert not calls and not ms.COARSE_T[0]
    ms.reacquire_times(ms.copy_iso(iso), E.G, resp, frames, wide=4.0, rounds=1)
    assert calls and not ms.COARSE_T[0]
