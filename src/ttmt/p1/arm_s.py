"""Arm S of pilot P1 (pre-P1 checklist item B3; `experiments/exploratory/P1/card.md`, "Our arms"): the detections of
the best comparator, unchanged, plus the M6 "one against two" test on each detection; a detection whose test passes
is replaced by its two atoms. Nothing else is added or removed.

Test of one comparator detection j (``split_one``), on the M0-whitened matched-filter window of arm D (same front
end, M0, engine and onset evidence: ``ttmt.p1.arm_d``):

1. Seeds. Every comparator detection whose origin falls in the window becomes an atom at the lattice node nearest
   to its location and the engine origin nearest to its time; block anchors at the onset read of the default v2
   reader at that (node, origin), else the prediction + lag (bounds 2 / 4 samples, as ``m6.adcg_loop``); all seeds
   are refitted jointly (``m6.joint_refit``).
2. Second atom. The best (node, origin) of the residual (as ``m6.select``) among the cells within ``near_km`` and
   ``near_s`` of seed j, excluding seed j's node and every cell within ``near_km`` and ``near_s`` of another seed
   (that one is the comparator's own second event, not a split of j).
3. Gain. Two-event fit (all seeds + the new atom, ``joint_refit``) against the one-event alternative of seed j with
   the other seeds refitted (``m6.free_one_event_joint``): gain = rss_one - rss_two, as in ``m6.adcg_loop``.
4. Split if gain > thr. Detection j is then replaced by the two atoms (node locations; origins on the engine grid
   corrected by the median offset of their refined block times, ``origin_shift``); both keep the
   comparator's score s_j, so the ranking of the comparator's detections is unchanged. Arm S is scored with s_j
   only: the gain decides the split and nothing else (it is not a score, and min(s, gain) is not used here). The
   gains go to meta.

``thr`` defaults to 23.8, the operating threshold of M6-CAL step 3 (near_km 10), the configuration the P1 card's
control 3 refers to. ``test=False`` returns the comparator's detections unchanged (control 2 of the card).
"""
from dataclasses import dataclass

import numpy as np

from ..atlas.schema import Detections
from ..kernel import LEGACY as KERNEL
from ..v2.loop import RANK_DEFAULT, default_reader, refine_times
from ..v2.m1 import read_vectors
from scipy.optimize import minimize, minimize_scalar

from ..v2.m6 import _Resp, _free_station, _place, fit_tensors, free_one_event_joint, joint_refit, model, onset_candidates
from .arm_d import ArmD, onset_evidence, front_end
from ..v2.m0 import noise_covariance, whiten


@dataclass
class ArmSConfig:
    thr: float = 23.8                     # M6-CAL step 3 operating threshold (near_km 10)
    near_km: float = 10.0
    near_s: float = 1.5                   # as m6.adcg_loop
    bound_read: float = 2.0
    bound_unread: float = 4.0
    rounds: int = 3
    cand_half: int = 8
    test: bool = True                     # False: the comparator's detections, unchanged (control 2)
    moves: int = 2                        # move rounds of the pair (ADCG local step) after the split
    relocate: bool = True                 # split atoms located from their refined block times (``relocate``)
    shape_null: bool = False              # ARM-S-CAL A2 (draft ADR-0015): one-event alternative with pulse + derivative
    varpro: bool = False                  # ARM-S-CAL A6: seed block times from a joint per-station fit (variable projection)
    free_others: bool = False             # ARM-S-CAL A5: the other seeds are free per-station pulses in BOTH hypotheses
    multistart: bool = False              # ARM-S-CAL A4: second start of the seeds from free per-station pulse times
    polish: int = 0                       # ARM-S-CAL A1p: sweeps of joint per-station time polish after reacquire
    unread_prior: bool = False            # ARM-S-EGF D7: in the second-atom search, cells without onset evidence are
                                          # read at their predicted onsets (picker-independent); default off
    reacquire: float = 0.0                # P1-ARM-S-AUDIT fix: seed block times searched over +- reacquire samples
                                          # after the first joint fit (0 = off, the reviewed behaviour of efaa87d)


def _atom(E, Y, q_on, gi, tj, lagT, cfg, kernel):
    t_read = q_on + lagT
    anchor = np.where(np.isfinite(t_read), t_read, E.tpred[gi, tj] + lagT)
    t_ref, _amp = refine_times(Y, anchor, kernel)
    return {"gi": int(gi), "x": np.asarray(E.XN[gi], float), "tau": float(E.taus[tj]), "s": np.nan,
            "anchor": t_ref.copy(), "T": t_ref.copy(), "m": np.zeros(6), "pair_gain": None,
            "bound": np.where(np.isfinite(t_read), cfg.bound_read, cfg.bound_unread)}


def _near_cells(E, x, tau, near_km, near_s):
    dn = np.linalg.norm(E.XN[:, :2] - np.asarray(x, float)[None, :2], axis=1) <= near_km
    dt = np.abs(np.asarray(E.taus, float) - tau) <= near_s
    return dn[:, None] & dt[None, :]


def origin_shift(E, a, lag, dt=KERNEL.dt):
    """origin-time correction (s) of an atom held at its node: the median over its blocks of the refined peak time
    minus the engine's prediction + lag at (node, grid origin). The engine's origin grid is 0.125 s; the comparator's
    times are continuous, so a split atom keeps the information of its refined block times."""
    tj = int(np.argmin(np.abs(np.asarray(E.taus, float) - a["tau"])))
    return float(np.median(a["T"] - (E.tpred[a["gi"], tj] + np.asarray(lag, float).T))) * dt


_TAB = {}


def _tables(model):
    """first-arrival tables (P, S) on depth 0.5..30 km (step 0.5) x distance 0..200 km (step 0.25), cached per model."""
    key = id(model)
    if key not in _TAB:
        from ..synth.media import first_arrival
        zs, grid = np.arange(0.5, 30.0 + 1e-9, 0.5), np.arange(0.0, 200.0, 0.25)
        _TAB[key] = (zs, grid, np.array([[first_arrival(model, z, grid, ph)[0] for z in zs] for ph in ("P", "S")]))
    return _TAB[key]


def _tt(tab, X, z):
    zs, grid, T = tab
    k = int(np.clip(np.searchsorted(zs, z) - 1, 0, len(zs) - 2))
    w = float(np.clip((z - zs[k]) / (zs[k + 1] - zs[k]), 0.0, 1.0))
    return [(1 - w) * np.interp(X, grid, T[b, k]) + w * np.interp(X, grid, T[b, k + 1]) for b in range(2)]


def relocate(a, t_abs, STA, model, lag_s, terms=None, dt=KERNEL.dt):
    """continuous hypocentre and origin of a split atom from its refined block times: robust least squares of
    T_ib dt - lag - term_ib - t0 - tt_b(x, station i) over (x, y, z, t0), z in [0.5, 30] km, 1-D first arrivals
    tabulated (``_tables``), onset station terms (ns, 2) as in arm D. t_abs: record time of window sample 0. Starts
    at the atom's node; returns (xyz, t0)."""
    from scipy.optimize import least_squares
    STA = np.asarray(STA, float)
    tab = _tables(model)
    obs = t_abs + np.asarray(a["T"], float) * dt - lag_s                       # (2, ns) onset times
    if terms is not None:
        obs = obs - np.asarray(terms, float).T

    def res(p):
        tt = _tt(tab, np.hypot(STA[:, 0] - p[0], STA[:, 1] - p[1]), p[2])
        return np.concatenate([obs[b] - p[3] - tt[b] for b in range(2)])
    x0 = np.asarray(a["x"], float)
    z0 = float(np.clip(x0[2], 0.5, 30.0))
    t00 = float(np.median(obs[0] - _tt(tab, np.hypot(STA[:, 0] - x0[0], STA[:, 1] - x0[1]), z0)[0]))
    p = least_squares(res, np.r_[x0[:2], z0, t00], loss="soft_l1", f_scale=0.1,
                      bounds=([-np.inf, -np.inf, 0.5, -np.inf], [np.inf, np.inf, 30.0, np.inf])).x
    return np.array([p[0], p[1], p[2]]), float(p[3])


def reacquire_seeds(Y, atoms, G, resp, wide, rounds=2, pairs=True, polish=0):
    """P1-ARM-S-AUDIT fix: every block time of the seed atoms searched over anchor +- wide samples (grid of half a
    sample on the residual without that block, then a bounded search of +-0.5 sample), the other blocks fixed,
    ``rounds`` sweeps with closed-form tensors in between; the anchors move to the new times and the bounds are kept.
    In overlapping scenes the onset reads can anchor a seed's block on a neighbour's arrival, and the 2-4 sample
    bounds of ``joint_refit`` cannot leave it (step 3 of the audit: seeds at the true times remove the false splits).
    In place."""
    ns, _, nt = Y.shape
    for _ in range(rounds):
        fit_tensors(Y, atoms, G, resp)
        M = model(atoms, G, Y.shape, resp)
        for a in atoms:
            g = (G[a["gi"]] @ a["m"]).reshape(2, ns, 3)
            for b in range(2):
                for i in range(ns):
                    if not np.any(g[b, i]):
                        continue
                    base = Y[i] - M[i]
                    _place(base, g[b, i], a["T"][b, i], resp, +1.0)
                    t0 = float(a["anchor"][b, i])

                    def cost(t):
                        tmp = np.zeros((3, nt))
                        _place(tmp, g[b, i], t, resp)
                        d = base - tmp
                        return float((d * d).sum())
                    grid = np.r_[np.arange(t0 - wide, t0 + wide + 1e-9, 0.5), a["T"][b, i]]
                    tc = float(min(grid, key=cost))
                    t_new = minimize_scalar(cost, bounds=(tc - 0.5, tc + 0.5), method="bounded",
                                            options={"xatol": 1e-3}).x
                    if cost(t_new) > cost(tc):
                        t_new = tc
                    _place(M[i], g[b, i], a["T"][b, i], resp, -1.0)
                    a["T"][b, i] = a["anchor"][b, i] = float(t_new)
                    _place(M[i], g[b, i], a["T"][b, i], resp, +1.0)
        if pairs:
            _pair_step(Y, atoms, G, resp, M, min(wide, 6.0))
    if polish:
        for _ in range(polish):
            fit_tensors(Y, atoms, G, resp)
            _polish(Y, atoms, G, resp)
    return atoms


def _polish(Y, atoms, G, resp):
    """joint sub-sample search of all block times of the seeds at one station whose blocks lie within one pulse
    support of another seed's block (tensors fixed), so that near-coincident blocks converge together. In place."""
    ns, _, nt = Y.shape
    M = model(atoms, G, Y.shape, resp)
    for i in range(ns):
        bl = []
        for k, a in enumerate(atoms):
            g = (G[a["gi"]] @ a["m"]).reshape(2, ns, 3)
            bl += [(k, b, g[b, i]) for b in range(2) if np.any(g[b, i])]
        grp = [x for x in bl if any(y[0] != x[0] and abs(atoms[y[0]]["T"][y[1], i] - atoms[x[0]]["T"][x[1], i])
                                    <= 2 * resp.H for y in bl)]
        if len(grp) < 2:
            continue
        base = Y[i] - M[i]
        t0 = np.array([atoms[k]["T"][b, i] for k, b, _g in grp])
        for (k, b, g), t in zip(grp, t0):
            _place(base, g, t, resp, +1.0)

        def cost(th):
            tmp = np.zeros((3, nt))
            for (k, b, g), t in zip(grp, th):
                _place(tmp, g, t, resp)
            d = base - tmp
            return float((d * d).sum())
        sim = np.vstack([t0] + [t0 + 0.25 * np.eye(len(t0))[j] for j in range(len(t0))])
        r = minimize(cost, t0, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-9, "maxiter": 4000,
                                                              "initial_simplex": sim})
        th = r.x if r.fun < cost(t0) else t0
        for (k, b, g), t_old, t in zip(grp, t0, th):
            _place(M[i], g, t_old, resp, -1.0)
            atoms[k]["T"][b, i] = atoms[k]["anchor"][b, i] = float(t)
            _place(M[i], g, t, resp, +1.0)


def _pair_step(Y, atoms, G, resp, M, wide):
    """joint search of two overlapping blocks of different seeds at one station (whole-sample grid +- wide around
    their current times, then the coordinate step is redone by the caller's next sweep). Two blocks closer than one
    pulse support can block each other in a one-at-a-time search. In place (atoms and M)."""
    ns, _, nt = Y.shape
    blocks = []
    for k, a in enumerate(atoms):
        g = (G[a["gi"]] @ a["m"]).reshape(2, ns, 3)
        for b in range(2):
            for i in range(ns):
                if np.any(g[b, i]):
                    blocks.append((i, k, b, g[b, i]))
    offs = np.arange(-wide, wide + 1e-9, 1.0)
    for x in range(len(blocks)):
        for y in range(x + 1, len(blocks)):
            i, k1, b1, g1 = blocks[x]
            i2, k2, b2, g2 = blocks[y]
            if i != i2 or k1 == k2:
                continue
            a1, a2 = atoms[k1], atoms[k2]
            t1, t2 = a1["T"][b1, i], a2["T"][b2, i]
            if abs(t1 - t2) > 2 * resp.H:
                continue
            base = Y[i] - M[i]
            _place(base, g1, t1, resp, +1.0)
            _place(base, g2, t2, resp, +1.0)

            def cost(u, v):
                tmp = np.zeros((3, nt))
                _place(tmp, g1, u, resp)
                _place(tmp, g2, v, resp)
                d = base - tmp
                return float((d * d).sum())
            best = (cost(t1, t2), t1, t2)
            grid = sorted((cost(t1 + o1, t2 + o2), t1 + o1, t2 + o2) for o1 in offs for o2 in offs)
            for c0, u0, v0 in grid[:3]:                     # sub-sample refinement of the three best grid points
                r = minimize(lambda th: cost(th[0], th[1]), [u0, v0], method="Nelder-Mead",
                             options={"xatol": 1e-3, "fatol": 1e-9,
                                      "initial_simplex": np.array([[u0, v0], [u0 + 0.5, v0], [u0, v0 + 0.5]])})
                if r.fun < best[0]:
                    best = (float(r.fun), float(r.x[0]), float(r.x[1]))
            _place(M[i], g1, t1, resp, -1.0)
            _place(M[i], g2, t2, resp, -1.0)
            a1["T"][b1, i] = a1["anchor"][b1, i] = float(best[1])
            a2["T"][b2, i] = a2["anchor"][b2, i] = float(best[2])
            _place(M[i], g1, best[1], resp, +1.0)
            _place(M[i], g2, best[2], resp, +1.0)


def free_time_start(Y, atoms, G, resp, half=8, sweeps=2):
    """ARM-S-CAL A4: a second start for the seeds. Each seed's block times are replaced by the times of the best
    free single P and S pulse per station (``m6._free_station``, Theorem A.3(a): free time within +-half samples and
    free 3-vector) on the residual without that seed, the others fixed, ``sweeps`` passes over the seeds. These times
    do not depend on the onset reads, so a read anchored on a neighbour's arrival does not survive. Returns new atoms
    (anchors at the new times, bounds kept)."""
    out = [dict(a, T=a["T"].copy(), anchor=np.array(a.get("anchor", a["T"]), float).copy(), m=a["m"].copy())
           for a in atoms]
    for _ in range(sweeps):
        for k, a in enumerate(out):
            others = [b for j, b in enumerate(out) if j != k]
            R = Y - (model(others, G, Y.shape, resp) if others else 0.0)
            for i in range(Y.shape[0]):
                _d, _r, *th = _free_station(R[i], a["T"][0, i], a["T"][1, i], resp, half, return_times=True)
                a["T"][:, i] = th
            a["anchor"] = a["T"].copy()
            fit_tensors(Y, out, G, resp)
    return out


def _mixed_rss(Y, lat, free, G, resp, rounds=3, half=16, sweeps=2):
    """ARM-S-CAL A5: RSS when the atoms in ``lat`` are lattice atoms (tensors and block times refitted) and every
    atom in ``free`` is explained per station by one free P and one free S pulse (``m6._free_station``, times within
    +-half samples of the atom's block times, free 3-vectors), alternating ``rounds`` times. The nuisance seeds get
    the same freedom in both hypotheses, so a misfit of their lattice fit cannot be counted as a second event."""
    lat = [dict(a, T=a["T"].copy(), anchor=np.array(a.get("anchor", a["T"]), float).copy(), m=a["m"].copy())
           for a in lat]
    F = np.zeros_like(Y)
    for _ in range(rounds):
        L = model(lat, G, Y.shape, resp) if lat else 0.0
        R = Y - L
        for _sweep in range(sweeps):
            for a in free:
                for i in range(Y.shape[0]):
                    tmp = R[i] - F[i]
                    d, _r = _free_station(tmp + a.setdefault("_F", {}).get(i, 0.0), a["T"][0, i], a["T"][1, i],
                                          resp, half)
                    Fa = tmp + a["_F"].get(i, 0.0) - d
                    F[i] = F[i] - a["_F"].get(i, 0.0) + Fa
                    a["_F"][i] = Fa
        if lat:
            lat, _R, _ = joint_refit(Y - F, lat, G, resp, 1)
        if not lat:
            break
    for a in free:
        a.pop("_F", None)
    Rr = Y - F - (model(lat, G, Y.shape, resp) if lat else 0.0)
    return float((Rr * Rr).sum())


def varpro_times(Y, atoms, G, resp, wide=6, close=16.0, sweeps=3):
    """ARM-S-CAL A6 (prototype): block times of all seeds re-estimated station by station with every block a free
    3-vector pulse, amplitudes by linear least squares (variable projection). Blocks closer than ``close`` samples
    form a group whose times are searched jointly on a whole-sample grid +- ``wide`` (then Nelder-Mead from the best
    grid point), the other groups fixed; ``sweeps`` passes. Returns new atoms with anchors at the new times (bounds
    kept); tensors are refitted by the caller."""
    from itertools import product
    ns, _, nt = Y.shape
    out = [dict(a, T=a["T"].copy(), anchor=np.array(a.get("anchor", a["T"]), float).copy(), m=a["m"].copy())
           for a in atoms]
    cache = {}

    def col(t):
        key = round(float(t), 4)
        if key not in cache:
            tmp = np.zeros((1, nt))
            _place(tmp, np.ones(1), t, resp)
            cache[key] = tmp[0]
        return cache[key]
    for i in range(ns):
        idx = [(k, b) for k in range(len(out)) for b in range(2)]
        t = {kb: float(out[kb[0]]["T"][kb[1], i]) for kb in idx}

        def rss(tt):
            A = np.stack([col(tt[kb]) for kb in idx], 1)
            V, *_ = np.linalg.lstsq(A, Y[i].T, rcond=None)
            d = Y[i] - (A @ V).T
            return float((d * d).sum())
        order = sorted(idx, key=lambda kb: t[kb])
        groups, cur = [], [order[0]]
        for kb in order[1:]:
            if t[kb] - t[cur[-1]] <= close:
                cur.append(kb)
            else:
                groups.append(cur)
                cur = [kb]
        groups.append(cur)
        for _ in range(sweeps):
            for g in groups:
                g = g[:3]
                base = dict(t)
                best = (rss(t), tuple(t[kb] for kb in g))
                offs = np.arange(-wide, wide + 1e-9, 1.0)
                for o in product(offs, repeat=len(g)):
                    tt = dict(base)
                    for kb, oo in zip(g, o):
                        tt[kb] = base[kb] + oo
                    c = rss(tt)
                    if c < best[0]:
                        best = (c, tuple(tt[kb] for kb in g))

                def f(x):
                    tt = dict(base)
                    for kb, xx in zip(g, x):
                        tt[kb] = float(xx)
                    return rss(tt)
                x0 = np.array(best[1])
                sim = np.vstack([x0] + [x0 + 0.5 * np.eye(len(g))[j] for j in range(len(g))])
                r = minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-9, "initial_simplex": sim})
                xb = r.x if r.fun < best[0] else x0
                for kb, xx in zip(g, xb):
                    t[kb] = float(xx)
        for (k, b), v in t.items():
            out[k]["T"][b, i] = out[k]["anchor"][b, i] = v
    return out


def split_one(E, Y, q, lag, seeds, j, cfg=None, statistic=RANK_DEFAULT, reader=None, kernel=KERNEL):
    """seeds: [(x (3,), tau window seconds)] of the comparator detections in the window; j: the one tested.
    Returns dict(split, gain, atoms=[seed j atom, new atom] or None)."""
    cfg = cfg or ArmSConfig()
    reader = reader or default_reader(kernel.dt)
    resp = _Resp(kernel)
    lagT = np.asarray(lag, float).T
    Y = np.asarray(Y, float)
    s_on = reader.read(q, E.tpred)                                       # (N, T, 2, ns)
    taus = np.asarray(E.taus, float)
    cells = []
    for x, tau in seeds:
        gi = int(np.argmin(np.linalg.norm(E.XN - np.asarray(x, float)[None], axis=1)))
        cells.append((gi, int(np.argmin(np.abs(taus - tau)))))
    atoms = []
    for gi, tj in cells:
        a = _atom(E, Y, s_on[gi, tj], gi, tj, lagT, cfg, kernel)
        a["cands"] = [[(c + lagT[b, i]).tolist() for i, c in enumerate(
            onset_candidates(q[:, b], E.tpred[gi, tj, b], cfg.cand_half))] for b in range(2)]
        atoms.append(a)
    atoms, R, _rss = joint_refit(Y, atoms, E.G, resp, cfg.rounds)
    if cfg.varpro:
        alt = varpro_times(Y, atoms, E.G, resp)
        alt, R_b, rss_b = joint_refit(Y, alt, E.G, resp, cfg.rounds)
        if rss_b < _rss:
            atoms, R, _rss = alt, R_b, rss_b
    if cfg.multistart:
        alt = free_time_start(Y, atoms, E.G, resp)
        alt, R_b, rss_b = joint_refit(Y, alt, E.G, resp, cfg.rounds)
        if rss_b < _rss:
            atoms, R, _rss = alt, R_b, rss_b
    if cfg.reacquire > 0:
        reacquire_seeds(Y, atoms, E.G, resp, cfg.reacquire, polish=cfg.polish)
        atoms, R, _rss = joint_refit(Y, atoms, E.G, resp, cfg.rounds)
    mask = _near_cells(E, seeds[j][0], seeds[j][1], cfg.near_km, cfg.near_s)
    mask[cells[j][0]] = False
    for k, (x, tau) in enumerate(seeds):
        if k != j:
            mask &= ~_near_cells(E, x, tau, cfg.near_km, cfg.near_s)
    if not mask.any():
        return {"split": False, "gain": None, "atoms": None}

    s_sel = np.where(np.isfinite(s_on), s_on, np.asarray(E.tpred, float)) if cfg.unread_prior else s_on

    def best(Rw, m):
        vf = read_vectors(Rw, s_sel + lagT[None, None]).reshape(E.N, E.T, -1)
        sc, _aux = statistic.score(vf, E.Q)
        sc = np.where(m, sc, -np.inf)
        if not np.isfinite(sc).any():
            return None
        gi, tj = np.unravel_index(int(np.argmax(sc)), sc.shape)
        a = _atom(E, Rw, s_on[gi, tj], gi, tj, lagT, cfg, kernel)
        a["cands"] = [[(c + lagT[b, i]).tolist() for i, c in enumerate(
            onset_candidates(q[:, b], E.tpred[gi, tj, b], cfg.cand_half))] for b in range(2)]
        a["s"] = float(sc[gi, tj])
        return a

    new = best(R, mask)
    if new is None:
        return {"split": False, "gain": None, "atoms": None}
    trial = [dict(a, T=a["T"].copy(), anchor=a["anchor"].copy()) for a in atoms] + [new]
    trial, R2, rss_two = joint_refit(Y, trial, E.G, resp, cfg.rounds)
    # move step (ADCG): each atom of the pair is re-placed in turn at the best cell of the residual without it,
    # within the region of the test (seed j's cells, other seeds' cells excluded); kept only if the RSS drops
    region = _near_cells(E, seeds[j][0], seeds[j][1], cfg.near_km, cfg.near_s)
    for k, (x, tau) in enumerate(seeds):
        if k != j:
            region &= ~_near_cells(E, x, tau, cfg.near_km, cfg.near_s)
    pos = [j, len(trial) - 1]
    for _ in range(cfg.moves):
        for w in (0, 1):
            keep = [a for k, a in enumerate(trial) if k != pos[w]]
            Rw = Y - model(keep, E.G, Y.shape, resp)
            m = region.copy()
            m[trial[pos[1 - w]]["gi"]] = False
            a = best(Rw, m)
            if a is None:
                continue
            cand = [dict(b, T=b["T"].copy(), anchor=np.array(b.get("anchor", b["T"]), float).copy()) for b in trial]
            cand[pos[w]] = a
            cand, Rc, rc = joint_refit(Y, cand, E.G, resp, cfg.rounds)
            if rc < rss_two:
                trial, R2, rss_two = cand, Rc, rc
    others = [a for k, a in enumerate(atoms) if k != j]
    if cfg.free_others:
        pair = [trial[pos[0]], trial[pos[1]]]
        rss_one = _mixed_rss(Y, [], others + [atoms[j]], E.G, resp)
        rss_two = _mixed_rss(Y, pair, others, E.G, resp)
        gain = rss_one - rss_two
        return {"split": bool(gain > cfg.thr), "gain": float(gain), "atoms": pair}
    gain = free_one_event_joint(Y, others, atoms[j], E.G, resp, shape=cfg.shape_null) - rss_two
    return {"split": bool(gain > cfg.thr), "gain": float(gain), "atoms": [trial[pos[0]], trial[pos[1]]]}

class ArmS:
    """arm S on one record: an ``ArmD`` (stations, 1-D model, terms, lattice, engine) supplies the window."""

    def __init__(self, arm_d, cfg=None):
        self.d = arm_d
        self.cfg = cfg or ArmSConfig()

    def run(self, raw, t0, prob, dt_p, t0_p, det, log=None):
        """det: the comparator's Detections on this record (record time). Returns arm S's Detections."""
        cfg, d, dt = self.cfg, self.d, KERNEL.dt
        out_t, out_x, out_s, meta = [], [], [], []
        if not cfg.test or len(det) == 0:
            return Detections(np.array(det.t, float), np.array(det.xyz, float).reshape(-1, 3),
                              np.array(det.s, float), {"method": "arm_s", "test": cfg.test, "tests": [],
                                                       "comparator": det.meta.get("method")})
        MF = front_end(raw)
        n16 = MF.shape[-1]
        L = noise_covariance(MF, step=d.cfg.noise_step) if d.cfg.m0 else None
        Y = whiten(MF, L) if d.cfg.m0 else MF / (np.median(np.abs(MF), axis=(1, 2)) / 0.6745)[:, None, None]
        E = d.engine(L)
        q = onset_evidence(prob, dt_p, t0_p, t0, n16)
        half = 0.5 * float(d.taus[-1])
        for j in range(len(det)):
            tj = float(det.t[j])
            w0 = tj - half
            j0 = int(np.floor((w0 - t0) / dt + 0.5))
            w0 = t0 + j0 * dt                                          # window time 0 on the 16 Hz grid
            sl = np.zeros((d.ns, 3, d.nt)); qs = np.zeros((d.ns, 2, d.nt))
            a, b = max(j0, 0), min(j0 + d.nt, n16)
            if b > a:
                sl[:, :, a - j0:b - j0] = Y[:, :, a:b]
                qs[:, :, a - j0:b - j0] = q[:, :, a:b]
            inw = [k for k in range(len(det)) if d.taus[0] <= det.t[k] - w0 <= d.taus[-1]]
            seeds = [(np.asarray(det.xyz[k], float), float(det.t[k] - w0)) for k in inw]
            r = split_one(E, sl, qs, d.lag, seeds, inw.index(j), cfg)
            meta.append({"det": j, "gain": r["gain"], "split": r["split"]})
            if r["split"]:
                for at in r["atoms"]:
                    if cfg.relocate:
                        xyz, t_or = relocate(at, w0, d.STA, d.model, d.cfg.lag_s, d.terms.values)
                        out_t.append(t_or); out_x.append(xyz)
                    else:
                        out_t.append(w0 + float(at["tau"]) + origin_shift(E, at, d.lag))
                        out_x.append(np.asarray(at["x"], float))
                    out_s.append(float(det.s[j]))
            else:
                out_t.append(tj); out_x.append(np.asarray(det.xyz[j], float)); out_s.append(float(det.s[j]))
            if log:
                log(f"detection {j} at {tj:.2f} s: gain {r['gain']}, split {r['split']}")
        return Detections(np.array(out_t), np.array(out_x).reshape(-1, 3), np.array(out_s),
                          {"method": "arm_s", "test": True, "tests": meta, "comparator": det.meta.get("method"),
                           "config": dict(cfg.__dict__)})
