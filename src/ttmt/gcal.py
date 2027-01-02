"""Calibrated radiation operators (GCAL card; not used by the model unless an ADR adopts one).

Every candidate keeps the 6 columns of the moment tensor, so the noise threshold of S_mt keeps its 6 degrees of
freedom; only the rows change. Rows are (phase, station, component) as in ``radiation.radiation_operator``.

- ``base(kind, src, STA, model)``: 'straight', 'ray' or 'ray_fs' (1-D ray with free-surface coefficients,
  ``ray_operator(..., free_surface=True)``).
- ``attenuation_rows``: one global amplitude law per set, d^-a exp(-b_ph T_ph) and an S/P ratio r on top of the base
  operator (4 parameters, ``fit_attenuation`` on a fixed grid).
- ``fit_gains``: one real gain per (station, phase), shared by all events, by alternating least squares with the
  events' tensors free; ``ridge`` shrinks every gain toward 1 (lam * mean energy of the rows).

All fits take the calibration events' read vectors and operators already in the space where S_mt is computed
(weighted by 1/sd, ADR-0012). A fit never sees the event it is applied to: callers pass calibration events only.
"""
import itertools

import numpy as np

from ttmt.radiation import basis, radiation_operator
from ttmt.ray_operator import ray_operator

ATT_GRID = tuple(itertools.product((0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0), (0.0, 0.1, 0.2, 0.4, 0.8, 1.6),
                                   (0.0, 0.1, 0.2, 0.4, 0.8, 1.6), (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)))

# GCAL section 13 (declared before running): the wider grid of variant C4g; a strict superset of ATT_GRID
ATT_GRID_WIDE = tuple(itertools.product((0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0),
                                        (0.0, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4), (0.0, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4),
                                        (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0)))


def base(kind, src, STA, model):
    if kind == "straight":
        return radiation_operator(src, STA)
    if kind == "ray":
        return ray_operator(src, STA, model)
    if kind == "ray_fs":
        return ray_operator(src, STA, model, free_surface=True)
    raise ValueError(kind)


def frac(Q, v):
    """fraction of ||v||^2 in the span of the orthonormal columns Q."""
    y = v @ Q
    return float(y @ y) / max(float(v @ v), 1e-300)


def attenuation_rows(dist, tt, params):
    """row factors (6 ns,): dist (ns,) km, tt (2, ns) travel times s, params (a, bP, bS, r)."""
    a, bp, bs, r = params
    d = np.maximum(np.asarray(dist, float), 1e-3)
    fp = d ** (-a) * np.exp(-bp * tt[0])
    fs = r * d ** (-a) * np.exp(-bs * tt[1])
    f = np.concatenate([fp, fs])
    f = f / np.sqrt(np.mean(f * f))
    return np.repeat(f, 3)


def fit_attenuation(Gs, vs, dists, tts, grid=ATT_GRID):
    """grid point with the largest mean fraction of the calibration vectors in the span of the scaled operators;
    ties go to the first grid point (fewest departures from the base law, by the grid order)."""
    best, arg = -1.0, grid[0]
    for p in grid:
        s = np.mean([frac(basis(attenuation_rows(d, t, p)[:, None] * G), v) for G, v, d, t in zip(Gs, vs, dists, tts)])
        if s > best + 1e-12:
            best, arg = s, p
    return arg


def fit_gains(Gs, vs, ns, ridge=0.0, iters=200, tol=1e-10):
    """(6 ns,) row gains, one per (phase, station), shared by the events: alternating least squares
    v_e ~ diag(c) G_e m_e. ridge: lam, shrinks each gain toward 1 with weight lam * mean row energy. Gains are
    normalised to unit RMS (the scale is absorbed by m)."""
    nb = 2 * ns
    c = np.ones(nb)
    for _ in range(iters):
        R = np.repeat(c, 3)
        num, den = np.zeros(nb), np.zeros(nb)
        for G, v in zip(Gs, vs):
            m = np.linalg.lstsq(R[:, None] * G, v, rcond=None)[0]
            u = G @ m
            num += (v * u).reshape(nb, 3).sum(1)
            den += (u * u).reshape(nb, 3).sum(1)
        lam = ridge * float(np.mean(den))
        cn = np.where(den + lam > 1e-30, (num + lam) / np.maximum(den + lam, 1e-30), 1.0)
        cn = cn / np.sqrt(np.mean(cn * cn))
        if np.max(np.abs(cn - c)) < tol:
            c = cn
            break
        c = cn
    return np.repeat(c, 3)


def top_station_share(Q, ns):
    """largest share of one station in the projector Q Q^T (trace per station / 6): 1/ns when spread evenly, 1 when
    the subspace lives on one station (concentration diagnostic of the card)."""
    P = (Q * Q).sum(1).reshape(2, ns, 3).sum((0, 2))
    return float(P.max() / max(P.sum(), 1e-300))


def excluded_rows(stations, excluded):
    """indices of the operator rows (6 ns, order P block then S block, 3 components each) of the excluded
    (station, phase) pairs; stops on an unknown station or phase (GCAL p1_cal_card §16, owner 2026-12-26)."""
    stations = list(stations)
    ns, out = len(stations), []
    for st, ph in excluded:
        if st not in stations or ph not in ("P", "S"):
            raise ValueError(f"excluded ({st}, {ph}): unknown station or phase")
        out += [3 * ns * "PS".index(ph) + 3 * stations.index(st) + c for c in range(3)]
    return sorted(out)
