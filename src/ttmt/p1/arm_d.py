"""Arm D of pilot P1 (pre-P1 checklist item B2; `experiments/exploratory/P1/card.md`, "Our arms"): the full detector
on one record, raw three-component waveforms and picker probabilities in, ``ttmt.atlas.schema.Detections`` out.

Chain, fixed by the P1 card (configuration "fixed now"), with the details this module adds stated here and in
``ArmDConfig`` (declared before any run on tuning records; changing one after a P1 number is seen is a new card):

1. Front end: the registered one (``datasets._preprocess``: demean, detrend, Butterworth 4 zero-phase 0.5-6 Hz,
   resample to 16 Hz, Z down) and the legacy matched filter (Ricker 2 Hz). Band unchanged (owner, 18 Nov 2026).
2. M0: per-station 3x3 noise covariance L_i of the matched-filter output (Tyler shape, chi2_3 median scale,
   ``ttmt.v2.m0.noise_covariance``) over the whole record, and whitening of the data AND of every radiation operator
   with the same W_i = L_i^{-1/2} (``whiten_operators``). This is ADR-0012 in its general form: with L_i = sd_i^2 I it
   is exactly the weighting diag(1/sd) G of ADR-0012, applied to data and operator alike.
3. Engine: nodes on a lattice over the station frame, onset times from the record's 1-D model
   (``ttmt.synth.realdata.pred_model``, ``ttmt.synth.media.first_arrival``, tabulated per node depth and interpolated
   in distance) plus the onset station terms (``OnsetDelay``; zeros unless given, P1 passes the comparators' terms),
   operator G straight-ray (registered) or the 1-D ray operator if the card adopts it (``operator="ray"``).
4. M1: onset evidence q = the picker's P and S probabilities on the 16 Hz grid; the default v2 onset reader with the
   R1 prior (``ttmt.v2.loop.default_reader``); onset-to-peak lag ``lag_s``.
5. M6: ``ttmt.v2.m6.adcg_loop`` (joint refit, "one against two" test, one-event alternative "joint"), every
   candidate kept (thr = -inf, route B of M6-CAL), near_km 10; detection score = the gate score min(s, pair gain)
   for a tested atom, s otherwise (owner's choice of 15 November 2026).
6. Windows: origin times are cut into cores of ``core_s``; each core is scanned with ``pad_s`` of origin time on
   both sides and the waveform slice that covers every arrival; only atoms whose origin falls in the core are kept,
   so an event is reported by exactly one window and an event just outside the core is explained there, not twice.

GCAL operator (draft, OFF by default; GCAL card §16-18, draft ADR-0014, not adopted): ``operator="gcal_c4t"`` with a
frozen calibration file ``gcal_file`` (``load_gcal``) uses G = diag(c4 * a(x)) G_ray_fs(x), the 1-D ray with free
surface times per-(phase, station) gains c4 and the 4-parameter attenuation law a(x) (``ttmt.gcal``), and adds the
file's per-station P and S delays to the node travel times (so onsets and the waveform read both move, as in GCAL's
C4t); then ``matched_fc`` sets the Ricker of the matched filter (front end, onset grid, M6 deflation), 2.0 = LEGACY.
The row factors are per (phase, station), so they commute with the per-station M0 whitening. The file must come from
events that are not P1 targets (rule 16; P1 targets are reinjections of the tune EGF sources). With the defaults
nothing changes (tests/test_p1_arm_d_gcal.py, equivalence).

Not here: the arm-S runner (B3), the scoring (``ttmt.associate.tune.objective``), M6 with S splitting.
"""
from dataclasses import dataclass, field

import numpy as np

from ..atlas.schema import Detections
from ..kernel import LEGACY as KERNEL
from ..kernel import Kernel
from ..radiation import radiation_operator
from ..station_terms import OnsetDelay
from ..v2.loop import default_reader
from ..v2.m0 import noise_covariance, whiten, whiten_operators
from ..v2.m1 import OnsetEngine
from ..v2.m6 import adcg_loop

FS_RAW = 100.0


@dataclass
class ArmDConfig:
    node_step_km: float = 3.0             # lattice step (R1's coarse grid)
    depths_km: tuple = (2.0, 5.0, 8.0, 11.0, 14.0, 17.0)
    frame_margin_km: float = 10.0         # lattice = station bounding box + this margin
    core_s: float = 6.0                   # origin-time core of a window
    pad_s: float = 3.0                    # origin time scanned on each side of the core (atoms there are dropped)
    tau_step: int = 2                     # origin-time step of the engine, in 16 Hz samples (0.125 s)
    post_s: float = 2.0                   # waveform kept after the latest S arrival of the window
    kmax: int = 6                         # atoms per window (core + pads: 12 s of origin time)
    near_km: float = 10.0                 # M6-CAL
    thr: float = -np.inf                  # every candidate kept (route B); the gate score does the selection
    lag_s: float = 0.25                   # onset-to-peak lag of the filtered arrivals (R1: 0.24-0.27 s)
    lag_ps: tuple = ()                    # (P, S) lag in s; () = lag_s for both (registered). Per network and phase
                                          # only if a P1 amendment adopts it (draft, GCAL p1_cal_card §12)
    lag_fc: float = 2.0                   # matched-filter Ricker (Hz) at which lag_ps was measured; must equal matched_fc
    dead_guard: bool = False              # DRAFT (p1_cal_card §17.17): drop dead stations; off = frozen P1 path
    m0: bool = True
    operator: str = "straight"            # "straight" (registered) or "ray" (RAY1D, only if the card adopts it);
                                          # "gcal_c4t" only if ADR-0014 is adopted (draft, off)
    gcal_file: str = ""                   # frozen GCAL calibration (load_gcal), required by "gcal_c4t"
    matched_fc: float = 2.0               # Ricker of the matched filter; 2.0 = kernel.LEGACY (registered)
    noise_step: int = 4                   # decimation of the samples of the M0 covariance
    max_cells: float = 6e7                # guard: N nodes x T origins x 6 ns of one window
    extra: dict = field(default_factory=dict)


def kernel_for(fc):
    """the matched-filter kernel of fc Hz: the LEGACY object itself for 2.0 (registered path untouched)."""
    return KERNEL if float(fc) == 2.0 else Kernel(fc=float(fc))


def front_end(raw, kernel=KERNEL):
    """(ns, 3, n) at 100 Hz -> matched-filter output at 16 Hz, components (E, N, Z down): datasets._preprocess and
    the matched filter (legacy unless a kernel is given)."""
    from scipy.signal import butter, resample_poly, sosfiltfilt
    x = np.array(raw, float, copy=True)
    x -= x.mean(-1, keepdims=True)
    tt = np.arange(x.shape[-1], dtype=float)
    tc = tt - tt.mean()
    x -= (x * tc).sum(-1, keepdims=True) / float((tc * tc).sum()) * tc
    sos = butter(4, [0.5, 6.0], btype="band", fs=FS_RAW, output="sos")
    d16 = resample_poly(sosfiltfilt(sos, x, axis=-1), 4, 25, axis=-1)
    d16[:, 2] *= -1.0
    return kernel.matched(d16)[0]


def onset_evidence(prob, dt_p, t0_p, t0, nt, dt=KERNEL.dt):
    """picker probabilities prob (ns, n, 2) sampled at t0_p + k dt_p -> q (ns, 2, nt) on the record's 16 Hz grid
    t0 + j dt (linear interpolation, 0 outside)."""
    prob = np.asarray(prob, float)
    tg = t0 + np.arange(nt) * dt
    tp = t0_p + np.arange(prob.shape[1]) * dt_p
    q = np.zeros((prob.shape[0], 2, nt))
    for i in range(prob.shape[0]):
        for b in range(2):
            q[i, b] = np.interp(tg, tp, prob[i, :, b], left=0.0, right=0.0)
    return q


LIVE_MIN = 0.5        # DRAFT (dead-station guard, not adopted): a station live on < 50 % of the record is dropped
GAP_PAD_S = 2.0       # DRAFT: matched-filter samples within 2 s of a dead sample are zeroed and left out of the noise fit
                      # (the 0.5-6 Hz filtfilt transient after a step lasts ~2 s; review 2027-01-01)


DEAD_RUN_S = 0.2      # DRAFT: a component is dead on runs of >= 0.2 s of exact zeros (or any non-finite sample)


def dead_kinds(raw):
    """(zero_run, nonfinite): (ns, n) bool, a station's sample dead by a >= DEAD_RUN_S run of exact zeros on some
    component, or by a non-finite value on some component."""
    from scipy.ndimage import binary_opening
    raw = np.asarray(raw, float)
    bad = ~np.isfinite(raw)
    z = (raw == 0) & ~bad
    run = max(1, int(round(DEAD_RUN_S * FS_RAW)))
    zr = binary_opening(z.reshape(-1, z.shape[-1]), structure=np.ones((1, run), bool)).reshape(z.shape)
    return zr.any(1), bad.any(1)


def live_mask(raw):
    """(ns, n) True where every component of a station is live (100 Hz samples). A component is dead on non-finite
    samples and on runs of >= DEAD_RUN_S of exact zeros (isolated zero counts of real data stay live)."""
    zr, bad = dead_kinds(raw)
    return ~(zr | bad)


def dead_guard(live, n16, dt=KERNEL.dt):
    """DRAFT guard (p1_cal_card §17.17, needs the owner's amendment): from the 100 Hz live mask, the stations to drop
    (live fraction < LIVE_MIN) and the 16 Hz noise-fit mask of the kept ones (dead samples padded by GAP_PAD_S).
    live: live_mask of the raw record. Returns (drop (ns,) bool, mask16 (ns, n16) bool, live_fraction (ns,))."""
    frac = live.mean(1)
    t16 = np.arange(n16) * dt
    j100 = np.minimum((t16 * FS_RAW).astype(int), live.shape[1] - 1)
    pad = int(round(GAP_PAD_S / dt))
    dead16 = ~live[:, j100]
    if pad:
        from scipy.ndimage import binary_dilation
        dead16 = binary_dilation(dead16, structure=np.ones((1, 2 * pad + 1), bool))
    return frac < LIVE_MIN, ~dead16, frac


def _whiten_ops_W(G, W):
    """whiten_operators with the per-station matrices W given (rows of dropped stations are W = 0)."""
    from ..radiation import basis, stack_Q
    G = np.asarray(G, float)
    N, R6, _ = G.shape
    ns = R6 // 6
    Gw = np.einsum("ijk,nbikm->nbijm", W, G.reshape(N, 2, ns, 3, 6)).reshape(N, R6, 6)
    return Gw, stack_Q([basis(g) for g in Gw])


def lattice(STA, cfg):
    STA = np.asarray(STA, float)
    lo, hi = STA[:, :2].min(0) - cfg.frame_margin_km, STA[:, :2].max(0) + cfg.frame_margin_km
    ax = [np.arange(lo[k], hi[k] + 1e-9, cfg.node_step_km) for k in range(2)]
    return np.array([[x, y, z] for z in cfg.depths_km for x in ax[0] for y in ax[1]], float)


def travel_times(XN, STA, model, dx=0.25):
    """(N, 2, ns) first-arrival times (s) of every node to every station in the 1-D model, tabulated per node depth
    on a distance grid of dx km and interpolated (max error ~1e-3 s at dx 0.25 km)."""
    from ..synth.media import first_arrival
    XN, STA = np.asarray(XN, float), np.asarray(STA, float)
    X = np.hypot(XN[:, None, 0] - STA[None, :, 0], XN[:, None, 1] - STA[None, :, 1])          # (N, ns)
    grid = np.arange(0.0, X.max() + 2 * dx, dx)
    out = np.empty((len(XN), 2, len(STA)))
    for z in np.unique(XN[:, 2]):
        k = XN[:, 2] == z
        zs = max(float(z), 0.5)
        for b, ph in enumerate(("P", "S")):
            T = first_arrival(model, zs, grid, ph)[0]
            out[k, b] = np.interp(X[k], grid, T)
    return out


def load_gcal(path, ns):
    """frozen GCAL calibration (JSON): c4 (6 ns,) row gains, p3 (a, bP, bS, r) attenuation law, delays (ns, 2) P and
    S station delays in s, matched_fc, and the provenance fields. Stops on a wrong shape or a missing field."""
    import hashlib
    import json
    raw = open(path, "rb").read()
    d = json.loads(raw)
    for k in ("c4", "p3", "delays", "matched_fc", "stations", "calibration_events", "not_p1_targets"):
        if k not in d:
            raise ValueError(f"{path}: field {k!r} missing")
    if d["not_p1_targets"] is not True:
        raise ValueError(f"{path}: calibration events must be declared as not P1 targets (rule 16)")
    c4, p3, dl = np.asarray(d["c4"], float), tuple(float(v) for v in d["p3"]), np.asarray(d["delays"], float)
    if c4.shape != (6 * ns,) or len(p3) != 4 or dl.shape != (ns, 2) or not np.all(np.isfinite(c4)):
        raise ValueError(f"{path}: shapes c4 {c4.shape}, p3 {len(p3)}, delays {dl.shape} for {ns} stations")
    c3 = c4.reshape(2 * ns, 3)
    if np.max(np.abs(c3 - c3[:, :1])) > 1e-12 * max(np.max(np.abs(c4)), 1e-300):
        raise ValueError(f"{path}: gains differ between the 3 components of a (phase, station): not a C4t file")
    excl = [tuple(x) for x in d.get("excluded", [])]
    if excl:
        from ..gcal import excluded_rows
        if np.any(c4[excluded_rows(d["stations"], excl)] != 0):
            raise ValueError(f"{path}: excluded rows {excl} must carry gain 0")
    fc = float(d["matched_fc"])
    lag = d.get("lag_s")
    if lag is not None and float(d["matched_fc"]) != 2.0 and d.get("lag_confirmed") is not True:
        raise ValueError(f"{path}: lag_s {lag} is marked lag_confirmed={d.get('lag_confirmed')!r}: not a confirmed "
                         "lag, refused (p1_cal_card §17.11)")
    if fc != 2.0 and lag is None:
        raise ValueError(f"{path}: matched_fc {fc} needs its own measured lag_s (the 0.25 s lag is the 2 Hz one)")
    return {"c4": c4, "p3": p3, "delays": dl, "matched_fc": fc, "lag_s": None if lag is None else float(lag),
            "stations": list(d["stations"]), "excluded": excl, "sha256": hashlib.sha256(raw).hexdigest()}


def gcal_operator(x, STA, model, tt_x, cal):
    """C4t operator at x (6 ns, 6), unweighted: diag(c4 * a) G_ray_fs; tt_x (2, ns) the node's travel times."""
    from ..gcal import attenuation_rows
    from ..ray_operator import ray_operator
    a = attenuation_rows(np.linalg.norm(np.asarray(STA, float) - x, axis=1), tt_x, cal["p3"])
    return (cal["c4"] * a)[:, None] * ray_operator(x, STA, model, free_surface=True)


def operators(XN, STA, model, kind, tt=None, cal=None):
    if kind == "straight":
        return np.stack([radiation_operator(x, STA) for x in XN])
    if kind == "ray":
        from ..ray_operator import ray_operator
        return np.stack([ray_operator(x, STA, model) for x in XN])
    if kind == "gcal_c4t":
        if tt is None or cal is None:
            raise ValueError("operator 'gcal_c4t' needs the node travel times and the calibration file")
        return np.stack([gcal_operator(x, STA, model, tt[k], cal) for k, x in enumerate(XN)])
    raise ValueError(f"operator {kind!r}: 'straight', 'ray' or 'gcal_c4t'")


def gate_score(a):
    g = a.get("pair_gain")
    return float(a["s"]) if g is None else min(float(a["s"]), float(g))


class ArmD:
    """arm D for one station set and one 1-D model; ``run`` takes one record."""

    def __init__(self, STA, model, terms=None, cfg=None):
        self.cfg = cfg or ArmDConfig()
        self.STA = np.asarray(STA, float)
        self.ns = len(self.STA)
        self.model = model
        self.terms = OnsetDelay(np.zeros((self.ns, 2)) if terms is None else np.asarray(terms, float))
        self.XN = lattice(self.STA, self.cfg)
        self.tt = travel_times(self.XN, self.STA, model)
        self.cal = None
        if self.cfg.operator == "gcal_c4t":
            self.cal = load_gcal(self.cfg.gcal_file, self.ns)
            if terms is not None and np.any(np.asarray(terms, float) != 0):
                raise ValueError("gcal_c4t carries its own station delays: onset terms must be zero (no double count)")
            if self.cal["matched_fc"] != float(self.cfg.matched_fc):
                raise ValueError(f"matched_fc {self.cfg.matched_fc} differs from the calibration file's "
                                 f"{self.cal['matched_fc']}")
            if self.cal["lag_s"] is not None and self.cfg.lag_ps:
                raise ValueError("lag_ps with a calibration file that carries its own lag_s: one source of the lag")
            if self.cal["lag_s"] is not None and float(self.cfg.lag_s) != self.cal["lag_s"]:
                raise ValueError(f"lag_s {self.cfg.lag_s} differs from the file's measured {self.cal['lag_s']}")
            G = operators(self.XN, self.STA, model, "gcal_c4t", tt=self.tt, cal=self.cal)
            self.tt = self.tt + self.cal["delays"].T[None]              # C4t: delays move onsets and the read
        else:
            G = operators(self.XN, self.STA, model, self.cfg.operator)
        self.G = G
        self.kernel = kernel_for(self.cfg.matched_fc)
        if self.cfg.lag_ps and (len(self.cfg.lag_ps) != 2 or not all(0.0 <= float(x) < 2.0 for x in self.cfg.lag_ps)):
            raise ValueError(f"lag_ps {self.cfg.lag_ps}: two lags (P, S) in [0, 2) s")
        if self.cfg.lag_ps and float(self.cfg.lag_fc) != float(self.cfg.matched_fc):
            raise ValueError(f"lag_ps measured at {self.cfg.lag_fc} Hz used with a {self.cfg.matched_fc} Hz filter")
        lag_pair = tuple(float(x) for x in self.cfg.lag_ps) if self.cfg.lag_ps else (float(self.cfg.lag_s),) * 2
        if float(self.cfg.matched_fc) != 2.0 and not self.cfg.lag_ps and float(self.cfg.lag_s) == ArmDConfig.lag_s:
            raise ValueError("matched_fc other than 2 Hz with the 2 Hz onset-to-peak lag: set the lag measured for it")
        dt = KERNEL.dt
        if self.kernel.dt != dt:
            raise ValueError("matched-filter kernel with another sample interval")
        c = self.cfg
        step = c.tau_step * dt
        self.taus = np.round(np.arange(0.0, c.core_s + 2 * c.pad_s - 1e-9, step), 10)        # window time, s
        tmax = float(np.nanmax(self.tt) + np.max(self.terms.values, initial=0.0))
        self.nt = int(np.ceil((self.taus[-1] + tmax + max(lag_pair) + c.post_s) / dt)) + 1
        cells = len(self.XN) * len(self.taus) * 6 * self.ns
        if cells > c.max_cells:
            raise MemoryError(f"{cells:.3g} cells per window > max_cells {c.max_cells:.3g}: coarser lattice or shorter window")
        self.lag = np.empty((self.ns, 2))
        self.lag[:, 0], self.lag[:, 1] = lag_pair[0] / dt, lag_pair[1] / dt

    def engine(self, L, W=None):
        from ..radiation import basis, stack_Q
        if W is not None:                                              # DRAFT dead-station guard only
            Gs, Qs = _whiten_ops_W(self.G, W)
            return OnsetEngine(self.XN, self.STA, self.tt, self.taus, self.terms, Gs, Qs, nt=self.nt, rounding="nearest")
        if L is None:
            Gs, Qs = self.G, stack_Q([basis(g) for g in self.G])
        else:
            Gs, Qs = whiten_operators(self.G, L)
        return OnsetEngine(self.XN, self.STA, self.tt, self.taus, self.terms, Gs, Qs, nt=self.nt, rounding="nearest")

    def run(self, raw, t0, prob, dt_p, t0_p, t1=None, log=None):
        """raw (ns, 3, n) at 100 Hz starting at record time t0 (s); prob (ns, n_p, 2) picker P/S probabilities from
        t0_p every dt_p; detections with origin in [t0, t1) (t1 default: end of the record)."""
        c, dt = self.cfg, KERNEL.dt
        guard = None
        if c.dead_guard and not live_mask(raw).all():                  # DRAFT: only records with dead samples
            if not c.m0:
                raise ValueError("dead-station guard needs M0 whitening")
            raw = np.array(raw, float)
            lv = live_mask(raw)
            for k in range(self.ns):                                   # dead samples at the live mean: no step
                if lv[k].any():
                    raw[k][:, ~lv[k]] = raw[k][:, lv[k]].mean(-1, keepdims=True)
                else:
                    raw[k] = 0.0
            MF = front_end(raw, self.kernel)
            n16 = MF.shape[-1]
            drop, m16, frac = dead_guard(lv, n16)
            drop = drop | (m16[:, ::c.noise_step].sum(1) < 10)
            from ..v2.m0 import inv_sqrt
            L = np.tile(np.eye(3), (self.ns, 1, 1))
            keep = np.flatnonzero(~drop)
            if keep.size:
                L[keep] = noise_covariance(MF[keep], mask=m16[keep], step=c.noise_step)
            if not keep.size:                                          # nothing live: no detection
                return Detections(np.zeros(0), np.zeros((0, 3)), np.zeros(0),
                                  {"method": "arm_d", "atoms": [], "atoms_per_window": [], "window_scores": [],
                                   "windows_at_kmax": 0, "dead_guard": {"dropped": np.flatnonzero(drop).tolist(),
                                                                        "live_fraction": np.round(frac, 4).tolist()}})
            W = inv_sqrt(L)
            W[drop] = 0.0
            Y = np.einsum("ijk,ikt->ijt", W, MF)
            Y *= m16[:, None, :]                                       # holes and their edges read as no data
            E = self.engine(None, W=W)
            q = onset_evidence(prob, dt_p, t0_p, t0, n16)
            q[drop] = 0.0
            guard = {"dropped": np.flatnonzero(drop).tolist(), "live_fraction": np.round(frac, 4).tolist()}
        else:
            MF = front_end(raw, self.kernel)
            n16 = MF.shape[-1]
            L = noise_covariance(MF, step=c.noise_step) if c.m0 else None
            Y = whiten(MF, L) if c.m0 else MF / (np.median(np.abs(MF), axis=(1, 2)) / 0.6745)[:, None, None]
            E = self.engine(L)
            q = onset_evidence(prob, dt_p, t0_p, t0, n16)
        t1 = t0 + n16 * dt if t1 is None else t1
        det_t, det_x, det_s, meta, per_window, win_scores = [], [], [], [], [], []
        start = t0
        while start < t1:
            w0 = start - c.pad_s                                       # window time 0 = record time w0
            j0 = int(np.floor((w0 - t0) / dt + 0.5))
            sl = np.zeros((self.ns, 3, self.nt)); qs = np.zeros((self.ns, 2, self.nt))
            a, b = max(j0, 0), min(j0 + self.nt, n16)
            if b > a:
                sl[:, :, a - j0:b - j0] = Y[:, :, a:b]
                qs[:, :, a - j0:b - j0] = q[:, :, a:b]
            atoms = adcg_loop(E, sl, qs, c.kmax, self.lag, thr=c.thr, near_km=c.near_km, kernel=self.kernel)
            for at in atoms:
                tor = t0 + j0 * dt + float(at["tau"])                  # record time of the origin
                if start <= tor < min(start + c.core_s, t1):
                    det_t.append(tor); det_x.append(np.asarray(at["x"], float)); det_s.append(gate_score(at))
                    meta.append({"s": float(at["s"]), "pair_gain": at.get("pair_gain")})
            per_window.append(len(atoms))
            win_scores.append([float(gate_score(at)) for at in atoms])   # every atom, pads included
            if log:
                log(f"window {start:.1f}-{start + c.core_s:.1f} s: {len(atoms)} atoms")
            start += c.core_s
        return Detections(np.array(det_t), np.array(det_x).reshape(-1, 3), np.array(det_s),
                          {"method": "arm_d", "atoms": meta, "atoms_per_window": per_window, "window_scores": win_scores,
                           "windows_at_kmax": int(sum(k >= c.kmax for k in per_window)),
                           **({"dead_guard": guard} if guard is not None else {}),
                           "gcal_sha256": None if self.cal is None else self.cal["sha256"], "config": {k: v for k, v in c.__dict__.items()
                                                                        if k != "extra" and not (k == "dead_guard" and not v)}})


def run_tuning_record(rec, manifest_dir, reader, weights="original", terms=None, cfg=None, arm=None, log=None):
    """arm D on one record of a tuning manifest written by ``ttmt.associate.records.write_manifest``.

    rec: the record's JSON entry (name, set_id, label, k, stations, subsets, prob, dataset); manifest_dir: its
    directory; reader: ``ttmt.synth.sets.SetReader(rec["set_id"], "tune")`` (the tuning partition only; the reader
    refuses every other partition). The k stations of the record (the subset of its events) are kept, waveforms
    ``reader.data(label)`` start at the truth's t0, picker probabilities come from rec["prob"][weights].
    terms: onset station terms (k, 2) in the subset's order. arm: a prebuilt ArmD for the same subset and model
    (records with the same set and k share it). Returns (Detections, arm)."""
    import os

    from ..associate import pickers
    from ..synth.realdata import pred_model
    if reader.set_id != rec["set_id"] or reader.partition != "tune":
        raise ValueError(f"reader {reader.set_id}/{reader.partition} for record {rec['name']} of {rec['set_id']}/tune")
    subs = {tuple(s) for s in rec["subsets"] if s is not None}
    if len(subs) != 1:
        raise ValueError(f"record {rec['name']}: {len(subs)} station subsets; arm D needs one per record")
    sub = list(next(iter(subs)))
    codes = [rec["stations"]["code"][i] for i in sub]
    STA = np.asarray(rec["stations"]["xyz"], float)[sub]
    model = pred_model(rec["dataset"])
    if arm is None:
        arm = ArmD(STA, model, terms, cfg)
    elif not np.array_equal(arm.STA, STA):
        raise ValueError("the prebuilt arm has other stations")
    truth = reader.truth(rec["label"])
    raw = reader.data(rec["label"])[sub]
    prob, dt_p, t0_p, _m = pickers.load_probabilities(os.path.join(manifest_dir, rec["prob"][weights]), codes)
    det = arm.run(raw, float(truth.t0), prob, dt_p, t0_p, t1=float(truth.t1), log=log)
    det.meta.update(record=rec["name"], set_id=rec["set_id"], label=rec["label"], k=int(rec["k"]), weights=weights)
    return det, arm
