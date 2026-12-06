"""M6-SPLIT-EST (card.md here): known-truth diagnosis of the S-splitting estimator of ``ttmt.v2.m6split``.

    PART=diag python run.py > diag_out.txt          # the 100 events of M6-SPLIT-AUDIT part 1, 1 and 10 events
    PART=ctrl python run.py > ctrl_out.txt          # positive (high SNR, delta >= 0.1 s) and negative (no split)
"""
import importlib.util
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("audit", HERE.parent / "M6-SPLIT-AUDIT" / "run.py")
A = importlib.util.module_from_spec(spec)
sys.modules["audit"] = A
spec.loader.exec_module(A)
import numpy as np  # noqa: E402
from ttmt.v2 import m6, m6split as MS  # noqa: E402

B, R, K = A.B, A.R, A.K
SEED_POS, SEED_NEG = 20261181, 20261182                     # controls, declared in card.md
PART = os.environ.get("PART", "diag")
NPH, NDL = 48, 41                                           # profile grid: 3.75 deg, 0.005 s
PH = np.arange(NPH) * np.pi / NPH
DL = np.linspace(0.0, MS.DMAX_S, NDL)


def fit_one(Y, q):
    aw = m6.adcg_loop(R.E, Y, q, 1, R.LAG, thr=None)
    for a in aw:
        a.update(anchor=a["T"].copy(), bound=np.full(a["T"].shape, 2.0), phi=np.zeros(8), dl=np.zeros(8))
    return aw


def ctx():
    return m6._Resp(K), MS.Frames(R.E.XN, R.E.STA), MS.DMAX_S / K.dt


def station_cost(iso, i, resp, frames):
    """the cost estimate_split minimises at station i (window empty; iso windows' tensors and times fixed)."""
    return MS._iso_cost(iso, i, R.E.G, resp, frames)


def true_T(src):
    """model block times (samples) of a source [x, tau, m, stat] at the 8 stations."""
    x, tau, _m, stat = src
    d = np.linalg.norm(R.STA - x, axis=1)
    return (np.stack([d / B.S.VP, d / B.S.VS]) + tau + stat) / B.S.DT


def rss_truth_start(iso0, Ts, phi_t, dt_t, resp, frames):
    """the joint fit started at the truth: block times at the true arrivals, splitting held at the truth, tensors and
    times refitted to convergence (times bounded around the true arrivals). Total RSS of the windows."""
    iso = MS.copy_iso(iso0)
    for (Yw, aw), T in zip(iso, Ts):
        for a in aw:
            a["T"], a["anchor"] = T.copy(), T.copy()
    for i in range(8):
        MS._set_iso(iso, i, float(phi_t[i]), float(dt_t[i] / K.dt))
    MS.converge_iso(iso, R.E.G, resp, frames)
    return MS.iso_rss(iso, R.E.G, resp, frames)


def analyse(iso, Ts, phi_t, dt_t, resp, frames, dmax):
    """estimate as M6-SPLIT-AUDIT part 1; total RSS at the estimate against the fit started at the truth; per station
    the cost estimate_split minimises at the final state: at the estimate, at the truth, and its profile minimum."""
    iso0 = MS.copy_iso(iso)
    MS.joint_refit(np.zeros_like(iso[0][0]), [], R.E.G, resp, frames, "station", dmax, iso=iso)
    rss_e = MS.iso_rss(iso, R.E.G, resp, frames)
    rss_t = rss_truth_start(iso0, Ts, phi_t, dt_t, resp, frames)
    a0 = iso[0][1][0]
    ph_e, dl_e = a0["phi"].copy(), a0["dl"].copy()
    rows = []
    for i in range(8):
        c = station_cost(iso, i, resp, frames)
        ce, ct = c(ph_e[i], dl_e[i]), c(phi_t[i], dt_t[i] / K.dt)
        prof = np.array([[c(p, d / K.dt) for d in DL] for p in PH])
        j, k = np.unravel_index(np.argmin(prof), prof.shape)
        rows.append(dict(ce=ce, ct=ct, cmin=float(prof[j, k]), ph_min=PH[j], dl_min=DL[k], ph_e=ph_e[i],
                         dl_e=dl_e[i] * K.dt, dts=float((a0["T"][1, i] - Ts[0][1, i]) * B.S.DT)))
    return rows, rss_e, rss_t


def job_diag(args):
    nev, c = args
    key = (A.SEED_REC, 1, c)
    phi_t, dt_t = A.truth(key)
    resp, frames, dmax = ctx()
    srcs, Y, q, _ = B.scene(key, "C1", "rec")
    iso = [(np.asarray(Y, float), fit_one(Y, q))]
    Ts = [true_T(srcs[0])]
    if nev == 10:                                        # the 10 isolated events of part 1 (descriptive line there)
        iso, Ts10 = [], []
        for w in range(10):
            B.SPLIT.update(on=True, phi=phi_t, dt=dt_t)
            try:
                _s, Yw, qw = R._scene((A.SEED_REC + 2000, 1, c, w), "C1", True)
            finally:
                B.SPLIT["on"] = False
            iso.append((np.asarray(Yw, float), fit_one(Yw, qw)))
            Ts10.append(true_T(_s[0]))
        Ts = Ts10
    rows, rss_e, rss_t = analyse(iso, Ts, phi_t, dt_t, resp, frames, dmax)
    return phi_t, dt_t, rows, rss_e, rss_t


def phi_err(a, b):
    return A.phi_err(np.asarray(a), np.asarray(b))


def report(nev, out):
    st = [(o[0][i], o[1][i], r) for o in out for i, r in enumerate(o[2])]
    pt = np.array([s[0] for s in st]); dt = np.array([s[1] for s in st])
    ce = np.array([s[2]["ce"] for s in st]); ct = np.array([s[2]["ct"] for s in st])
    cm = np.array([s[2]["cmin"] for s in st])
    ok_e = (np.abs(np.array([s[2]["dl_e"] for s in st]) - dt) <= 0.02) & (phi_err([s[2]["ph_e"] for s in st], pt) <= 15)
    ok_m = (np.abs(np.array([s[2]["dl_min"] for s in st]) - dt) <= 0.02) & (phi_err([s[2]["ph_min"] for s in st], pt) <= 15)
    tol = 1e-6 * np.maximum(np.abs(ce), 1.0)
    search = ct < ce - tol                       # truth cheaper than the estimate: the search missed it
    gap = ce - cm
    rss_e = np.array([o[3] for o in out]); rss_t = np.array([o[4] for o in out])
    print(f"\n{nev} event(s), {len(out)} events x 8 stations = {len(st)} stations")
    print(f"  estimate within tolerance (0.02 s, 15 deg): {ok_e.sum()}/{len(st)} = {ok_e.mean():.3f}")
    print(f"  profile minimum within tolerance:           {ok_m.sum()}/{len(st)} = {ok_m.mean():.3f}")
    print(f"  cost at truth < cost at estimate (search): {search.sum()}/{len(st)} = {search.mean():.3f}; "
          f"median (ce - ct) {np.median(ce - ct):.2f}")
    print(f"  estimate above the profile minimum by > 1e-6 rel: {(gap > tol).sum()}/{len(st)}; median gap {np.median(gap):.3f}")
    print(f"  stations where the estimate misses but the profile minimum is right: {(~ok_e & ok_m).sum()}; "
          f"where the profile minimum itself is off the truth: {(~ok_m).sum()}")
    print(f"  TOTAL RSS, fit started at the truth (true times, true splitting held) minus the estimate: median "
          f"{np.median(rss_t - rss_e):.2f}; truth lower in {(rss_t < rss_e - 1e-6 * rss_e).sum()}/{len(out)} events "
          f"= {np.mean(rss_t < rss_e - 1e-6 * rss_e):.3f}")
    dts = np.array([s[2]["dts"] for s in st])
    print(f"  S block time minus true S arrival at the estimate: median {np.median(dts):+.3f} s; correlation with true "
          f"delta minus estimated delta {np.corrcoef(dts, dt - np.array([s[2]['dl_e'] for s in st]))[0, 1]:+.2f}")
    if (~ok_m).sum():
        sub = ~ok_m
        print(f"  off-truth profile minima: median |dl_min - dl| {np.median(np.abs(np.array([s[2]['dl_min'] for s in st])[sub] - dt[sub])):.3f} s,"
              f" dl_min = 0 at {(np.array([s[2]['dl_min'] for s in st])[sub] == 0).sum()}, median phi err "
              f"{np.median(phi_err(np.array([s[2]['ph_min'] for s in st])[sub], pt[sub])):.1f} deg; median (ct - cmin) "
              f"{np.median((ct - cm)[sub]):.2f}", flush=True)
    srch = np.mean(rss_t < rss_e - 1e-6 * rss_e)
    s = "SEARCH" if srch > 0.10 else ("COST FUNCTION" if (~ok_m).mean() > 0.20 else "IDENTIFIABILITY")
    print(f"  reading (card.md): {s}")


def job_ctrl(args):
    kind, c = args
    key = ((SEED_POS if kind == "pos" else SEED_NEG), 1, c)
    rs = np.random.default_rng(list(key) + [7])
    phi_t, dt_t = rs.uniform(0, np.pi, 8), rs.uniform(0.1, 0.2, 8)
    snr0 = R.J.SNR
    R.J.SNR = 100.0 if kind == "pos" else snr0
    B.SPLIT.update(on=(kind == "pos"), phi=phi_t, dt=dt_t)
    try:
        srcs, Y, q = R._scene(key, "C1", True, None, R.J.STRATA["near"])
    finally:
        B.SPLIT["on"] = False
        R.J.SNR = snr0
    resp, frames, dmax = ctx()
    iso = [(np.asarray(Y, float), fit_one(Y, q))]
    MS.joint_refit(np.zeros_like(iso[0][0]), [], R.E.G, resp, frames, "station", dmax, iso=iso)
    a0 = iso[0][1][0]
    return phi_t, dt_t, a0["phi"].copy(), a0["dl"].copy() * K.dt


def main():
    t0 = time.time()
    print(f"M6-SPLIT-EST part {PART}; part-1 seeds {A.SEED_REC}/{A.SEED_SPLIT}, controls {SEED_POS}/{SEED_NEG}; "
          f"profile grid {NPH} x {NDL}; numpy {np.__version__}", flush=True)
    with mp.Pool(4) as pool:
        if PART == "diag":
            for nev in (1, 10):
                report(nev, pool.map(job_diag, [(nev, c) for c in range(100)], chunksize=1))
        else:
            pos = pool.map(job_ctrl, [("pos", c) for c in range(100)], chunksize=1)
            pt = np.concatenate([o[0] for o in pos]); dt = np.concatenate([o[1] for o in pos])
            pe = np.concatenate([o[2] for o in pos]); de = np.concatenate([o[3] for o in pos])
            ok = (np.abs(de - dt) <= 0.02) & (A.phi_err(pe, pt) <= 15)
            print(f"positive control (SNR 100, delta in [0.1, 0.2] s, one event): {ok.sum()}/{ok.size} = {ok.mean():.3f}"
                  f" of stations recovered (pass >= 0.95: {'PASSES' if ok.mean() >= 0.95 else 'FAILS'}); median delta "
                  f"err {np.median(np.abs(de - dt)):.3f} s, median phi err {np.median(A.phi_err(pe, pt)):.1f} deg", flush=True)
            neg = pool.map(job_ctrl, [("neg", c) for c in range(100)], chunksize=1)
            de = np.concatenate([o[3] for o in neg])
            ok = de <= 0.02
            print(f"negative control (no splitting, SNR 12, one event): delta <= 0.02 s at {ok.sum()}/{ok.size} = "
                  f"{ok.mean():.3f} (pass >= 0.90: {'PASSES' if ok.mean() >= 0.90 else 'FAILS'}); median delta "
                  f"{np.median(de):.3f} s", flush=True)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
