"""M6-SPLIT-EST2 (card.md here): the S-splitting estimator with 10 isolated events per station, after the search fix
(``m6split.estimate_iso_split``: joint search of splitting and S times with TS_WIDE 8, re-acquisition of every block
time over +- 24 samples, estimate again).

    PART=step1 python run.py > step1_out.txt     # search criterion on the diagnostic seeds of M6-SPLIT-EST part 3
    PART=rec   python run.py > rec_out.txt       # recovery, new seeds
    PART=pos   python run.py > pos_out.txt       # positive control, new seed
    PART=neg   python run.py > neg_out.txt       # negative control, new seed
"""
import importlib.util
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("est", HERE.parent / "M6-SPLIT-EST" / "run.py")
E = importlib.util.module_from_spec(spec)
sys.modules["est"] = E
spec.loader.exec_module(E)
import numpy as np  # noqa: E402
from ttmt.v2 import m6split as MS  # noqa: E402

A, B, R, K = E.A, E.B, E.R, E.K
SEED_DIAG_REC, SEED_DIAG_SPLIT = 20261191, 20261194     # step 1: the seeds where 93/100 events ended worse
SEED_REC, SEED_SPLIT = 20261201, 20261204               # EST2 recovery (new, rule 16)
SEED_POS, SEED_NEG = 20261202, 20261203                 # EST2 controls (new)
NEV, NREP = 10, 100
PART = os.environ.get("PART", "step1")


def scenes(seed_rec, seed_split, c, kind):
    """10 isolated events sharing the station splitting. kind: rec (SNR 12, delta U[0.02, 0.2] s), pos (SNR 100,
    delta U[0.1, 0.2] s), neg (SNR 12, no splitting)."""
    key = (seed_rec, 1, c)
    rs = np.random.default_rng([seed_split] + list(key))
    phi_t = rs.uniform(0, np.pi, 8)
    dt_t = rs.uniform(0.1, 0.2, 8) if kind == "pos" else rs.uniform(0.02, 0.2, 8)
    snr0 = R.J.SNR
    R.J.SNR = 100.0 if kind == "pos" else snr0
    iso, Ts = [], []
    try:
        for w in range(NEV):
            B.SPLIT.update(on=(kind != "neg"), phi=phi_t, dt=dt_t)
            try:
                srcs, Yw, qw = R._scene((seed_rec, 1, c, w), "C1", True, None, R.J.STRATA["near"])
            finally:
                B.SPLIT["on"] = False
            iso.append((np.asarray(Yw, float), E.fit_one(Yw, qw)))
            Ts.append(E.true_T(srcs[0]))
    finally:
        R.J.SNR = snr0
    return iso, Ts, phi_t, (np.zeros(8) if kind == "neg" else dt_t)


def pol_info(iso, phi_t, frames):
    """per station, mean over the events of |sin 2(psi - phi_true)|, psi the fitted S polarisation angle in the ray
    frame (descriptive stratification; fitted, not true, tensors)."""
    out = np.zeros(8)
    for i in range(8):
        v = []
        for _Yw, aw in iso:
            for a in aw:
                g = (R.E.G[a["gi"]] @ a["m"]).reshape(2, 8, 3)[1, i]
                fr = frames(a["gi"])
                v.append(abs(np.sin(2 * (np.arctan2(g @ fr[1][i], g @ fr[0][i]) - phi_t[i]))))
        out[i] = np.mean(v)
    return out


def job(args):
    kind, c = args
    MS.JOINT_TS[0], MS.TS_WIDE[0] = True, 8.0             # as adcg_loop(joint_ts=True)
    sr, ss = {"step1": (SEED_DIAG_REC, SEED_DIAG_SPLIT), "rec": (SEED_REC, SEED_SPLIT),
              "pos": (SEED_POS, SEED_POS), "neg": (SEED_NEG, SEED_NEG)}[kind]
    iso, Ts, phi_t, dt_t = scenes(sr, ss, c, "rec" if kind == "step1" else kind)
    resp, frames, dmax = E.ctx()
    iso0 = MS.copy_iso(iso)
    MS.estimate_iso_split(iso, R.E.G, resp, frames, dmax)
    rss_e = MS.iso_rss(iso, R.E.G, resp, frames)
    rss_t = E.rss_truth_start(iso0, Ts, phi_t, dt_t, resp, frames)[0] if kind in ("step1", "rec") else np.nan
    a0 = iso[0][1][0]
    return phi_t, dt_t, a0["phi"].copy(), a0["dl"].copy() * K.dt, rss_e, rss_t, pol_info(iso, phi_t, frames)


def main():
    t0 = time.time()
    print(f"M6-SPLIT-EST2 part {PART}; {NEV} events per station, {NREP} repetitions; numpy {np.__version__}", flush=True)
    if PART in ("step1", "rec") and not E.instrument_noisefree():
        return
    with mp.Pool(4) as pool:
        out = pool.map(job, [(PART, c) for c in range(NREP)], chunksize=1)
    pt = np.concatenate([o[0] for o in out]); dt = np.concatenate([o[1] for o in out])
    pe = np.concatenate([o[2] for o in out]); de = np.concatenate([o[3] for o in out])
    info = np.concatenate([o[6] for o in out])
    ok = (np.abs(de - dt) <= 0.02) & (A.phi_err(pe, pt) <= 15)
    if PART in ("step1", "rec"):
        re, rt = np.array([o[4] for o in out]), np.array([o[5] for o in out])
        worse = int(np.sum(re > rt + 1e-6 * rt))
        print(f"RSS check: final RSS above the truth start (rel tol 1e-6) in {worse}/{NREP} events "
              f"(median final - truth start {np.median(re - rt):.1f})"
              + (f"; step-1 criterion <= 5: {'PASSES' if worse <= 5 else 'FAILS'}" if PART == "step1" else
                 " (descriptive)"), flush=True)
    if PART == "neg":
        okn = de <= 0.02
        print(f"negative control (no splitting, SNR 12): delta <= 0.02 s at {okn.sum()}/{okn.size} = {okn.mean():.3f} "
              f"(pass >= 0.90: {'PASSES' if okn.mean() >= 0.90 else 'FAILS'}); median delta {np.median(de):.3f} s")
    else:
        lab = {"step1": "descriptive", "rec": "pass >= 0.80", "pos": "pass >= 0.95"}[PART]
        thr = {"step1": None, "rec": 0.80, "pos": 0.95}[PART]
        print(f"recovery (0.02 s, 15 deg): {ok.sum()}/{ok.size} = {ok.mean():.3f} ({lab}"
              + (f": {'PASSES' if ok.mean() >= thr else 'FAILS'}" if thr else "") + f"); delta >= 0.05 s: "
              f"{ok[dt >= 0.05].mean():.3f}; median delta err {np.median(np.abs(de - dt)):.3f} s, median phi err "
              f"{np.median(A.phi_err(pe, pt)):.1f} deg")
        for lo, hi in ((0.0, 0.4), (0.4, 0.7), (0.7, 1.01)):
            s = (info >= lo) & (info < hi)
            print(f"  stratum mean|sin 2(psi - phi)| in [{lo}, {min(hi, 1.0)}]: {s.sum()} stations, recovery "
                  f"{(ok[s].mean() if s.sum() else float('nan')):.3f} (descriptive)")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
