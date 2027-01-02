"""M6-SPLIT-EST3 (card.md here): known-truth audit of the 17/100 remainder of M6-SPLIT-EST2 step 1. Same seeds,
scenes and estimator as that step (spent diagnostic seeds; descriptive). For each repetition the final estimate is
compared with the truth-start fit after three substitutions: (a) the final state converged with its own splitting
(``converge_iso``, as the truth start is), (b) the final state with the true splitting, converged, (c) block-time
distance to the truth.

    PART=ctrl python run.py > ctrl_out.txt      # positive / negative controls of the classifier (5 repetitions)
    PART=diag python run.py > diag_out.txt      # the 100 repetitions of EST2 step 1
"""
import importlib.util
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("est2", HERE.parent / "M6-SPLIT-EST2" / "run.py")
E2 = importlib.util.module_from_spec(spec)
sys.modules["est2"] = E2
spec.loader.exec_module(E2)
import numpy as np  # noqa: E402
from ttmt.v2 import m6split as MS  # noqa: E402

E, R, K = E2.E, E2.R, E2.K
PART = os.environ.get("PART", "diag")
TOL = 1e-6


def conv(iso, resp, frames):
    MS.converge_iso(iso, R.E.G, resp, frames)
    return MS.iso_rss(iso, R.E.G, resp, frames)


def tdist(iso, Ts):
    """largest |T - T_true| (samples) over blocks with signal, and the number of blocks more than 2 samples off."""
    d = []
    for (_Yw, aw), T in zip(iso, Ts):
        for a in aw:
            g = (R.E.G[a["gi"]] @ a["m"]).reshape(2, 8, 3)
            has = np.any(g != 0, axis=2)
            d.append(np.abs(a["T"] - T)[has])
    d = np.concatenate(d)
    return float(d.max()), int(np.sum(d > 2.0))


def classify(re, rt, rec, res):
    if re <= rt * (1 + TOL):
        return "not worse"
    if rec <= rt * (1 + TOL):
        return "A convergence"
    if res <= rt * (1 + TOL):
        return "B splitting"
    return "C nuisance basin"


def setup(c, kind="step1"):
    MS.JOINT_TS[0], MS.TS_WIDE[0] = True, 8.0
    iso, Ts, phi_t, dt_t = E2.scenes(E2.SEED_DIAG_REC, E2.SEED_DIAG_SPLIT, c, "rec")
    return iso, Ts, phi_t, dt_t, *E.ctx()


def job_diag(c):
    iso, Ts, phi_t, dt_t, resp, frames, dmax = setup(c)
    iso0 = MS.copy_iso(iso)
    MS.estimate_iso_split(iso, R.E.G, resp, frames, dmax)
    re = MS.iso_rss(iso, R.E.G, resp, frames)
    rt, iso_t, _nb = E.rss_truth_start(iso0, Ts, phi_t, dt_t, resp, frames)
    a = MS.copy_iso(iso)
    rec = conv(a, resp, frames)
    b = MS.copy_iso(iso)
    for i in range(8):
        MS._set_iso(b, i, float(phi_t[i]), float(dt_t[i] / K.dt))
    res = conv(b, resp, frames)
    a0 = iso[0][1][0]
    ok = (np.abs(a0["dl"] * K.dt - dt_t) <= 0.02) & (E.phi_err(a0["phi"], phi_t) <= 15)
    tmax, nfar = tdist(iso, Ts)
    tmax_t, _ = tdist(iso_t, Ts)
    return dict(c=c, re=re, rt=rt, rec=rec, res=res, ok=int(ok.sum()), tmax=tmax, nfar=nfar, tmax_t=tmax_t,
                cls=classify(re, rt, rec, res))


def job_ctrl(c):
    """negative: the truth-start fit classified against itself (must be 'not worse'). positive: the truth-start fit
    with one P block time moved by +40 samples (beyond the +-24 re-acquisition), converged with the usual 2-sample
    bound; must come out worse than the truth start, not in A or B, with tmax >= 38."""
    iso, Ts, phi_t, dt_t, resp, frames, dmax = setup(c)
    rt, iso_t, _ = E.rss_truth_start(MS.copy_iso(iso), Ts, phi_t, dt_t, resp, frames)
    neg = classify(rt, rt, rt, rt)
    p = MS.copy_iso(iso_t)
    a = p[0][1][0]
    i = int(np.argmax(np.abs((R.E.G[a["gi"]] @ a["m"]).reshape(2, 8, 3)[0]).sum(axis=1)))
    a["T"][0, i] += 40.0
    a["anchor"] = a["T"].copy()
    rp = conv(p, resp, frames)
    q = MS.copy_iso(p)
    for j in range(8):
        MS._set_iso(q, j, float(phi_t[j]), float(dt_t[j] / K.dt))
    rq = conv(q, resp, frames)
    tmax, _ = tdist(p, Ts)
    pos = classify(rp, rt, rp, rq)
    return neg, pos, tmax


def main():
    t0 = time.time()
    print(f"M6-SPLIT-EST3 part {PART}; seeds {E2.SEED_DIAG_REC}/{E2.SEED_DIAG_SPLIT}; numpy {np.__version__}",
          flush=True)
    with mp.Pool(4) as pool:
        if PART == "ctrl":
            out = pool.map(job_ctrl, range(5), chunksize=1)
            negok = all(o[0] == "not worse" for o in out)
            posok = all(o[1] == "C nuisance basin" and o[2] >= 38 for o in out)
            for k, o in enumerate(out):
                print(f"  rep {k}: negative -> {o[0]}; positive (+40 samples) -> {o[1]}, tmax {o[2]:.1f}")
            print(f"CONTROLS: negative {'PASSES' if negok else 'FAILS'}; positive {'PASSES' if posok else 'FAILS'}")
        else:
            out = pool.map(job_diag, range(E2.NREP), chunksize=1)
            worse = [o for o in out if o["cls"] != "not worse"]
            print(f"reproduction: final RSS above the truth start in {len(worse)}/{len(out)} (EST2 step 1: 17)")
            for name in ("A convergence", "B splitting", "C nuisance basin"):
                s = [o for o in worse if o["cls"] == name]
                print(f"  {name}: {len(s)}")
            for o in worse:
                print(f"  rep {o['c']:3d} {o['cls']:17s} final-truth {o['re'] - o['rt']:9.1f} conv-own "
                      f"{o['rec'] - o['rt']:9.1f} conv-truesplit {o['res'] - o['rt']:9.1f} split ok {o['ok']}/8 "
                      f"tmax {o['tmax']:5.1f} (truth start {o['tmax_t']:4.1f}) blocks >2 samp {o['nfar']}")
            rec_all = np.array([o["rec"] - o["rt"] for o in out])
            print(f"after converging the final state (own splitting): above truth start in "
                  f"{int(np.sum([o['rec'] > o['rt'] * (1 + TOL) for o in out]))}/{len(out)}; median gap {np.median(rec_all):.1f}")
            print(f"stations with splitting recovered: {sum(o['ok'] for o in out)}/{8 * len(out)}")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
