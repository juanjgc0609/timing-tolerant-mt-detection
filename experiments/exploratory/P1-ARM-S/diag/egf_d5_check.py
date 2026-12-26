"""D5 corrected known-truth check (review of 26 Dec): pairs in arm S's own model class (``m6.model``: lattice
radiation x kernel response, at the D-3 station geometry), co-located (D2b's near pairs, <= 3 km, else <= 5 km),
in real 07-29 noise (whitened as arm S does); the reference K2 must pass first, then Kf (null and A2).

    python diag/egf_d5_check.py W near KF > diag/egf_d5_check_out.txt

Truth amplitudes: each source's model energy equals its real EGF's whitened energy in the same noise window, so
the energy ratio and SNR are the scene's. Gate: 8/8 split in [0.3, 1] (as D2b's synthetic control).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import egf_d5 as T5  # noqa: E402

T3, D, ES, B = T5.T3, T5.D, T5.ES, T5.B
W = T3.W


def run(kname, fc, cfgs, scenes):
    from ttmt import datasets as DS
    from ttmt.kernel import Kernel, DT_LEGACY
    from ttmt.p1 import arm_s as AS
    from ttmt.p1.arm_d import ArmD, front_end
    from ttmt.v2.m0 import noise_covariance, whiten
    from ttmt.v2.m6 import _Resp, model
    from ttmt.synth.realdata import pred_model
    kern = T5.patch(fc)
    resp = _Resp(kern)
    STA, _ = DS.RIDGECREST.stations(list(D.CODES), D.CENTRE)
    d = ArmD(STA, pred_model("ridgecrest_2019"))
    lagT = np.asarray(d.lag, float).T
    n = int(ES.LEN * ES.FS)
    rng = np.random.default_rng(20270104)
    out = {c: [] for c in cfgs}
    for kind, info, parts, q0 in scenes:
        if kind == "single":
            parts = parts[:1]
        noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in D.CODES])
        noise -= noise.mean(-1, keepdims=True)
        MF = front_end(noise)
        L = noise_covariance(MF, step=d.cfg.noise_step)
        Yn = whiten(MF, L)
        E = d.engine(L)
        j0 = 160
        sl = Yn[:, :, j0:j0 + d.nt].copy()
        tj1 = len(E.taus) // 2
        atoms, ens = [], []
        for k, (e, t) in enumerate(parts):
            gi = int(np.argmin(np.linalg.norm(E.XN - D.xyz(e)[None], axis=1)))
            tj = int(np.argmin(np.abs(np.asarray(E.taus) - (E.taus[tj1] + (t - parts[0][1])))))
            a = {"gi": gi, "T": np.asarray(E.tpred[gi, tj], float) + lagT, "m": rng.standard_normal(6)}   # (2, ns)
            Ye = whiten(front_end(noise + ES.place(ES.egf(W, e, D.CODES), n, t - ES.PRE)), L) - Yn
            ens.append(float(np.sum(Ye ** 2)))
            M = model([a], E.G, sl.shape, resp)
            a["m"] *= np.sqrt(ens[-1] / max(float(np.sum(M ** 2)), 1e-30))
            atoms.append(a)
            if k == 0:
                seed = (np.asarray(E.XN[gi], float), float(E.taus[tj]))
        Y = sl + model(atoms, E.G, sl.shape, resp)
        qs = np.zeros((len(D.CODES), 2, d.nt))
        kk = np.arange(d.nt)
        for a in (atoms[:1] if FIRST_ONLY else atoms):     # check v3: synthetic picks (sd 1 sample) at true onsets
            on = a["T"] - lagT
            for b in range(2):
                for i in range(len(D.CODES)):
                    qs[i, b] = np.maximum(qs[i, b], np.exp(-0.5 * ((kk - on[b, i]) / PICK_SD) ** 2))
        if ORACLE:                     # audit (rule 39): fits started at the true atoms, gain >= 0 expected
            from ttmt.v2.m6 import joint_refit, free_one_event_joint
            tr = [dict(a, T=a["T"].copy(), anchor=a["T"].copy(), bound=np.full(a["T"].shape, 2.0)) for a in atoms]
            _a, _R, rss2 = joint_refit(Y, tr, E.G, resp)
            rss1 = free_one_event_joint(Y, [], dict(atoms[0], T=atoms[0]["T"].copy()), E.G, resp)
            print(f"{kname} oracle {kind} ratio {info[1]:.3f}: rss one-event free {rss1:.4g}, rss true-start "
                  f"{'two' if len(atoms) > 1 else 'one'}-atom {rss2:.4g}, gain {rss1 - rss2:.4g}", flush=True)
            continue
        for c, cfg in cfgs.items():
            r = AS.split_one(E, Y, qs, d.lag, [seed], 0, cfg)
            out[c].append(("single" if kind == "single" else info, r["gain"], r["split"]))
            if AUDIT and kind == "pair" and r["atoms"]:
                for k, (a, b) in enumerate(zip(atoms, r["atoms"])):
                    print(f"  audit atom {k}: truth node {a['gi']} found node {b['gi']} "
                          f"({float(np.linalg.norm(E.XN[a['gi']] - E.XN[b['gi']])):.1f} km), "
                          f"max |T found - T truth| {float(np.max(np.abs(b['T'] - a['T']))):.1f} samples", flush=True)
            print(f"{kname} {c} {kind} ratio {info[1]:.3f} (model energies {ens[0]:.3g}, {ens[-1]:.3g}): gain {r['gain']}, "
                  f"split {r['split']}", flush=True)
    res = {}
    for c, v in list(out.items()):
        sg = [s for i, g, s in v if i == "single"]
        v = [x for x in v if x[0] != "single"]
        if sg:
            neg = sum(sg) <= 3
            print(f"{kname} {c}: negative control (single events) split {sum(sg)}/{len(sg)} (limit 3) -> "
                  f"{'PASS' if neg else 'FAIL'}", flush=True)
        else:
            neg = False                # no single-event scenes: the negative control cannot pass (review addendum 20)
        top = [s for i, g, s in v if i[0] == T3.STRATA[0]]
        res[c] = len(top) > 0 and all(top) and neg
        print(f"{kname} {c}: positive [0.3, 1] split {sum(top)}/{len(top)} -> {'PASS' if res[c] else 'FAIL'}; other strata "
              + ", ".join(f"{sum(s for i, g, s in v if i[0] == st)}/{sum(i[0] == st for i, g, s in v)}"
                          for st in T3.STRATA[1:]), flush=True)
    return res


ORACLE = "oracle" in sys.argv
FIRST_ONLY = "first" in sys.argv
PICK_SD = 2.0 if "sd2" in sys.argv else 1.0   # addendum 23: the gate reading uses sd 1 sample; sd 2 reported      # check v3 reading B (descriptive): picks of the first event only
AUDIT = "audit" in sys.argv          # print found vs true atoms (descriptive, rule 39)


def main():
    from ttmt.p1.arm_s import ArmSConfig
    kf = float(sys.argv[3])
    pairs = [x for x in T3.scenes_for_day(B.SEED) if x[0] == "pair"]
    # negative control (review addendum 19): the first member of every near pair alone, same noise window; the
    # limit, written before the run: at most 3 split of up to 32 (about 10 %)
    pairs = pairs + [("single",) + tuple(x[1:]) for x in pairs]
    up = "prior" in sys.argv          # D7: unread cells read at their predicted onsets in the second-atom search
    base = {"null": ArmSConfig(varpro=True, reacquire=6, polish=3, unread_prior=up),
            "A2": ArmSConfig(varpro=True, reacquire=6, polish=3, shape_null=True, unread_prior=up)}
    if ORACLE:
        run("K2", 2.0, {}, pairs)
        return
    if AUDIT:
        run("K2", 2.0, {"null": base["null"]}, [x for x in pairs if x[0] == "pair" and x[1][0] == T3.STRATA[0]])
        return
    ref = run("K2", 2.0, {"null": base["null"]}, pairs)
    if not ref["null"]:
        print("reference K2 fails the check: the check does not work, Kf not judged")
        return
    run(f"Kf{kf:.2f}", kf, base, pairs)


if __name__ == "__main__":
    main()
