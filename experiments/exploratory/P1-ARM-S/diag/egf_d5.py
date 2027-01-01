"""D5 (egf_card.md, "D4-D6"): arm S with the Kf kernel, with and without the ADR-0015 shape null, on D2b's 07-29
development scenes, per-stratum thresholds as D2b.

    python diag/egf_d5.py W > diag/egf_d5_out.txt

1. Kf measured on up to 20 `cal` sources of other days (not 07-28, D1's day; not 07-29, D2b's day): no leakage.
2. Known-truth check: D2b's pairs noise-free with the Kf Ricker as the true pulse (P on Z, S on the horizontals at
   the predicted times) must split 8/8 in [0.3, 1] for an arm to be read.
3. Real development scenes, thresholds = per-SNR-stratum p95 of the C1 nulls (>= 15 each).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import egf_d3 as T3  # noqa: E402

ES, D, B = T3.ES, T3.D, T3.B
W, DT = T3.W, T3.DT
FCS = np.arange(1.0, 6.0001, 0.25)


def kf_measure():
    from ttmt.kernel import ricker
    pool = [f for f in D.cal_all() if not any(int(ES.datetime(2019, 7, d, tzinfo=ES.timezone.utc).timestamp())
                                                  <= float(f["origin_utc_epoch"]) <
                                                  int(ES.datetime(2019, 7, d, tzinfo=ES.timezone.utc).timestamp()) + 86400
                                                  for d in (28, 29))]
    pool.sort(key=lambda r: ES.u_arm(r["scsn_id"]))
    t = np.arange(int(2.0 / DT)) * DT - 0.5
    sh = np.arange(-4, 5) * DT
    bank = {fc: np.stack([ricker(t - s, fc) for s in sh]) for fc in FCS}
    for fc in bank:
        bank[fc] /= np.linalg.norm(bank[fc], axis=1, keepdims=True)
    per_src = []
    for f in pool:
        if len(per_src) >= 20:
            break
        w = D.egf_any(f)
        if w is None:
            continue
        Y = D.front(w)
        x = D.xyz(f)
        best = []
        for ph in ("P", "S"):
            tph = ES.PRE + D.tp(x, ph)
            for i in range(Y.shape[0]):
                k0 = int(round((tph[i] - 0.5) / DT))
                seg = Y[i, :, k0:k0 + t.size]
                pre = Y[i, :, max(k0 - 32, 0):k0]
                if seg.shape[-1] < t.size or pre.shape[-1] < 8:
                    continue
                if np.mean(seg ** 2) < 8 * np.mean(pre ** 2):
                    continue
                sc = {fc: float(np.max(np.sum((bank[fc] @ seg.T) ** 2, axis=1))) for fc in FCS}
                best.append(max(sc, key=sc.get))
        if best:
            per_src.append(float(np.median(best)))
            print(f"Kf source {f['scsn_id']}: arrivals {len(best)}, median best fc {per_src[-1]:.2f} Hz", flush=True)
    kf = round(float(np.median(per_src)) * 4) / 4
    print(f"Kf = {kf:.2f} Hz (median over {len(per_src)} sources of other days)", flush=True)
    return kf


def patch(kf):
    import functools
    from ttmt import kernel as K
    from ttmt.p1 import arm_d, arm_s
    kern = K.Kernel(fc=kf, dt=K.DT_LEGACY)
    for m in (arm_d, arm_s):
        m.KERNEL = kern
    if not hasattr(arm_s, "_split_one_orig"):
        arm_s._split_one_orig = arm_s.split_one
    arm_s.split_one = functools.partial(arm_s._split_one_orig, kernel=kern)
    return kern


def ricker_scene(parts, kf, n):
    from ttmt.kernel import ricker
    raw = np.zeros((len(D.CODES), 3, n))
    tt = np.arange(n) / ES.FS
    for e, t in parts:
        x = D.xyz(e)
        for ph, comps in (("P", (2,)), ("S", (0, 1))):
            tph = t + D.tp(x, ph)
            for i in range(len(D.CODES)):
                for c in comps:
                    raw[i, c] += ricker(tt - tph[i], kf)
    # white noise at 1e-4 of the peak (peak SNR 1e4): the M0 noise covariance is singular on exactly zero noise
    return raw + 1e-4 * np.random.default_rng(B.SEED).standard_normal(raw.shape)


def main():
    from ttmt import datasets as DS
    from ttmt.atlas.schema import Detections
    from ttmt.p1.arm_d import ArmD
    from ttmt.p1.arm_s import ArmS, ArmSConfig
    from ttmt.synth.realdata import pred_model
    import seisbench.models as sbm
    sys.path.insert(0, str(ES.ROOT / "experiments/exploratory/V3-GEN-REALISM"))
    import run as V3

    kf = float(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2][0].isdigit() else kf_measure()   # argv[2]: the value printed by a first run
    patch(kf)
    STA, _s = DS.RIDGECREST.stations(list(D.CODES), D.CENTRE)
    arm_d = ArmD(STA, pred_model("ridgecrest_2019"))
    model = sbm.PhaseNet.from_pretrained("original")
    K = len(D.CODES)

    def probs(raw):
        P = V3.phasenet_probs(model, [raw], [0.0], list(D.CODES))
        dt = next(iter(P.values()))[2]; t0p = min(v[1] for v in P.values())
        m = max(len(v[0]) for v in P.values())
        pr = np.zeros((K, m, 2))
        for i, c in enumerate(D.CODES):
            for b, ph in enumerate("PS"):
                d, ts, _ = P[(f"{c[:4]}0", ph)]
                k0 = int(round((ts - t0p) / dt)); pr[i, k0:k0 + len(d), b] = d[:m - k0]
        return pr, dt, t0p

    up = "prior" in sys.argv           # D7: unread_prior in the second-atom search (needs its own check to pass)
    tag = ("Kf-prior" if up else "Kf") + ("-tp" if "truepicks" in sys.argv else "") + ("-noTOW2S" if "notow2s" in sys.argv else "")
    arms = {f"{tag}-null": ArmSConfig(varpro=True, reacquire=6, polish=3, unread_prior=up),
            f"{tag}-A2": ArmSConfig(varpro=True, reacquire=6, polish=3, shape_null=True, unread_prior=up)}
    sc = T3.scenes_for_day(B.SEED)
    n = int(ES.LEN * ES.FS)

    TP = "truepicks" in sys.argv       # addendum 25: picker effect vs arm effect; picks at model-predicted onsets of
    from ttmt.p1.arm_d import travel_times  # every true event (sd DT), replacing PhaseNet on the same real scenes
    STA_xyz = np.asarray(STA, float)

    def n_kind_keys():
        return ("analyst", "model")

    def n_kind_all():
        return n_kind

    PH = Path(sys.argv[1]) / "phases"
    NO_TOW2S = "notow2s" in sys.argv
    n_kind = {"analyst": 0, "model": 0}

    def analyst_tt(e):
        """addendum 26: SCSN analyst travel times (s after origin) per (station, phase) from the event's phase file."""
        out = {}
        f = PH / f"{e['scsn_id']}.phase"
        if f.exists():
            for ln in f.read_text().splitlines()[1:]:
                w = ln.split()
                if len(w) >= 10 and w[7] in ("P", "S"):
                    out.setdefault((w[1], w[7]), float(w[-1]))
        return out

    def true_q(pr, dtp, t0p, parts):
        """picks at each true event's onsets: analyst pick + injection shift (the EGF origin is placed at t), the
        1-D model arrival only where the analyst has no pick; the fraction of each kind is counted."""
        q = np.zeros_like(pr)
        kk = t0p + dtp * np.arange(pr.shape[1])
        for e, t in parts:
            tt = travel_times(np.asarray(D.xyz(e), float)[None], STA_xyz, pred_model("ridgecrest_2019"))[0]
            an = analyst_tt(e)
            for b, ph in enumerate("PS"):
                for i, c in enumerate(D.CODES):
                    if NO_TOW2S and c == "TOW2" and ph == "S":     # addendum 27 sensitivity: no TOW2 S pick at all
                        continue
                    a = an.get((c, ph))
                    n_kind["analyst" if a is not None else "model"] += 1
                    on = t + (a if a is not None else tt[b, i])
                    q[i, :, b] = np.maximum(q[i, :, b], np.exp(-0.5 * ((kk - on) / DT) ** 2))
        return q

    def test(raw, parts, cfg):
        pr, dtp, t0p = probs(raw)
        if TP:
            pr = true_q(pr, dtp, t0p, parts)
        e, t = parts[0]
        det = Detections([t], [D.xyz(e)], [1.0])
        out = ArmS(arm_d, cfg).run(raw, 0.0, pr, dtp, t0p, det)
        return float(out.meta["tests"][0]["gain"]), bool(out.meta["tests"][0]["split"])

    if "checked" in sys.argv:          # the corrected check (egf_d5_check.py, reading A) passed for these arms
        ok_arms = list(arms)
        print("known-truth: corrected check passed (diag/egf_d5_check_v3A_out.txt); the Ricker check of the first "
              "version is withdrawn (it was outside the arm's model class)", flush=True)
    else:
        ok_arms = []
        for name, cfg in arms.items():
            hits = [test(ricker_scene(p, kf, n), p, cfg)[1] for k, i, p, q in sc if k == "pair" and i[0] == T3.STRATA[0]]
            ok = len(hits) > 0 and all(hits)
            print(f"{name} known-truth (noise-free Kf Ricker pairs, [0.3, 1]): split {sum(hits)}/{len(hits)} -> "
                  f"{'PASS' if ok else 'FAIL'}", flush=True)
            if ok:
                ok_arms.append(name)
        if not ok_arms:
            print("no arm passed the known-truth check: real scenes not read")
            return
    rows = {a: [] for a in ok_arms}
    import pickle                       # checkpoint (cuts of 26-27 Dec and 27 Dec): one record per scene and arm,
    ck = Path(__file__).resolve().parent / "ckpt" / ("d5_" + tag + ("_near" if "near" in sys.argv else "") + ".pkl")
    ck.parent.mkdir(exist_ok=True)      # committed with the branch; a resumed run reuses it and reads no scene twice
    done = {}
    if ck.exists():
        with open(ck, "rb") as fh:
            while True:
                try:
                    j, a, row, nk = pickle.load(fh)
                except (EOFError, pickle.UnpicklingError, ValueError, TypeError):   # last record cut mid-write
                    break
                done[(j, a)] = (row, nk)
        print(f"checkpoint {ck.name}: {len(done)} scene-arm records reused", flush=True)
    for j, (kind, info, parts, q0) in enumerate(sc):
        if all((j, a) in done for a in ok_arms):
            for a in ok_arms:
                row, nk = done[(j, a)]
                rows[a].append(row)
                for k in n_kind_keys():
                    n_kind[k] += nk.get(k, 0)
            continue
        noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in D.CODES])
        noise -= noise.mean(-1, keepdims=True)
        raw = noise + sum(ES.place(ES.egf(W, e, D.CODES), n, t - ES.PRE) for e, t in parts)
        en = float(np.sum(D.scaled(D.front(raw))[0] ** 2))
        for a in ok_arms:
            before = dict(n_kind_all())
            g, s = test(raw, parts, arms[a])
            rows[a].append((kind, info, g, en))
            nk = {k: n_kind_all()[k] - before[k] for k in before}
            with open(ck, "ab") as fh:
                pickle.dump((j, a, (kind, info, g, en), nk), fh)
            print(f"{a} {kind} {'' if info is None else f'ratio {info[1]:.4f}'}: gain {g:.1f}, own split {s}", flush=True)
    for a in ok_arms:
        d = T3.read(rows[a], f"{a} real development")
        if d is not None:
            print(f"{a}: detected fraction in [0.3, 1] {B.frac(d.get(T3.STRATA[0], [])):.2f}", flush=True)
    if TP:
        tot = max(sum(n_kind.values()), 1)
        print(f"truepicks onsets: analyst {n_kind['analyst']} ({n_kind['analyst'] / tot:.1%}), 1-D model "
              f"{n_kind['model']} ({n_kind['model'] / tot:.1%})", flush=True)


if __name__ == "__main__":
    main()
