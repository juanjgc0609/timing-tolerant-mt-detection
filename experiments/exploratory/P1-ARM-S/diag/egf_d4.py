"""D4 (egf_card.md, "D4-D6"): a repeated waveform (echo) inside the detection itself, leave-one-station-out.

    python diag/egf_d4.py W > diag/egf_d4_out.txt

Development only (D2b's 07-29 scenes and quiet windows, seed 20270101). Synthetic control first (the same real EGF
twice at the scene's delay and energy ratio); the real pairs are read only if it passes, per window variant.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import egf_d3 as T3  # noqa: E402  (sets the development day 07-29; reuses D2b's scene construction)

ES, D, B = T3.ES, T3.D, T3.B
W, DT = T3.W, T3.DT
LAGS = np.arange(2, 17)                      # 0.125-1.0 s at 16 Hz
VARIANTS = {"D4": 2, "D4w": 4}               # +-2 samples, +-0.25 s


def prewhite(x, p=4):
    """AR(p) residual of a (3, m) window (Yule-Walker on the concatenated components)."""
    v = x - x.mean(-1, keepdims=True)
    r = np.array([np.sum(v[:, :v.shape[-1] - k] * v[:, k:]) for k in range(p + 1)])
    if r[0] <= 0:
        return v
    R = np.array([[r[abs(i - j)] for j in range(p)] for i in range(p)])
    a = np.linalg.solve(R + 1e-9 * r[0] * np.eye(p), r[1:])
    out = v.copy()
    for k in range(1, p + 1):
        out[:, k:] -= a[k - 1] * v[:, :-k]
    return out[:, p:]


def side(Y, e, t):
    """(ns, len(LAGS)): normalised autocorrelation of the prewhitened P and S windows (mean of the two parts)."""
    x = D.xyz(e)
    out = np.zeros((Y.shape[0], LAGS.size))
    for ph in ("P", "S"):
        a, b = T3.WIN[ph]
        tph = t + D.tp(x, ph)
        for i in range(Y.shape[0]):
            k0, k1 = int(round((tph[i] + a) / DT)), int(round((tph[i] + b) / DT))
            w = prewhite(Y[i, :, max(k0, 0):min(k1, Y.shape[-1])])
            den = float(np.sum(w * w))
            if den > 0:
                out[i] += [float(np.sum(w[:, :-k] * w[:, k:])) / den / 2 for k in LAGS]
    return out


def gain(S, half):
    sc = []
    for i in range(S.shape[0]):
        k = int(np.argmax(np.delete(S, i, 0).mean(0)))
        sc.append(float(S[i, max(k - half, 0):k + half + 1].max()))
    return float(np.mean(sc))


def scene_side(kind, info, parts, q0, mode):
    n = int(ES.LEN * ES.FS)
    noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in D.CODES])
    noise -= noise.mean(-1, keepdims=True)
    if mode == "syn" and kind == "pair":
        (e1, t1), (_e2, t2) = parts
        g1 = ES.egf(W, e1, D.CODES)
        raw = noise + ES.place(g1, n, t1 - ES.PRE) + np.sqrt(info[1]) * ES.place(g1, n, t2 - ES.PRE)
    else:                                        # C1 nulls are the same in both modes (one real EGF)
        raw = noise + sum(ES.place(ES.egf(W, e, D.CODES), n, t - ES.PRE) for e, t in parts)
    Y, _sd = D.scaled(D.front(raw))
    e, t = parts[0]
    return side(Y, e, t), float(np.sum(Y ** 2))


def main():
    sc = T3.scenes_for_day(B.SEED)
    print(f"scenes {len(sc)} (nulls {sum(k == 'C1' for k, *_ in sc)})", flush=True)
    syn = [(k, i, scene_side(k, i, p, q, "syn")) for k, i, p, q in sc]
    passed = []
    for v, half in VARIANTS.items():
        det = T3.read([(k, i, gain(S, half), en) for k, i, (S, en) in syn], f"{v} control (+)")
        ok = det is not None and all(det.get(T3.STRATA[0], [False])) and B.frac(det.get(T3.STRATA[1], [])) >= 0.75
        print(f"{v} control: {'PASS' if ok else 'FAIL'}", flush=True)
        if ok:
            passed.append(v)
    if not passed:
        print("no variant passed its control: real scenes not read")
        return
    real = [(k, i, (S, en) if k == "C1" else scene_side(k, i, p, q, "real")) for (k, i, p, q), (_k, _i, (S, en))
            in zip(sc, syn)]
    for v in passed:
        d = T3.read([(k, i, gain(S, VARIANTS[v]), en) for k, i, (S, en) in real], f"{v} real development")
        if d is not None:
            print(f"{v}: detected fraction in [0.3, 1] {B.frac(d.get(T3.STRATA[0], [])):.2f}", flush=True)
            res = [(i, gain(S, VARIANTS[v]), en) for k, i, (S, en) in real if k == "pair"]
            nl = [(gain(S, VARIANTS[v]), en) for k, i, (S, en) in real if k == "C1"]
            med = float(np.median([en for _g, en in nl]))
            thr = (float(np.percentile([g for g, en in nl if en <= med], 95)),
                   float(np.percentile([g for g, en in nl if en > med], 95)))
            for tau in ES.DTAUS:
                hit = [g > thr[1 if en > med else 0] for (i, g, en), (k, _i, p, _q) in
                       zip(res, [x for x in sc if x[0] == "pair"]) if abs((p[1][1] - p[0][1]) - tau) < 1e-6]
                print(f"{v} tau {tau:.3f} s: detected {sum(hit)}/{len(hit)} (all strata)", flush=True)


if __name__ == "__main__":
    main()
