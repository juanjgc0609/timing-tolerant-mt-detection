"""ARM-S-CAL: real pulse mismatch, second statistic (cal_card.md, "Second statistic"): misfit of the 2 Hz kernel
pulse with free time and sign, noise-corrected, read on the generator's scale s. Controls first. Needs
TTMT_DATA_ROOT.

    python cal_realmismatch2.py > cal_realmismatch2_out.txt
"""
import numpy as np
from scipy.signal import hilbert

from cal_realmismatch import DT, NW, PRE, prep
from ttmt.kernel import ricker

NPRE = int(round(2.0 / DT))
T = np.arange(NW) * DT - PRE
SH = np.arange(-16, 17) / 64.0                       # +-0.25 s, 1/64 s
W = np.stack([ricker(T - sh, 2.0) for sh in SH])
W /= np.linalg.norm(W, axis=1, keepdims=True)
SGRID = np.round(np.arange(0, 3.0001, 0.1), 2)


def misfit(x):
    return 1.0 - float(np.max((W @ x) ** 2) / (x @ x))


def corrected(x, sig2):
    e = float(x @ x)
    if e < 2 * NW * sig2:
        return np.nan
    return float(np.clip((e * misfit(x) - NW * sig2) / (e - NW * sig2), 0, 1))


def pulse(s, rng):
    k = np.exp(s * rng.uniform(np.log(0.7), np.log(1.4)))
    ph = np.deg2rad(rng.uniform(-45 * s, 45 * s))
    w = ricker(T - rng.uniform(-0.1, 0.1), 2.0 * k)
    return np.cos(ph) * w + np.sin(ph) * np.imag(hilbert(w))


def curve(rng, n=4000):
    return np.array([np.median([misfit(pulse(s, rng)) for _ in range(n)]) for s in SGRID])


def s_eff(M, m):
    if m > M[-1]:
        return np.inf
    return float(np.interp(m, M, SGRID))          # M is increasing in s (checked in main)


def control(s, M, rng, n=200):
    ms = []
    for _ in range(n):
        x = pulse(s, rng)
        x = x / np.abs(x).max() * 10
        pre = rng.standard_normal(NPRE)
        ms.append(corrected(x + rng.standard_normal(NW), float(np.mean(pre ** 2))))
    return s_eff(M, np.nanmedian(ms))


def arrivals(lib):
    rows = []
    for ev, E in enumerate(lib):
        for i in range(E.wave.shape[0]):
            d16 = prep(E.wave[i])
            for b in range(2):
                if not (np.isfinite(E.arr[i, b]) and E.pick_snr[i, b] >= 8):
                    continue
                a = int(round((E.arr[i, b] - E.t_cut - PRE) / DT))
                if a - NPRE < 0 or a + NW > d16.shape[-1]:
                    continue
                if b == 0:
                    x, pre = d16[2, a:a + NW], d16[2, a - NPRE:a]
                else:
                    H = d16[:2, a:a + NW]
                    _u, sv, vt = np.linalg.svd(H, full_matrices=False)
                    x = vt[0] * sv[0]
                    pre = d16[:2, a - NPRE:a]
                sig2 = float(np.mean(np.square(pre))) if b == 0 else float(np.mean(np.sum(np.square(pre), 0)) / 2)
                rows.append((ev, b, corrected(x, sig2), misfit(x)))
    return np.array(rows)


if __name__ == "__main__":
    rng = np.random.default_rng(20261226)
    M = curve(rng)
    assert np.all(np.diff(M) > 0), M
    print("generator curve M(s) (median misfit): " + ", ".join(f"{s:.1f}:{m:.3f}" for s, m in zip(SGRID, M)), flush=True)
    cp, cn = control(1.0, M, rng), control(0.0, M, rng)
    okp, okn = 0.8 <= cp <= 1.2, cn <= 0.25
    print(f"control (+) s=1: s_eff {cp:.2f} -> {'PASS' if okp else 'FAIL'}", flush=True)
    print(f"control (-) s=0: s_eff {cn:.2f} -> {'PASS' if okn else 'FAIL'}", flush=True)
    if not (okp and okn):
        raise SystemExit("a control failed: real figures not read")
    from ttmt.synth import realdata as RD
    lib = RD.egf_library(RD.load_record("ridgecrest_2019"))
    R = arrivals(lib)
    K = R[np.isfinite(R[:, 2])]
    print(f"events {len(lib)}; arrivals with pick SNR >= 8: {len(R)}; kept after the noise floor: {len(K)};"
          f" events {len(np.unique(K[:, 0]))}", flush=True)
    for name, m in (("P", K[:, 1] == 0), ("S", K[:, 1] == 1), ("all", np.ones(len(K), bool))):
        S = K[m]
        if len(S) < 3:
            print(f"{name}: n {len(S)} (too few)")
            continue
        evs = np.unique(S[:, 0])
        bs = []
        for _ in range(2000):
            pick = rng.choice(evs, len(evs))
            bs.append(s_eff(M, np.median(np.concatenate([S[S[:, 0] == e, 2] for e in pick]))))
        lo, hi = np.percentile(bs, [2.5, 97.5])
        se = s_eff(M, np.median(S[:, 2]))
        print(f"{name}: n {len(S)} ({len(evs)} events); median corrected misfit {np.median(S[:, 2]):.3f}"
              f" (raw {np.median(S[:, 3]):.3f}); s_eff {se:.2f} [{lo:.2f}, {hi:.2f}]")
    np.savetxt("cal_realmismatch2_rows.csv", R, delimiter=",", header="event,phase,m_corrected,m_raw", fmt="%.5g")
