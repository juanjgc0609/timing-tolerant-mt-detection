"""ARM-S-CAL: real pulse mismatch on the Ridgecrest R0 EGF (tune) events, on the robustness scale s (cal_card.md,
section "Real pulse mismatch"). Controls first; real figures only if both pass. Needs TTMT_DATA_ROOT.

    python cal_realmismatch.py > cal_realmismatch_out.txt
"""
import numpy as np
from scipy.signal import butter, hilbert, resample_poly, sosfiltfilt

from ttmt.kernel import ricker

DT, FS_RAW = 1.0 / 16, 100.0
KG = np.exp(np.linspace(np.log(0.35), np.log(2.8), 121))
TAUS = np.arange(-4, 5)                    # +-0.25 s in 1/16 s
PRE, POST = 0.75, 1.25
NW = int(round((PRE + POST) / DT))
RK, RPH = 0.200, 26.0


def _bank():
    t = (np.arange(NW) * DT - PRE)
    out = {}
    for j, k in enumerate(KG):
        for tau in TAUS:
            w = ricker(t - tau * DT, 2.0 * k)
            out[j, tau] = np.stack([w, np.imag(hilbert(w))], 1)
    return out


BANK = _bank()


def fit(x):
    """x (NW,) -> (k, phi deg, corr)."""
    best, arg = -1.0, None
    ss = float(x @ x)
    sc = np.zeros((len(KG), len(TAUS)))
    for (j, tau), A in BANK.items():
        c, *_ = np.linalg.lstsq(A, x, rcond=None)
        e = float(np.sum((A @ c) ** 2)) / ss
        sc[j, tau + 4] = e
        if e > best:
            best, arg = e, (j, tau, c)
    j, tau, c = arg
    if 0 < j < len(KG) - 1:                 # parabolic in ln k
        y0, y1, y2 = sc[j - 1, tau + 4], sc[j, tau + 4], sc[j + 1, tau + 4]
        den = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / den if den < 0 else 0.0
        lk = np.log(KG[j]) + np.clip(d, -1, 1) * (np.log(KG[1]) - np.log(KG[0]))
    else:
        lk = np.log(KG[j])
    ph = np.degrees(np.arctan2(c[1], c[0]))
    if ph > 90:
        ph -= 180
    if ph < -90:
        ph += 180
    return lk, ph, np.sqrt(best)


def stats(lk, ph):
    return np.sqrt(np.mean(np.square(lk))) / RK, np.sqrt(np.mean(np.square(ph))) / RPH


def control(s, rng, n=200):
    t = np.arange(NW) * DT - PRE
    L, P = [], []
    for _ in range(n):
        k = np.exp(s * rng.uniform(np.log(0.7), np.log(1.4)))
        ph = np.deg2rad(rng.uniform(-45 * s, 45 * s))
        tau = rng.uniform(-0.1, 0.1)
        w = ricker(t - tau, 2.0 * k)
        x = np.cos(ph) * w + np.sin(ph) * np.imag(hilbert(w))
        x = x / np.abs(x).max() * 10 + rng.standard_normal(NW)
        lk, p, _c = fit(x)
        L.append(lk)
        P.append(p)
    return stats(np.array(L), np.array(P))


def prep(seg):
    x = np.array(seg, float)
    x -= x.mean(-1, keepdims=True)
    tt = np.arange(x.shape[-1], dtype=float)
    tc = tt - tt.mean()
    x -= (x * tc).sum(-1, keepdims=True) / float((tc * tc).sum()) * tc
    sos = butter(4, [0.5, 6.0], btype="band", fs=FS_RAW, output="sos")
    return resample_poly(sosfiltfilt(sos, x, axis=-1), 4, 25, axis=-1)


def arrivals(lib):
    rows = []
    for ev, E in enumerate(lib):
        for i in range(E.wave.shape[0]):
            d16 = prep(E.wave[i])
            for b in range(2):
                if not (np.isfinite(E.arr[i, b]) and E.pick_snr[i, b] >= 8):
                    continue
                a = int(round((E.arr[i, b] - E.t_cut - PRE) / DT))
                if a < 0 or a + NW > d16.shape[-1]:
                    continue
                if b == 0:
                    x = d16[2, a:a + NW]
                else:
                    H = d16[:2, a:a + NW]
                    _u, _s, vt = np.linalg.svd(H, full_matrices=False)
                    x = vt[0] * _s[0]
                lk, p, c = fit(x)
                rows.append((ev, b, lk, p, c))
    return np.array(rows)


def boot(R, rng, nb=2000):
    evs = np.unique(R[:, 0])
    out = []
    for _ in range(nb):
        pick = rng.choice(evs, len(evs))
        S = np.concatenate([R[R[:, 0] == e] for e in pick])
        out.append(stats(S[:, 2], S[:, 3]))
    return np.percentile(np.array(out), [2.5, 97.5], axis=0)


if __name__ == "__main__":
    rng = np.random.default_rng(20261226)
    pk, pp = control(1.0, rng)
    nk, npf = control(0.0, rng)
    okp = 0.85 <= pk <= 1.15 and 0.85 <= pp <= 1.15
    okn = nk < 0.15 and npf < 0.15
    print(f"control (+) s=1: s_k {pk:.3f} s_phi {pp:.3f} -> {'PASS' if okp else 'FAIL'}", flush=True)
    print(f"control (-) s=0: s_k {nk:.3f} s_phi {npf:.3f} -> {'PASS' if okn else 'FAIL'}", flush=True)
    if not (okp and okn):
        raise SystemExit("a control failed: real figures not read")
    from ttmt.synth import realdata as RD
    lib = RD.egf_library(RD.load_record("ridgecrest_2019"))
    R = arrivals(lib)
    print(f"events {len(lib)}; arrivals with pick SNR >= 8: {len(R)}", flush=True)
    K = R[R[:, 4] >= 0.8]
    print(f"kept (corr >= 0.8): {len(K)} ({len(K) / max(len(R), 1):.2f}); events kept {len(np.unique(K[:, 0]))}")
    for name, m in (("P", K[:, 1] == 0), ("S", K[:, 1] == 1), ("all", np.ones(len(K), bool))):
        S = K[m]
        if len(S) < 3:
            print(f"{name}: n {len(S)} (too few)")
            continue
        sk, sp = stats(S[:, 2], S[:, 3])
        lo, hi = boot(S, rng)
        print(f"{name}: n {len(S)}; s_k {sk:.2f} [{lo[0]:.2f}, {hi[0]:.2f}]; s_phi {sp:.2f} [{lo[1]:.2f}, {hi[1]:.2f}];"
              f" median ln k {np.median(S[:, 2]):+.3f} (k {np.exp(np.median(S[:, 2])):.2f}); median phi"
              f" {np.median(S[:, 3]):+.1f} deg; median corr {np.median(S[:, 4]):.2f}")
    np.savetxt("cal_realmismatch_rows.csv", R, delimiter=",", header="event,phase,lnk,phi_deg,corr", fmt="%.5g")
