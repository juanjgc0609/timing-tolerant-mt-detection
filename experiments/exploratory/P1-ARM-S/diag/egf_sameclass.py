"""ARM-S-EGF development (egf_card.md, "Development on the same 8 pairs"): same-class one-against-two comparison
with times tied to the lattice. Stages: S (synthetic known truth, first), D0 (noise-free, real EGF as pulse), D1
(Ricker family on the real scenes). Development only: no performance figure.

    python diag/egf_sameclass.py W > diag/egf_sameclass_out.txt
"""
import sys
from pathlib import Path

import numpy as np
from scipy.signal import hilbert

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import egf_smoke as ES  # noqa: E402
from cal_realmismatch import prep  # noqa: E402
from ttmt import datasets as DS  # noqa: E402
from ttmt.kernel import ricker  # noqa: E402
from ttmt.synth.media import first_arrival  # noqa: E402
from ttmt.synth.realdata import pred_model  # noqa: E402

DT = 1.0 / 16
KS = np.exp(np.linspace(np.log(0.6), np.log(2.6), 9))
PHS = np.deg2rad(np.arange(-90, 90, 30))
SH = np.arange(-2, 3)
W = Path(sys.argv[1])
M = pred_model("ridgecrest_2019")


def arrivals(STA, x, t0):
    X = np.hypot(STA[:, 0] - x[0], STA[:, 1] - x[1])
    zs = max(float(x[2]), 0.5)
    return np.stack([t0 + first_arrival(M, zs, X, ph)[0] for ph in ("P", "S")], 1)       # (ns, 2)


def pulse(n, a, k, ph, t_start):
    t = t_start + np.arange(n) * DT - a
    w = ricker(t, 2.0 * k)
    return np.cos(ph) * w + np.sin(ph) * np.imag(hilbert(w))


def fit_station(y, arr, t_start, sweeps=3):
    """y (3, n); arr list of arrival times (one per pulse). Coordinate descent over (k, phi, shift) per pulse,
    3-vector amplitude by least squares. Returns rss."""
    n = y.shape[1]
    P = [np.zeros(n) for _ in arr]
    A = [np.zeros(3) for _ in arr]
    for _ in range(sweeps):
        for j, a in enumerate(arr):
            r = y - sum(np.outer(A[m], P[m]) for m in range(len(arr)) if m != j)
            best = (np.inf, None, None)
            for k in KS:
                for ph in PHS:
                    for s in SH:
                        w = pulse(n, a + s * DT, k, ph, t_start)
                        ww = w @ w
                        if ww <= 0:
                            continue
                        amp = r @ w / ww
                        rss = float(np.sum((r - np.outer(amp, w)) ** 2))
                        if rss < best[0]:
                            best = (rss, w, amp)
            P[j], A[j] = best[1], best[2]
    return float(np.sum((y - sum(np.outer(A[m], P[m]) for m in range(len(arr)))) ** 2))


def gain(Y, t_rec0, STA, srcs):
    """Y (ns, 3, n16) scaled; srcs [(x, t0)]: gain RSS(first only) - RSS(all), common window per station."""
    arr = [arrivals(STA, x, t0) for x, t0 in srcs]
    g = 0.0
    for i in range(len(STA)):
        a = np.concatenate([ar[i] for ar in arr])
        lo, hi = int((a.min() - 1.0 - t_rec0) / DT), int((a.max() + 3.0 - t_rec0) / DT)
        y = Y[i, :, lo:hi]
        ts = t_rec0 + lo * DT
        r1 = fit_station(y, list(arr[0][i]), ts)
        r2 = fit_station(y, [t for ar in arr for t in ar[i]], ts)
        g += r1 - r2
    return g


def scaled(raw):
    d = prep(raw)                                  # (ns, 3, n16), 0.5-6 Hz at 16 Hz
    sd = d[:, :, : int(50 / DT)].std(axis=(1, 2))
    return d / sd[:, None, None]


def main():
    centre = DS.RIDGECREST.frame()
    src = ES.sources()
    targets, rest = src[:ES.NT], src[ES.NT:]
    codes = ES.RI.STATIONS[:8]
    STA, _ = DS.RIDGECREST.stations(codes, centre)
    xyz = lambda e: np.r_[DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre), float(e["depth_km"])]
    pairs = [(rest[(2 * k) % len(rest)], targets[k], ES.DTAUS[k % 4]) for k in range(ES.NPAIR)]
    rng = np.random.default_rng(20261231)
    n = int(ES.LEN * ES.FS)
    # S: synthetic known truth in the D1 family
    print("S (synthetic, D1 family, peak SNR 10): gain per scene", flush=True)
    gp, gm = [], []
    n16 = int(ES.LEN / DT)
    for (e1, e2, dt), in [(p,) for p in pairs]:
        for _ in range(4):
            for both in (True, False):
                srcs = [(xyz(e1), ES.T_ORIG), (xyz(e2), ES.T_ORIG + dt)][: 2 if both else 1]
                Y = rng.standard_normal((8, 3, n16))
                for x, t0 in srcs:
                    ar = arrivals(STA, x, t0)
                    for i in range(8):
                        for b in range(2):
                            w = pulse(n16, ar[i, b], rng.choice(KS), rng.choice(PHS), 0.0)
                            v = rng.standard_normal(3); v /= np.linalg.norm(v)
                            Y[i] += 10 * np.outer(v, w / np.abs(w).max())
                g = gain(Y, 0.0, STA, [(xyz(e1), ES.T_ORIG), (xyz(e2), ES.T_ORIG + dt)])
                (gp if both else gm).append(g)
    print(f"S+ gains: min {min(gp):.1f}, median {np.median(gp):.1f}; S- gains: median {np.median(gm):.1f},"
          f" max {max(gm):.1f} -> {'PASS' if min(gp) > max(gm) else 'FAIL'} (every S+ above the largest S-)", flush=True)
    if min(gp) <= max(gm):
        print("D1 not run on real scenes (S fails)")
        return
    # real scenes (same EGF windows as the smoke test)
    Wf = {e["scsn_id"]: ES.egf(W, e, codes) for e1, e2, _ in pairs for e in (e1, e2)}
    rng2 = np.random.default_rng(ES.SEED)
    orig = ES.all_day_origins()
    quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + ES.DAY.timestamp()
             if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
    quiet = [q for q in quiet if all(ES.RI.load_station(W, ES.DAY, s, q, q + ES.LEN) is not None for s in codes)]
    rng2.shuffle(quiet)
    print("D0 (noise-free, real EGFs as pulses, per component amplitude) and D1 (real scenes, Ricker family)")
    for k, (e1, e2, dt) in enumerate(pairs):
        sig = [ES.place(Wf[e["scsn_id"]], n, t - ES.PRE) for e, t in ((e1, ES.T_ORIG), (e2, ES.T_ORIG + dt))]
        # D0: H2 = a*EGF1 + b*EGF2 per component (exact times); H1 = best single EGF, free shift +-1 s per station
        y = sum(sig)
        r2 = r1 = 0.0
        for i in range(8):
            for c in range(3):
                B = np.stack([sig[0][i, c], sig[1][i, c]], 1)
                co, *_ = np.linalg.lstsq(B, y[i, c], rcond=None)
                r2 += float(np.sum((y[i, c] - B @ co) ** 2))
            best = np.inf
            for m in range(2):
                for s in range(-100, 101, 5):
                    w = np.roll(sig[m][i], s, axis=-1)
                    rr = sum(float(np.sum((y[i, c] - (y[i, c] @ w[c]) / max(w[c] @ w[c], 1e-30) * w[c]) ** 2)) for c in range(3))
                    best = min(best, rr)
            r1 += best
        tot = float(np.sum(y ** 2))
        noise = np.array([ES.RI.load_station(W, ES.DAY, s, quiet[40 + k], quiet[40 + k] + ES.LEN) for s in codes])
        noise -= noise.mean(-1, keepdims=True)
        Y = scaled(noise + y)
        g1 = gain(Y, 0.0, STA, [(xyz(e1), ES.T_ORIG), (xyz(e2), ES.T_ORIG + dt)])
        print(f"pair {k} dtau {dt:.2f}: D0 gain/total {(r1 - r2) / tot:+.3f} ({'>0' if r1 > r2 else '<=0'}); D1 gain {g1:.1f}", flush=True)




def c1_null():
    """the declared same-class null of D1: the first 8 C1 smoke scenes (same noise windows), H2's second source at the
    target's position shifted by 0.375 s (added after the first output, which omitted it)."""
    centre = DS.RIDGECREST.frame()
    src = ES.sources()
    codes = ES.RI.STATIONS[:8]
    STA, _ = DS.RIDGECREST.stations(codes, centre)
    xyz = lambda e: np.r_[DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre), float(e["depth_km"])]
    rng2 = np.random.default_rng(ES.SEED)
    orig = ES.all_day_origins()
    quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + ES.DAY.timestamp()
             if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
    quiet = [q for q in quiet if all(ES.RI.load_station(W, ES.DAY, s, q, q + ES.LEN) is not None for s in codes)]
    rng2.shuffle(quiet)
    n = int(ES.LEN * ES.FS)
    for k, e in enumerate(src[:8]):
        noise = np.array([ES.RI.load_station(W, ES.DAY, s, quiet[2 * k], quiet[2 * k] + ES.LEN) for s in codes])
        noise -= noise.mean(-1, keepdims=True)
        Y = scaled(noise + ES.place(ES.egf(W, e, codes), n, ES.T_ORIG - ES.PRE))
        g = gain(Y, 0.0, STA, [(xyz(e), ES.T_ORIG), (xyz(e), ES.T_ORIG + 0.375)])
        print(f"C1 {k}: D1 gain {g:.1f} (energy {float(np.sum(Y ** 2)):.3g})", flush=True)


def addendum():
    """review addendum 4: A (pair D1 gains as energy fractions), B (D0 null: one EGF against itself twice)."""
    centre = DS.RIDGECREST.frame()
    src = ES.sources()
    targets, rest = src[:ES.NT], src[ES.NT:]
    codes = ES.RI.STATIONS[:8]
    STA, _ = DS.RIDGECREST.stations(codes, centre)
    xyz = lambda e: np.r_[DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre), float(e["depth_km"])]
    pairs = [(rest[(2 * k) % len(rest)], targets[k], ES.DTAUS[k % 4]) for k in range(ES.NPAIR)]
    rng2 = np.random.default_rng(ES.SEED)
    orig = ES.all_day_origins()
    quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + ES.DAY.timestamp()
             if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
    quiet = [q for q in quiet if all(ES.RI.load_station(W, ES.DAY, s, q, q + ES.LEN) is not None for s in codes)]
    rng2.shuffle(quiet)
    n = int(ES.LEN * ES.FS)
    for k, (e1, e2, dt) in enumerate(pairs):
        w1, w2 = ES.egf(W, e1, codes), ES.egf(W, e2, codes)
        sig = [ES.place(w1, n, ES.T_ORIG - ES.PRE), ES.place(w2, n, ES.T_ORIG + dt - ES.PRE)]
        noise = np.array([ES.RI.load_station(W, ES.DAY, s, quiet[40 + k], quiet[40 + k] + ES.LEN) for s in codes])
        noise -= noise.mean(-1, keepdims=True)
        Y = scaled(noise + sum(sig))
        g1 = gain(Y, 0.0, STA, [(xyz(e1), ES.T_ORIG), (xyz(e2), ES.T_ORIG + dt)])
        # B: D0 null
        y = sig[0]
        twin = ES.place(w1, n, ES.T_ORIG + 0.375 - ES.PRE)
        r2 = r1 = 0.0
        for i in range(8):
            for c in range(3):
                B = np.stack([y[i, c], twin[i, c]], 1)
                co, *_ = np.linalg.lstsq(B, y[i, c], rcond=None)
                r2 += float(np.sum((y[i, c] - B @ co) ** 2))
            best = np.inf
            for s in range(-100, 101, 5):
                w = np.roll(y[i], s, axis=-1)
                best = min(best, sum(float(np.sum((y[i, c] - (y[i, c] @ w[c]) / max(w[c] @ w[c], 1e-30) * w[c]) ** 2)) for c in range(3)))
            r1 += best
        print(f"pair {k} dtau {dt:.2f}: A D1 gain/energy {g1 / float(np.sum(Y ** 2)):.3f}; B D0 null gain/energy"
              f" {(r1 - r2) / float(np.sum(y ** 2)):+.5f}", flush=True)


if __name__ == "__main__":
    {"c1": c1_null, "addendum": addendum}.get(sys.argv[2] if len(sys.argv) > 2 else "", main)()
