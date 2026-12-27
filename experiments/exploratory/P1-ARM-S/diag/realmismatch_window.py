"""post hoc, descriptive (declared after cal_realmismatch2_out.txt): the same corrected misfit in shorter windows,
to see how much of the real misfit is coda past the first pulse; and the fraction of arrivals below M(1) and M(1.5).
Same arrivals; generator draws refitted per window."""
import sys
import numpy as np
from scipy.signal import hilbert
sys.path.insert(0, "..")
import cal_realmismatch as A
from ttmt.kernel import ricker
from ttmt.synth import realdata as RD

DT = A.DT
lib = RD.egf_library(RD.load_record("ridgecrest_2019"))
rng = np.random.default_rng(1)
for pre, post in ((0.75, 1.25), (0.5, 0.75), (0.25, 0.5)):
    nw = int(round((pre + post) / DT))
    T = np.arange(nw) * DT - pre
    W = np.stack([ricker(T - sh, 2.0) for sh in np.arange(-16, 17) / 64.0]); W /= np.linalg.norm(W, axis=1, keepdims=True)
    mf = lambda x: 1 - float(np.max((W @ x) ** 2) / (x @ x))
    def gen(s):
        k = np.exp(s * rng.uniform(np.log(0.7), np.log(1.4))); ph = np.deg2rad(rng.uniform(-45 * s, 45 * s))
        w = ricker(T - rng.uniform(-0.1, 0.1), 2 * k); return np.cos(ph) * w + np.sin(ph) * np.imag(hilbert(w))
    M1, M15 = (np.median([mf(gen(s)) for _ in range(2000)]) for s in (1.0, 1.5))
    out = {0: [], 1: []}
    for E in lib:
        for i in range(E.wave.shape[0]):
            d = A.prep(E.wave[i])
            for b in range(2):
                if not (np.isfinite(E.arr[i, b]) and E.pick_snr[i, b] >= 8):
                    continue
                a = int(round((E.arr[i, b] - E.t_cut - pre) / DT)); npre = 32
                if a - npre < 0 or a + nw > d.shape[-1]:
                    continue
                if b == 0:
                    x, s2 = d[2, a:a + nw], float(np.mean(d[2, a - npre:a] ** 2))
                else:
                    H = d[:2, a:a + nw]; _u, sv, vt = np.linalg.svd(H, full_matrices=False); x = vt[0] * sv[0]
                    s2 = float(np.mean(np.sum(d[:2, a - npre:a] ** 2, 0)) / 2)
                e = float(x @ x)
                if e < 2 * nw * s2:
                    continue
                out[b].append(np.clip((e * mf(x) - nw * s2) / (e - nw * s2), 0, 1))
    for b, nm in ((0, "P"), (1, "S")):
        m = np.array(out[b])
        print(f"window -{pre}/+{post} s {nm}: n {len(m)}, median misfit {np.median(m):.3f}; generator M(1) {M1:.3f},"
              f" M(1.5) {M15:.3f}; fraction <= M(1) {np.mean(m <= M1):.2f}, <= M(1.5) {np.mean(m <= M15):.2f}")
