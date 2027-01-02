"""post hoc audit (rule 39) of cal_realmismatch2: is the large real misfit an artefact of (i) picks off by more
than the +-0.25 s time search, or (ii) a centre frequency far from 2 Hz? Window -0.75/+1.25 s, same arrivals.
Reports the median corrected misfit with tau +-0.75 s, and with tau +-0.75 s and free k (0.35-2.8) and phase."""
import sys
import numpy as np
from scipy.signal import hilbert
sys.path.insert(0, "..")
import cal_realmismatch as A
from ttmt.kernel import ricker
from ttmt.synth import realdata as RD

DT, PRE, NW = A.DT, A.PRE, A.NW
T = np.arange(NW) * DT - PRE
SH = np.arange(-48, 49) / 64.0
KS = np.exp(np.linspace(np.log(0.35), np.log(2.8), 41))
def bank(k, rot):
    out = []
    for sh in SH:
        w = ricker(T - sh, 2 * k)
        out.append(w)
        if rot:
            out.append(np.imag(hilbert(w)))
    return np.array(out)
B1 = bank(1.0, False); B1 /= np.linalg.norm(B1, axis=1, keepdims=True)
BK = [bank(k, True) for k in KS]
def m_fixed(x):
    return 1 - float(np.max((B1 @ x) ** 2) / (x @ x))
def m_free(x):
    best, kb = 0.0, 1.0
    for kk, Bk in zip(KS, BK):
        for j in range(0, len(Bk), 2):
            A2 = Bk[j:j + 2].T
            c, *_ = np.linalg.lstsq(A2, x, rcond=None)
            v = float(np.sum((A2 @ c) ** 2))
            if v > best:
                best, kb = v, kk
    KB.append(kb)
    return 1 - best / float(x @ x)
KB = []
lib = RD.egf_library(RD.load_record("ridgecrest_2019"))
res = {0: [], 1: []}
for E in lib:
    for i in range(E.wave.shape[0]):
        d = A.prep(E.wave[i])
        for b in range(2):
            if not (np.isfinite(E.arr[i, b]) and E.pick_snr[i, b] >= 8):
                continue
            a = int(round((E.arr[i, b] - E.t_cut - PRE) / DT))
            if a - 32 < 0 or a + NW > d.shape[-1]:
                continue
            if b == 0:
                x, s2 = d[2, a:a + NW], float(np.mean(d[2, a - 32:a] ** 2))
            else:
                H = d[:2, a:a + NW]; _u, sv, vt = np.linalg.svd(H, full_matrices=False); x = vt[0] * sv[0]
                s2 = float(np.mean(np.sum(d[:2, a - 32:a] ** 2, 0)) / 2)
            e = float(x @ x)
            if e < 2 * NW * s2:
                continue
            cor = lambda m: np.clip((e * m - NW * s2) / (e - NW * s2), 0, 1)
            mf = m_free(x)
            res[b].append((cor(m_fixed(x)), cor(mf), KB[-1]))
for b, nm in ((0, "P"), (1, "S")):
    r = np.array(res[b])
    print(f"{nm}: n {len(r)}; median corrected misfit, 2 Hz tau +-0.75 s: {np.median(r[:, 0]):.3f};"
          f" free k and phase, tau +-0.75 s: {np.median(r[:, 1]):.3f}; best k median {np.median(r[:, 2]):.2f} (IQR {np.percentile(r[:, 2], 25):.2f}-{np.percentile(r[:, 2], 75):.2f})")
