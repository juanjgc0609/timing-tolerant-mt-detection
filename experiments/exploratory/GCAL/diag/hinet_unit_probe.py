"""Read-only probe for the Hi-net smoke's unit stop (543121a: noise RMS ratio 0.00516). Laptop, from
experiments/exploratory/GCAL with both TTMT_*_ROOT: python diag/hinet_unit_probe.py > diag/hinet_unit_probe_out.txt
Writes nothing else. Prints, for the Hi-net tune set's first record: array shapes, dtypes and sampling, zero
fractions, per station and component std of the raw noise block and of sig+noise, the band powers of the noise
(0.2-0.5, 0.5-1, 1-2, 2-4, 4-8, 8-20 Hz), and the unit-check ratio of the smoke's event 3 window computed four ways:
as run.py does it, with the tune noise passed through the same 2-8 Hz band, without the band on the window, and
with both. HN_PROBE_FAKE=1 runs it on fake arrays (cloud dry run)."""
import os, sys, types, warnings
sys.argv = ["x"]; sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import run as G
N = G.n1()
if os.environ.get("HN_PROBE_FAKE") == "1":
    rng = np.random.default_rng(1)
    sig, nz = rng.normal(size=(7, 3, 240000)) * 0.1, rng.normal(size=(7, 3, 240000))
    tr = types.SimpleNamespace(t=np.array([100.0, 300.0, 500.0, 700.0]), t0=0.0, target=np.ones(4, bool))
    man = {"stations": G.HN_STATIONS}
else:
    from ttmt.synth.sets import SetReader
    rd = SetReader(G.HN_SET, "tune", verify="fingerprint")
    lab = rd.labels[0]; sig, nz = rd.arrays(lab); tr = rd.truth(lab); man = rd.man
    print("manifest keys:", sorted(man.keys()))
    for k in ("dataset", "fs", "units", "unit", "source_meta"):
        if k in man:
            print(f"  {k}: {str(man[k])[:300]}")
print("sig", sig.shape, sig.dtype, "noise", nz.shape, nz.dtype, "t0", tr.t0, "duration at 100 Hz", sig.shape[-1] / 100.0)
print("zero fraction: sig", float(np.mean(sig == 0)), "noise", float(np.mean(nz == 0)))
names = list(man["stations"])
for i, s in enumerate(names):
    print(f"  {s}: noise std E/N/U {np.std(nz[i], -1).round(4).tolist()}  sig+noise std {np.std(sig[i] + nz[i], -1).round(4).tolist()}")
from scipy.signal import welch
f, P = welch(nz, fs=100.0, nperseg=4096, axis=-1)
for lo, hi in ((0.2, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 8), (8, 20)):
    k = (f >= lo) & (f < hi)
    print(f"noise band power {lo}-{hi} Hz (median over traces): {float(np.median((P[..., k].sum(-1) * (f[1] - f[0])))):.4g}")
tune_rms = np.median(np.std(N.pre16(nz), axis=-1))
tune_rms_b = np.median(np.std(N.pre16(G.hinet_match_tune(nz)), axis=-1))
e = [j for j in range(len(tr.t)) if tr.target[j] and 61 < tr.t[j] - tr.t0 < sig.shape[-1] / 100.0 - 91][3 if len(tr.t) > 3 else 0]
k0 = int(round((tr.t[e] - tr.t0 - G.WIN[0]) * 100)); n = int(round((G.WIN[0] + G.WIN[1]) * 100))
seg = (sig + nz)[:, :, k0:k0 + n]
w_b, w_raw = N.pre16(G.hinet_match_tune(seg))[:, :, :400], N.pre16(seg)[:, :, :400]
r = lambda x, ref: float(np.median(np.std(x, axis=-1)) / ref)
print(f"event {e}: window pre-origin zero fraction {float(np.mean(seg[:, :, :2500] == 0)):.3f}")
print(f"unit ratio as run.py (window banded / tune unbanded): {r(w_b, tune_rms):.4g}")
print(f"window banded / tune banded: {r(w_b, tune_rms_b):.4g}")
print(f"window unbanded / tune unbanded: {r(w_raw, tune_rms):.4g}")
print(f"tune banded / tune unbanded (band loss on the tune noise itself): {tune_rms_b / tune_rms:.4g}")
