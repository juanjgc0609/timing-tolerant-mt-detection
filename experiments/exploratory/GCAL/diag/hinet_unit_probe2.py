"""Second read-only probe for the Hi-net smoke's unit stop (543121a: jma:smoke00000003 ratio 0.00516; the first probe,
9badb42, gave 1.38 on another tune event). It rebuilds the smoke's fake V-3 windows exactly as
diag/smoke_confirm_ext_hinet_tune.py does (same code, run up to the stage call) and, for EVERY window, prints what the
stage's unit check sees: the event time in the record, the ratio as run.py computes it, and per station the std of
the raw pre-origin part, the banded one, its zero fraction, and the std of the tune noise array on the same samples.
Writes nothing else. Laptop, from experiments/exploratory/GCAL with both TTMT_*_ROOT:
    python diag/hinet_unit_probe2.py > diag/hinet_unit_probe2_out.txt
HN_PROBE_FAKE=1 runs it on the fakes of diag/smoke_hinet_cloud_dryrun.py (cloud dry run)."""
import json, os, runpy, sys, types
sys.argv = ["x"]; sys.path.insert(0, ".")
import numpy as np
import run as G
from ttmt import datasets as DS
from ttmt.synth import sets as SETS
cap = {}
if os.environ.get("HN_PROBE_FAKE") == "1":
    src = open("diag/smoke_hinet_cloud_dryrun.py").read()
    exec(src[src.index("rng = np.random"):src.index("seen = {}")])
G.confirm_ext_hinet_stage = lambda a: cap.update(a=a)          # stop the smoke at the stage call
g = runpy.run_path("diag/smoke_confirm_ext_hinet_tune.py", run_name="__main__")
a, W = cap["a"], g["W"]
sig_nz, tr, rd = g["sig"], g["tr"], g["rd"]
N = G.n1()
_s, noise = rd.arrays(rd.labels[0])
tune_rms = np.median(np.std(N.pre16(noise), axis=-1))
print(f"tune_rms (as the stage, first tune label's noise): {tune_rms:.6g}; noise array {noise.shape}")
listed = dict(reversed(ln.split("  ", 1)) for ln in (W / "windows.sha256").read_text().split("\n") if ln)
iso = json.load(open(W / "isolated.json"))["isolated"]
t0e = g["t0e"]
for e in iso:
    tt = float(e["t"]) - t0e + tr.t0                            # time in the record (s)
    z = np.load(W / "win" / f"win_{int(round(float(e['t']) + G.HN_WIN0))}.npz")["data"]
    k0 = int(round((G.HN_WIN0 * -1 - G.WIN[0]) * 100))
    raw_pre = z[:, :, k0:k0 + int(G.WIN[0] * 100)]
    seg, have = G.hinet_window(W, e, listed)
    pre = N.pre16(seg[have])[:, :, : int(25 * 16)]
    ratio = float(np.median(np.std(pre, axis=-1)) / tune_rms)
    ks = int(round((tt - tr.t0 - G.WIN[0]) * 100))
    print(f"{e['id']}: t in record {tt:.2f} s, split {e['split']}, ratio {ratio:.4g}, have {int(have.sum())}/{len(have)}")
    print(f"  raw pre-origin std per station {np.std(raw_pre, axis=(1, 2)).round(3).tolist()}")
    print(f"  zero fraction raw pre {float(np.mean(raw_pre == 0)):.3f}; banded pre16 std per station "
          f"{np.std(pre, axis=(1, 2)).round(3).tolist()}")
    print(f"  tune noise std on the same samples {np.std(noise[:, :, ks:ks + int(G.WIN[0] * 100)], axis=(1, 2)).round(3).tolist()}"
          f"; sig+noise there {np.std(sig_nz[:, :, ks:ks + int(G.WIN[0] * 100)], axis=(1, 2)).round(3).tolist()}")
