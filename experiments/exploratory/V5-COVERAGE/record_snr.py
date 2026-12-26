"""V5-COVERAGE diagnosis (descriptive, data already read): is the O-desc failure an SNR-definition mismatch?
The real arm's SNR is card_snr(record, record) (numerator = peak of signal + noise: a noise-only station still reads
~3), the injected arm's is the label card_snr(sc * unit, ...) (numerator = peak of the signal alone: can be ~0).
This reruns the confirmation's injection exactly (same code, seed 20261231, same order; PhaseNet replaced by a stub,
it draws no random numbers) and computes the record SNR of every injected block with the real arm's definition.

    python experiments/exploratory/V5-COVERAGE/record_snr.py --work /home/user/v5work \
        > experiments/exploratory/V5-COVERAGE/out/record_snr_confirm.txt
"""
import argparse
import gzip
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v4confirm", HERE.parent / "V4-GEN-FIX" / "confirm.py")
CF = importlib.util.module_from_spec(spec); spec.loader.exec_module(CF)
R, V3 = CF.R, CF.V3
from ttmt.synth.inject import card_snr  # noqa: E402

REC = {}
state = {}
_arr = R.arrivals


def arrivals(ev, codes):
    a = _arr(ev, codes)
    state.setdefault("arr", []).append((ev["id"], a))
    return a


def fake_probs(model, xs, ts, codes):
    (eid_e, _), (_, arr_d) = state["arr"][-2], state["arr"][-1]
    x = xs[1]; t_start = ts[1]; t_new = t_start - V3.PN[0]
    snr = card_snr(x, x, V3.FS, t_new + arr_d[:, 0], t_start)
    REC[eid_e] = dict(zip(codes, [float(v) for v in snr]))
    return {(f"{s[:4]}{k}", ph): None for s in codes for k in range(4) for ph in "PS"}


R.arrivals = arrivals
V3.phasenet_probs = fake_probs
V3.pick = lambda p, t, ph, sub=False: (False, None)
V3.fan_w = lambda *a, **k: float("nan")

ap = argparse.ArgumentParser(); ap.add_argument("--work", required=True); ap.add_argument("--limit", type=int, default=0)
a = ap.parse_args()
a.donors = "/home/user/v3work"
W = Path(a.work)
out = W / "v4_picks_ridgecrest.json"
assert not out.exists(), "would overwrite"
try:
    R.stage_picks(a)
finally:
    if out.exists():
        out.unlink()
d = json.load(gzip.open(HERE.parent / "V4-GEN-FIX" / "out" / "confirm_picks_ridgecrest.json.gz"))
lab = {(r["id"], r["sta"]): r["snr"] for r in d["rows"] if r["arm"] == "inj" and r["ph"] == "P"}
real = {(r["id"], r["sta"]): r["snr"] for r in d["rows"] if r["arm"] == "real" and r["ph"] == "P"}
common = [k for k in lab if k in real and k[0] in REC and k[1] in REC[k[0]]]
L = np.array([lab[k] for k in common]); Q = np.array([REC[k[0]][k[1]] for k in common]); Rl = np.array([real[k] for k in common])
print(f"P common blocks {len(common)}; events rerun {len(REC)}")
for name, v in (("real (record SNR)", Rl), ("inj label SNR", L), ("inj record SNR", Q)):
    print(f"  {name:20}: in (0,2] {np.mean(v <= 2):.3f}; (2,5] {np.mean((v > 2) & (v <= 5)):.3f}; <=5 total {np.mean(v <= 5):.3f}")
m = L <= 5
print(f"  blocks with label <= 5: {m.sum()}; their record SNR median {np.median(Q[m]):.2f}, share still <= 5 {np.mean(Q[m] <= 5):.3f}")
