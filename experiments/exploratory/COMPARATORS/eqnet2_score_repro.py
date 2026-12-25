"""Why wiring control (ii) of amendment 7b stopped the run (max |diff| 1.15e-4 against the stage-1 scores, tolerance
1e-4; `eqnet2_same_context_out.txt`). Two candidate causes, both measured on the first tune record of each set:
  (a) input rounding: stage 1 casts the record to float32 and then multiplies by the scale (float32 product,
      numpy 1.26), while `eqnet2_same_context.py` at f46d9d0 multiplied in float64 and then cast;
  (b) GPU non-determinism (TF32 / cuDNN) between two scorings of the same input.
Scorings per record: S1, S2 = stage-1 path twice, default flags; C = the f46d9d0 path (float64 product, then cast);
D1, D2 = stage-1 path twice with TF32 off and deterministic cuDNN (run last, flags stay set). Each is compared with
the stored stage-1 scores Z and with the others: max |diff| of the score and of the per-sample maximum over stations
(the quantity near_e and ref_e read).
Controls (rule 40): positive, S1 against itself = 0; sensitivity reference P, the stage-1 input plus Gaussian noise
of 1e-2 times each channel's robust sd (1.4826 MAD; seed 20261225), a small real input change (EQNet2 normalises
amplitude, so a global rescaling would not do); its difference must exceed every repeat difference and |C - Z|.
Reading, written before the run:
  R-a  |S1 - Z| <= 1e-6, |S1 - S2| <= 1e-6 and |C - Z| > 1e-6: cause (a). The fix (already in the script, stage-1
       cast order) makes control (ii) compare identical inputs; tolerance 1e-4 unchanged. The 7b run may go on.
  R-b  |S1 - S2| > 1e-6: GPU non-determinism of size delta = largest repeat difference. No run: a tolerance and the
       validity floor EPS derived from delta (and far below 0.10) need a declared change and the owner's approval.
  else (e.g. |S1 - Z| > 1e-6 with S1 = S2): another cause (environment drift since stage 1); no run, report.
Usage: python eqnet2_score_repro.py tune_eqnet2.json [...] --checkpoint PTH --eqnet-path DIR --scale ...
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-6


def _mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def perturb(w, rel=1e-2, seed=20261225):
    """w plus Gaussian noise of rel times each channel's robust sd (float32)."""
    sd = 1.4826 * np.median(np.abs(w - np.median(w, -1, keepdims=True)), -1, keepdims=True)
    return (w + np.random.default_rng(seed).standard_normal(w.shape) * rel * sd).astype(np.float32)


def dm(a, b):
    a, b = np.asarray(a["score"], float), np.asarray(b["score"], float)
    return float(np.abs(a - b).max()), float(np.abs(a.max(0) - b.max(0)).max())


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("manifests", nargs="+")
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--eqnet-path", required=True)
    ap.add_argument("--scale", action="append", default=[])
    a = ap.parse_args(argv)
    import torch
    from ttmt.synth.sets import SetReader
    st1 = _mod("eqnet2_stage1", HERE / "eqnet2_stage1.py")
    sys.path.insert(0, a.eqnet_path)
    from ttmt.associate import eqnet2_assoc as EQ
    model, device = EQ.load_model(a.checkpoint, a.eqnet_path, None)
    print(f"torch {torch.__version__}, cuda {torch.version.cuda}, cudnn {torch.backends.cudnn.version()}, device "
          f"{torch.cuda.get_device_name(0) if device == 'cuda' else 'cpu'}, numpy {np.__version__}")
    scales = dict((k, float(v)) for k, v in (s.split("=") for s in a.scale))
    jobs = []
    for path in a.manifests:
        man = json.load(open(path))
        ds = {r["dataset"] for r in man["records"]}.pop()
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        lab = sorted(r["label"] for r in man["records"])[0]
        z = dict(np.load(Path(path).resolve().parent / next(r["eqnet2"] for r in man["records"] if r["label"] == lab)))
        lld = st1.lonlat_depth(rd.man["xyz"], st1.dataset_centre(ds))
        order = [rd.man["stations"].index(c) for c in man["eqnet2"]["station_order"]]
        sig, noise = rd.arrays(lab)
        x = sig + noise
        t0 = float(rd.truth(lab).t0)
        stage1 = (np.asarray(x, np.float32) * scales[ds])[order]
        old = (x * scales[ds]).astype(np.float32)[order]
        print(f"{lab}: inputs stage-1 vs f46d9d0 path, max |diff| {float(np.abs(stage1 - old).max()):.3e} "
              f"(max |x| {float(np.abs(stage1).max()):.3e}), dtype {stage1.dtype}/{old.dtype}")
        jobs.append((lab, lambda w, l=lld[order], t=t0: EQ.annotate(model, device, w, l, t), stage1, old, z,
                     perturb(stage1)))
    res = {}
    for lab, f, stage1, old, z, pert in jobs:
        res[lab] = dict(S1=f(stage1), S2=f(stage1), C=f(old), P=f(pert), Z=z)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    for lab, f, stage1, *_ in jobs:
        res[lab].update(D1=f(stage1), D2=f(stage1))
    verdicts = []
    for lab, r in res.items():
        pairs = [("S1", "S1"), ("S1", "Z"), ("S1", "S2"), ("C", "Z"), ("S1", "C"), ("D1", "D2"), ("D1", "Z"),
                 ("S1", "D1"), ("P", "S1")]
        d = {f"{p}-{q}": dm(r[p], r[q]) for p, q in pairs}
        for k, (v1, v2) in d.items():
            print(f"  {lab} {k}: score max |diff| {v1:.3e}, per-sample station max {v2:.3e}")
        rep = max(d["S1-S2"][0], d["D1-D2"][0])
        ok_ctrl = d["S1-S1"][0] == 0 and d["P-S1"][0] > max(rep, d["S1-Z"][0], d["C-Z"][0])
        if not ok_ctrl:
            v = "controls fail: nothing read"
        elif d["S1-S2"][0] > TOL:
            v = f"R-b (GPU non-determinism, delta {rep:.3e})"
        elif d["S1-Z"][0] <= TOL and d["C-Z"][0] > TOL:
            v = "R-a (input rounding order)"
        else:
            v = "other cause"
        verdicts.append(v)
        print(f"  {lab}: {v}")
    final = verdicts[0] if len(set(verdicts)) == 1 else "mixed: " + "; ".join(verdicts)
    print(f"VERDICT {final}")
    raise SystemExit(0 if final.startswith("R-a") else 2)


if __name__ == "__main__":
    main()
