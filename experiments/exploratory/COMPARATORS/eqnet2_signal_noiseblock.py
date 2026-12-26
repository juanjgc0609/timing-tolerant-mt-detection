"""EQNet2 signal check with the tune noise block as the noise reference (ATLAS-0 card, amendment 7, draft).

Per set: EQNet2 scores (same checkpoint, scale, station order and frame as stage 1) on the real noise block that the
set's tune realisations are built on (no injection; `SetReader.arrays(label)[1]`, tune partition only). Noise
statistic: the block's largest score over stations and samples (the maximum over its non-overlapping 10 s windows;
at least as strict as the recorded rule's median over records of each record's maximum, since every record
shares the one block). Near statistic: as `eqnet2_signal_check.py` (median over the tune records of the largest score within
+-3 s of a true origin). The set passes if near > noise. Descriptive: the median and the 95th percentile of the window
maxima and the share of windows whose maximum exceeds the near statistic.
Usage: python eqnet2_signal_noiseblock.py tune_eqnet2.json [...] --checkpoint PTH --eqnet-path DIR
       --scale ridgecrest_2019=1e6 --scale hinet_2012=1e-3 [--out JSON]      exit 1 if a set does not pass
"""
import argparse, importlib.util, json, os, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
WIN_S = 10.0


def _mod(name):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def window_maxima(score, dt):
    s = np.asarray(score, float).max(axis=0)
    w = max(1, int(round(WIN_S / dt)))
    return np.array([s[a:a + w].max() for a in range(0, s.size - w + 1, w)])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("manifests", nargs="+")
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--eqnet-path", required=True)
    ap.add_argument("--scale", action="append", default=[])
    ap.add_argument("--device", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    st1, chk = _mod("eqnet2_stage1"), _mod("eqnet2_signal_check")
    scales = dict((k, float(v)) for k, v in (s.split("=") for s in a.scale))
    sys.path.insert(0, a.eqnet_path)
    from ttmt.associate import eqnet2_assoc as EQ
    from ttmt.synth.sets import SetReader
    model, device = EQ.load_model(a.checkpoint, a.eqnet_path, a.device)
    res = []
    for path in a.manifests:
        man = json.load(open(path))
        ds = {r["dataset"] for r in man["records"]}.pop()
        if ds not in scales:
            raise SystemExit(f"{path}: no --scale for {ds}")
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        blocks = sorted({r["noise"] for r in rd.man["realisations"] if r["partition"] == "tune"})
        lld = st1.lonlat_depth(rd.man["xyz"], st1.dataset_centre(ds))
        order = [rd.man["stations"].index(c) for c in man["eqnet2"]["station_order"]]
        near = chk.check_manifest(path)["median_near"]
        wmax = []
        for b in blocks:
            lab = next(r["label"] for r in rd.man["realisations"] if r["partition"] == "tune" and r["noise"] == b)
            noise = np.asarray(rd.arrays(lab)[1], np.float32) * scales[ds]
            sc = EQ.annotate(model, device, noise[order], lld[order], float(rd.truth(lab).t0))
            wmax.append(window_maxima(sc["score"], float(sc["dt"])))
        wmax = np.concatenate(wmax)
        noise = float(wmax.max())
        r = dict(set_id=man["set_id"], noise_blocks=blocks, n_windows=int(wmax.size), median_near=near,
                 noise_block_max=noise, passes=bool(np.isfinite(near) and near > noise),
                 median_noise_windows=float(np.median(wmax)), q95_noise_windows=float(np.quantile(wmax, 0.95)),
                 share_windows_above_near=float(np.mean(wmax > near)))
        res.append(r)
    print(json.dumps(res, indent=1))
    if a.out:
        Path(a.out).write_text(json.dumps(res, indent=1))
    return 0 if all(r["passes"] for r in res) else 1


if __name__ == "__main__":
    sys.exit(main())
