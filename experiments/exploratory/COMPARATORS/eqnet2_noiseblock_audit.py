"""Rule 39 audit of the amendment-7 negative: are the EQNet2 scores of the noise block consistent with those of the
tune records built on it? Per set, for the first tune record: per 10 s window, the largest score on the record (as in
stage 1) and on its noise block alone (as in eqnet2_signal_noiseblock.py), and the distance of the window to the
nearest true origin. Where the record holds no injected event nearby the two must agree; a disagreement there is an
implementation defect. Also: the catalogue events of the dataset inside the block (real events in the "noise").
Usage: python eqnet2_noiseblock_audit.py tune_eqnet2.json [...] --checkpoint PTH --eqnet-path DIR --scale ...
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
WIN_S = 10.0


def _mod(name):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def wins(score, dt):
    s = np.asarray(score, float).max(axis=0)
    w = int(round(WIN_S / dt))
    return np.array([s[a:a + w].max() for a in range(0, s.size - w + 1, w)])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("manifests", nargs="+")
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--eqnet-path", required=True)
    ap.add_argument("--scale", action="append", default=[])
    a = ap.parse_args(argv)
    st1 = _mod("eqnet2_stage1")
    scales = dict((k, float(v)) for k, v in (s.split("=") for s in a.scale))
    sys.path.insert(0, a.eqnet_path)
    from ttmt.associate import eqnet2_assoc as EQ
    from ttmt.synth.sets import SetReader
    from ttmt import datasets as DS
    model, device = EQ.load_model(a.checkpoint, a.eqnet_path, None)
    for path in a.manifests:
        man = json.load(open(path))
        ds = {r["dataset"] for r in man["records"]}.pop()
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        lld = st1.lonlat_depth(rd.man["xyz"], st1.dataset_centre(ds))
        order = [rd.man["stations"].index(c) for c in man["eqnet2"]["station_order"]]
        lab = sorted({r["label"] for r in man["records"]})[0]
        sig, noise = rd.arrays(lab)
        tr = rd.truth(lab)
        sc_r = EQ.annotate(model, device, ((sig + noise) * scales[ds]).astype(np.float32)[order], lld[order], tr.t0)
        sc_n = EQ.annotate(model, device, (noise * scales[ds]).astype(np.float32)[order], lld[order], tr.t0)
        sc_s = EQ.annotate(model, device, (sig * scales[ds]).astype(np.float32)[order], lld[order], tr.t0)
        dt = float(sc_r["dt"])
        wr, wn, ws = wins(sc_r["score"], dt), wins(sc_n["score"], dt), wins(sc_s["score"], dt)
        o = np.asarray(tr.t, float)
        cat = {"ridgecrest_2019": DS.RIDGECREST, "hinet_2012": DS.HINET}[ds]
        blk = next(r["block"] for r in rd.man["realisations"] if r["label"] == lab)
        print(f"{man['set_id']} record {lab}, block {blk}, t0 {tr.t0}")
        print(" win  t_start  d_origin  record  noise  signal_only")
        for i in range(wr.size):
            ts = tr.t0 + i * WIN_S
            d = float(np.min(np.maximum(0, np.maximum(o - (ts + WIN_S), ts - o)))) if o.size else np.inf
            print(f" {i:3d} {ts:8.1f} {d:8.1f}  {wr[i]:.3f}  {wn[i]:.3f}  {ws[i]:.3f}")
        far = np.array([np.min(np.maximum(0, np.maximum(o - (tr.t0 + i * WIN_S + WIN_S), tr.t0 + i * WIN_S - o))) > 5
                        for i in range(wr.size)])
        print(f" windows >5 s from every origin: {far.sum()}, max |record - noise| there "
              f"{np.abs(wr - wn)[far].max() if far.any() else float('nan'):.3f}")
        print(f" median window max: record {np.median(wr):.3f}, noise {np.median(wn):.3f}, signal only {np.median(ws):.3f}")


if __name__ == "__main__":
    main()
