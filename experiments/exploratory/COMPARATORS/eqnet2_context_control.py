"""Known-truth control for the amendment-7 failure (review of PR #89, 7 December 2026): does the EQNet2 score of a
window depend on what else is in the input, and does EQNet2 score pure noise high?

Per set (first tune record; tune partition only), largest score per 10 s window, the same scoring as stage 1:
  catalogue  count of catalogued events of the dataset inside the record's noise block (printed, not inferred);
  gauss      Gaussian noise with the per-station, per-component robust sd (1.4826 MAD) of the noise block (seed 20261207): no event;
  gauss_x100 the same Gaussian noise times 100 (amplitude dependence);
  ev_zero    one injected target alone: the signal-only array kept in [t-5 s, t+25 s] of the most isolated target
             (largest distance to any other true origin; printed), zero elsewhere;
  ev_gauss   that event on the Gaussian noise;
  ev_block   that event on the real noise block (the record minus the other injected events);
  block      the noise block alone;
  all_gauss  every injected signal of the record (signal-only array) on the Gaussian noise;
  all_zero   every injected signal alone (no noise).
Also printed (review of 1f745fd): the amplitude of the chosen event against the noise sd, the largest absolute score
difference between ev_gauss and gauss, and, for all_gauss / all_zero, the median window maximum over windows more
than 10 s from every true origin and the score of the chosen event's window next to ev_gauss / ev_zero.
Known truth: the event window must score high in ev_zero / ev_gauss, and gauss must score low; if gauss scores high,
EQNet2's output does not separate noise from events at this scale and any noise reference fails by construction.
Usage: python eqnet2_context_control.py tune_eqnet2.json [...] --checkpoint PTH --eqnet-path DIR --scale ...
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
WIN_S, SEED = 10.0, 20261207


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
    rng = np.random.default_rng(SEED)
    for path in a.manifests:
        man = json.load(open(path))
        ds = {r["dataset"] for r in man["records"]}.pop()
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        lld = st1.lonlat_depth(rd.man["xyz"], st1.dataset_centre(ds))
        order = [rd.man["stations"].index(c) for c in man["eqnet2"]["station_order"]]
        lab = sorted({r["label"] for r in man["records"]})[0]
        sig, noise = rd.arrays(lab)
        tr = rd.truth(lab)
        fs = float(rd.man["fs"])
        blk = next(r["block"] for r in rd.man["realisations"] if r["label"] == lab)
        cat = {"ridgecrest_2019": DS.RIDGECREST, "hinet_2012": DS.HINET}[ds].read_catalogue()
        ncat = sum(blk[0] <= e["t"] < blk[1] for e in cat)
        o = np.asarray(tr.t, float)
        iso = {e: float(np.min(np.abs(np.delete(o, e) - o[e]))) for e in range(o.size) if tr.target[e]
               and o[e] - 5 >= tr.t0 and o[e] + 25 <= tr.t0 + sig.shape[-1] / fs}
        tgt = sorted(iso, key=iso.get, reverse=True)[:1]
        print(f"{man['set_id']} record {lab}, block {blk}: catalogued events in the block {ncat}; "
              f"true origins {o.size}; isolated targets {len(tgt)}")
        sd = 1.4826 * np.median(np.abs(noise - np.median(noise, axis=-1, keepdims=True)), axis=-1, keepdims=True)
        # robust sd (MAD): the plain sd of a block that holds real events is inflated by them (first run: Hi-net)
        gauss = rng.standard_normal(noise.shape) * sd
        cases = {"gauss": gauss, "gauss_x100": gauss * 100, "block": noise}
        if tgt:
            e = tgt[0]
            t = tr.t0 + np.arange(sig.shape[-1]) / fs
            ev = np.where((t >= o[e] - 5) & (t <= o[e] + 25), sig, 0.0)
            cases.update(ev_zero=ev, ev_gauss=ev + gauss, ev_block=ev + noise, all_gauss=sig + gauss, all_zero=sig)
            print(f"  chosen event: max |signal| {np.abs(ev).max():.3e}, median noise sd {np.median(sd):.3e}, "
                  f"ratio {np.abs(ev).max() / np.median(sd):.2f}; nonzero samples {int((ev != 0).sum())}")
            iw = int((o[e] - tr.t0) // WIN_S)
            print(f"  most isolated target at {o[e]:.1f} s (window {iw}; nearest other origin {iso[e]:.1f} s), snr_med {np.nanmedian(tr.snr[e]):.1f}")
        far = np.array([np.min(np.abs(o - (tr.t0 + i * WIN_S + WIN_S / 2))) > 10 + WIN_S / 2
                        for i in range(int(sig.shape[-1] / fs // WIN_S))])
        raw = {}
        for k, x in cases.items():
            sc = EQ.annotate(model, device, (x * scales[ds]).astype(np.float32)[order], lld[order], tr.t0)
            raw[k] = np.asarray(sc["score"])
            w = wins(sc["score"], float(sc["dt"]))
            if k.startswith("all_"):
                print(f"  {k:10s} far windows (>10 s from every origin) {int(far[:w.size].sum())}, their median "
                      f"{np.median(w[:far.size][far[:w.size]]) if far.any() else float('nan'):.3f}")
            extra = f", event window {w[iw]:.3f}, windows >=4 away median {np.median(np.r_[w[:max(0, iw - 3)], w[iw + 4:]]):.3f}" if tgt else ""
            print(f"  {k:10s} median {np.median(w):.3f}, max {w.max():.3f}{extra}")
        if "ev_gauss" in raw:
            print(f"  max |score(ev_gauss) - score(gauss)| {np.abs(raw['ev_gauss'] - raw['gauss']).max():.2e}")


if __name__ == "__main__":
    main()
