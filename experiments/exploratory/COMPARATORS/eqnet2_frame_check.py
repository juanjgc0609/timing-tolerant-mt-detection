"""Rule-39 audit of the failed controls of amendment 7b (`eqnet2_same_context_out.txt`, 116e414): does the 7b statistic
read EQNet2's score in the wrong time frame?

Hypothesis H (from the code, not yet measured): EQNet2's event score is an event-centre score per station, in station
time: it peaks near the station's arrivals, and the origin is recovered as peak time - tt, tt being EQNet2's predicted
travel time (`ttmt.associate.eqnet2_assoc` docstring and `candidates`). The signal check, amendment 7 and 7b all read
the largest score within +-3 s of the true origin in station time, so for stations whose peak comes more than 3 s
after the origin the event is missed. Ridgecrest stations are 16-44 km from the frame origin, Hi-net 12-30 km (set
manifests), which fits the 7b positive control: isolated targets on Gaussian noise give d about 0 in Ridgecrest and
+0.5 in Hi-net.

Measured here (revised after the review of cf6f1a9: isolation by distance between origins leaves almost no target,
since the most isolated target of a record has its nearest other origin 8.3 s / 1.4 s away, context control; and a
peak search of 25 s could catch the next event). Known truth by construction instead: each chosen target's own
waveform s_e, rebuilt as in 7b (`eqnet2_same_context.rebuild`, wiring control (i) enforced), alone on Gaussian noise
at the block's robust sd (1.4826 MAD, seed 20261226), one inference per target. Targets: the first 3 targets of each
record in time order (30 per set, fixed before any score). Per target:
  station frame  near_st = largest score within +-3 s of the true origin, station time (the 7b reading);
  origin frame   near_or = largest score among samples whose origin estimate (t0 + j dt - max(tt, 0)) is within +-3 s
                 of the true origin, over stations (the reading of EQNet2's own stage 2);
  lag            per station, time of the largest score in [t_e - 3, t_e + 25] s minus t_e (median over stations;
                 with one event in the record nothing else can be caught), and the origin error of that peak,
                 peak time - tt - t_e.
Minimum, fixed before the run: at least 20 targets per set with finite reads; below it the set is not read.
Reading, written before the run (medians per set):
  H supported  if lag > 3 s in Ridgecrest, |origin error| <= 1.5 s in both sets and near_or >= near_st + 0.2 in
               Ridgecrest;
  H refuted    if near_or < 0.5 in a set (EQNet2 does not see a clean single event even in its own frame: then the
               input to EQNet2 is suspect, not the reading);
  otherwise    unresolved, report.
Controls (rule 40): positive, the reading code on a synthetic score with a known peak at t_e + 5 s and tt = 5 s gives
near_st = 0 and near_or = peak (self-test, before any data); negative, the same reads at the target time shifted by
150 s (circularly in the record) must give near_or below the unshifted one by more than 0.2.
Usage: python eqnet2_frame_check.py tune_eqnet2.json [...] --checkpoint PTH --eqnet-path DIR --scale ...
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
NEAR_S, LAG_S, SHIFT_S, SEED, N_PER_RECORD, MIN_N = 3.0, 25.0, 150.0, 20261226, 3, 20


def _mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def reads(score, tt, dt, t0, te):
    """(near_st, near_or, median lag, median origin error) of a target at te."""
    s = np.asarray(score, float)
    ts = t0 + dt * np.arange(s.shape[1])
    m = np.abs(ts - te) <= NEAR_S
    near_st = float(s[:, m].max()) if m.any() else float("nan")
    org = ts[None, :] - np.maximum(np.asarray(tt, float), 0.0)
    mo = np.abs(org - te) <= NEAR_S
    near_or = float(s[mo].max()) if mo.any() else float("nan")
    w = np.where((ts >= te - NEAR_S) & (ts <= te + LAG_S))[0]
    lags, errs = [], []
    for i in range(s.shape[0]):
        if w.size:
            j = w[np.argmax(s[i, w])]
            lags.append(ts[j] - te)
            errs.append(org[i, j] - te)
    return near_st, near_or, float(np.median(lags)), float(np.median(errs))


def self_test():
    dt, t0, te = 0.16, 0.0, 50.0
    ts = t0 + dt * np.arange(1000)
    sc = np.zeros((2, 1000)); sc[:, np.argmin(np.abs(ts - (te + 5)))] = 0.9
    tt = np.full((2, 1000), 5.0)
    st, orr, lag, err = reads(sc, tt, dt, t0, te)
    ok = st == 0 and orr == 0.9 and abs(lag - 5) < dt and abs(err) < dt
    print(f"self-test (peak at t_e + 5 s, tt 5 s): near_st {st}, near_or {orr}, lag {lag:.2f}, error {err:.2f} -> "
          f"{'ok' if ok else 'FAIL'}")
    if not ok:
        raise SystemExit("self-test fails")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("manifests", nargs="+")
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--eqnet-path", required=True)
    ap.add_argument("--scale", action="append", default=[])
    a = ap.parse_args(argv)
    self_test()
    from ttmt.synth.sets import SetReader
    scales = dict((k, float(v)) for k, v in (s.split("=") for s in a.scale))
    st1 = _mod("eqnet2_stage1", HERE / "eqnet2_stage1.py")
    sc7 = _mod("eqnet2_same_context", HERE / "eqnet2_same_context.py")
    sys.path.insert(0, a.eqnet_path)
    from ttmt.associate import eqnet2_assoc as EQ
    model, device = EQ.load_model(a.checkpoint, a.eqnet_path, None)
    rng = np.random.default_rng(SEED)
    med = {}
    for path in a.manifests:
        man = json.load(open(path))
        ds = {r["dataset"] for r in man["records"]}.pop()
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        lld = st1.lonlat_depth(rd.man["xyz"], st1.dataset_centre(ds))
        order = [rd.man["stations"].index(c) for c in man["eqnet2"]["station_order"]]
        rows = {"G1": [], "G1_shift": []}
        for lab in sorted(r["label"] for r in man["records"]):
            tr = rd.truth(lab)
            t0 = float(tr.t0)
            sig, noise = rd.arrays(lab)
            evs, t_ev, _ = sc7.rebuild(man["set_id"], ds, rd, lab)
            err = float(np.abs(np.sum(evs, axis=0) - sig).max() / np.abs(sig).max())
            if err > 1e-5 or np.abs(t_ev - np.asarray(tr.t, float)[:len(evs)]).max() >= 1e-9:
                raise SystemExit(f"{lab}: wiring control (i) fails")
            sd = 1.4826 * np.median(np.abs(noise - np.median(noise, -1, keepdims=True)), -1, keepdims=True)
            dur = sig.shape[-1] / float(rd.man["fs"])
            tg = sorted((e for e in range(len(evs)) if tr.target[e]), key=lambda e: t_ev[e])[:N_PER_RECORD]
            for e in tg:
                x = evs[e] + rng.standard_normal(noise.shape) * sd
                g = EQ.annotate(model, device, (np.asarray(x, np.float32) * scales[ds])[order], lld[order], t0)
                te = float(t_ev[e])
                rows["G1"].append(reads(g["score"], g["tt"], g["dt"], t0, te))
                rows["G1_shift"].append(reads(g["score"], g["tt"], g["dt"], t0, t0 + ((te - t0 + SHIFT_S) % dur)))
            print(f"{lab}: {len(tg)} targets scored alone on Gaussian noise")
        med[ds] = {}
        for k, v in rows.items():
            v = np.array(v, float)
            fin = np.isfinite(v[:, :2]).all(1)
            v = v[fin]
            med[ds][k] = dict(n=int(fin.sum()), near_st=float(np.median(v[:, 0])), near_or=float(np.median(v[:, 1])),
                              lag=float(np.median(v[:, 2])), abs_err=float(np.median(np.abs(v[:, 3]))))
            m = med[ds][k]
            print(f"  {man['set_id']} {k:8s} n {m['n']}: near_st {m['near_st']:.3f}, near_or {m['near_or']:.3f}, "
                  f"lag {m['lag']:+.2f} s, |origin error| {m['abs_err']:.2f} s")
    G = {d: med[d]["G1"] for d in med}
    if set(G) != {"ridgecrest_2019", "hinet_2012"}:
        v = "not read (both sets are needed)"
    elif min(g["n"] for g in G.values()) < MIN_N:
        v = f"not read (fewer than {MIN_N} targets with finite reads in a set)"
    elif not all(med[d]["G1_shift"]["near_or"] < G[d]["near_or"] - 0.2 for d in med):
        v = "controls fail: nothing read"
    elif min(g["near_or"] for g in G.values()) < 0.5:
        v = "H refuted (EQNet2 misses a clean single event in its own frame: check its input)"
    elif (G["ridgecrest_2019"]["lag"] > 3 and max(g["abs_err"] for g in G.values()) <= 1.5
          and G["ridgecrest_2019"]["near_or"] >= G["ridgecrest_2019"]["near_st"] + 0.2):
        v = "H supported (the 7b reading uses the wrong time frame)"
    else:
        v = "unresolved"
    print(f"VERDICT {v}")


if __name__ == "__main__":
    main()
