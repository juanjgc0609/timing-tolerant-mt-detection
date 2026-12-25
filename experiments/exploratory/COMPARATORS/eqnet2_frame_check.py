"""Rule-39 audit of the failed controls of amendment 7b (`eqnet2_same_context_out.txt`, 116e414): does the 7b statistic
read EQNet2's score in the wrong time frame?

Hypothesis H (from the code, not yet measured): EQNet2's event score is an event-centre score per station, in station
time: it peaks near the station's arrivals, and the origin is recovered as peak time - tt, tt being EQNet2's predicted
travel time (`ttmt.associate.eqnet2_assoc` docstring and `candidates`). The signal check, amendment 7 and 7b all read
the largest score within +-3 s of the true origin in station time, so for stations whose peak comes more than 3 s
after the origin the event is missed. Ridgecrest stations are 16-44 km from the frame origin, Hi-net 12-30 km (set
manifests), which fits the 7b positive control: isolated targets on Gaussian noise give d about 0 in Ridgecrest and
+0.5 in Hi-net.

Measured here, per set, on the isolated targets (no other true origin within +-10 s):
  station frame  near_st = largest score within +-3 s of the true origin, station time (the 7b reading);
  origin frame   near_or = largest score among samples whose origin estimate (t0 + j dt - max(tt, 0)) is within +-3 s
                 of the true origin, over stations (the reading of EQNet2's own stage 2);
  lag            per station, time of the largest score in [t_e - 3, t_e + 25] s minus t_e (median over stations), and
                 the origin error of that peak, peak time - tt - t_e.
Backgrounds: R = the stored stage-1 record scores (no inference); G = all injected signals on Gaussian noise at the
block's robust sd (1.4826 MAD, seed 20261226), one inference per record (known-truth control: clean events).
Reading, written before the run (per set, background G):
  H supported  if median lag > 3 s in Ridgecrest, median |origin error| <= 1.5 s in both sets and median near_or >=
               median near_st + 0.2 in Ridgecrest;
  H refuted    if median near_or < 0.5 in a set (EQNet2 does not see clean isolated events even in its own frame:
               then the input to EQNet2 is suspect, not the reading);
  otherwise    unresolved, report.
Controls (rule 40): positive, the reading code on a synthetic score with a known peak at t_e + 5 s and tt = 5 s gives
near_st = 0 and near_or = peak (checked before any data); negative, the same reads at the target time shifted by 150 s
(circularly in the record) on G must give near_or well below the unshifted one.
Usage: python eqnet2_frame_check.py tune_eqnet2.json [...] --checkpoint PTH --eqnet-path DIR --scale ... [--no-gpu]
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
NEAR_S, ISO_S, LAG_S, SHIFT_S, SEED = 3.0, 10.0, 25.0, 150.0, 20261226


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
    ap.add_argument("--checkpoint")
    ap.add_argument("--eqnet-path")
    ap.add_argument("--scale", action="append", default=[])
    ap.add_argument("--no-gpu", action="store_true", help="background R only (no inference)")
    a = ap.parse_args(argv)
    self_test()
    from ttmt.synth.sets import SetReader
    scales = dict((k, float(v)) for k, v in (s.split("=") for s in a.scale))
    if not a.no_gpu:
        st1 = _mod("eqnet2_stage1", HERE / "eqnet2_stage1.py")
        sys.path.insert(0, a.eqnet_path)
        from ttmt.associate import eqnet2_assoc as EQ
        model, device = EQ.load_model(a.checkpoint, a.eqnet_path, None)
    rng = np.random.default_rng(SEED)
    verdict = {}
    for path in a.manifests:
        man = json.load(open(path))
        ds = {r["dataset"] for r in man["records"]}.pop()
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        root = Path(path).resolve().parent
        if not a.no_gpu:
            lld = st1.lonlat_depth(rd.man["xyz"], st1.dataset_centre(ds))
            order = [rd.man["stations"].index(c) for c in man["eqnet2"]["station_order"]]
        rows = {"R": [], "G": [], "G_shift": []}
        for r in sorted(man["records"], key=lambda r: r["label"]):
            lab = r["label"]
            tr = rd.truth(lab)
            o = np.asarray(tr.t, float)
            t0 = float(tr.t0)
            z = np.load(root / r["eqnet2"])
            dt = float(z["dt"])
            iso = [e for e in range(len(o)) if tr.target[e] and np.isfinite(o[e])
                   and np.all(np.abs(np.delete(o, e)[np.isfinite(np.delete(o, e))] - o[e]) >= ISO_S)]
            bg = {"R": (z["score"], z["tt"])}
            if not a.no_gpu and iso:
                sig, noise = rd.arrays(lab)
                sd = 1.4826 * np.median(np.abs(noise - np.median(noise, -1, keepdims=True)), -1, keepdims=True)
                x = sig + rng.standard_normal(noise.shape) * sd
                g = EQ.annotate(model, device, (np.asarray(x, np.float32) * scales[ds])[order], lld[order], t0)
                bg["G"] = (g["score"], g["tt"])
            dur = z["score"].shape[1] * dt
            for e in iso:
                for k, (sc, tt) in bg.items():
                    rows[k].append(reads(sc, tt, dt, t0, o[e]))
                    if k == "G":
                        rows["G_shift"].append(reads(sc, tt, dt, t0, t0 + ((o[e] - t0 + SHIFT_S) % dur)))
        print(f"{man['set_id']}: isolated targets {len(rows['R'])}")
        med = {}
        for k, v in rows.items():
            if not v:
                continue
            v = np.array(v)
            med[k] = dict(near_st=float(np.nanmedian(v[:, 0])), near_or=float(np.nanmedian(v[:, 1])),
                          lag=float(np.nanmedian(v[:, 2])), abs_err=float(np.nanmedian(np.abs(v[:, 3]))))
            print(f"  {k:8s} n {len(v)}: near_st {med[k]['near_st']:.3f}, near_or {med[k]['near_or']:.3f}, "
                  f"lag {med[k]['lag']:+.2f} s, |origin error| {med[k]['abs_err']:.2f} s")
        verdict[ds] = med
    if "G" not in verdict.get("ridgecrest_2019", {}) or "G" not in verdict.get("hinet_2012", {}):
        print("VERDICT not read (background G missing)")
        return
    G = {d: verdict[d]["G"] for d in verdict}
    neg_ok = all(verdict[d]["G_shift"]["near_or"] < G[d]["near_or"] - 0.2 for d in verdict)
    if not neg_ok:
        v = "controls fail: nothing read"
    elif min(g["near_or"] for g in G.values()) < 0.5:
        v = "H refuted (EQNet2 misses clean isolated events in its own frame: check its input)"
    elif (G["ridgecrest_2019"]["lag"] > 3 and max(g["abs_err"] for g in G.values()) <= 1.5
          and G["ridgecrest_2019"]["near_or"] >= G["ridgecrest_2019"]["near_st"] + 0.2):
        v = "H supported (the 7b reading uses the wrong time frame)"
    else:
        v = "unresolved"
    print(f"VERDICT {v}")


if __name__ == "__main__":
    main()
