"""LIMITS E2 runner (card: experiments/exploratory/LIMITS/card.md, "E2"; unchanged by amendment 2): the frozen a6
GaMMA and PyOcto (experiments/exploratory/COMPARATORS/frozen/phasenet+{gamma,pyocto}_a6.json; Hi-net without station
terms, as registered) on the 80 gcal-half Hi-net events, next to arm D, at 30 false detections per hour set on the
same-day noise windows. Written before any run; nothing here has read real data.

Stages (laptop; no cloud default paths):
  reproduce  TUNE_DIR --method phasenet+gamma|phasenet+pyocto
             rule 26 first: the frozen a6 trial on the registered tuning partition must give its frozen objective
             within 1e-6 (the same control as ST-RETUNE/tow2_retune.py); otherwise nothing else runs
  real       --work W --sample F --out OUT.json [--methods phasenet+gamma,phasenet+pyocto,armd,armd_ray]
             [--picker phasenet|synthetic]
  fake       --work EMPTY_DIR   (cloud check of the plumbing with a stub associator and a synthetic picker)

Declared details:
- event windows: the 150 s window of each of the 80 events (origin at 60 s), already read by GCAL; noise: every
  noise window of the 80 events' days (both halves of run_e1p's split; E2 sets no oracle threshold);
- picker: PhaseNet with the configuration's pk_weights, annotated on the window (ttmt.associate.pickers), saved with
  pickers.save_probabilities so that pipeline.run_pipeline reads it as in tuning;
- frame: Frame.around(Stations(codes, xyz of the Hi-net tune record), Velocity1D.jma2001()), the record's frame;
  event positions from isolated.json lat/lon by datasets.HINET.to_xy(lat, lon, HINET.frame());
- operating point: stats.operating_point on the scores of all detections on the noise windows (all false), budget 30
  per hour; a hit is a detection with score >= threshold within stats.TOL_S and stats.TOL_KM of the catalogue origin;
- reported: hits on the 80 and on the 66 usable (GCAL §12 label, read from the GCAL rows file if given), false per hour
  with stats.budget_check, paired exact McNemar of each comparator against arm D (straight, the P1 Hi-net primary);
- arm D runs on the slice [origin - 12 s, origin + 45 s] as in run_e1p (declared difference from P1: M0 on the slice).
"""
import argparse
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(HERE))
from ttmt import stats as ST                                          # noqa: E402

FROZEN = ROOT / "experiments" / "exploratory" / "COMPARATORS" / "frozen"
METHODS = {"phasenet+gamma": FROZEN / "phasenet+gamma_a6.json", "phasenet+pyocto": FROZEN / "phasenet+pyocto_a6.json"}
BUDGET = 30.0


def frozen(method):
    return json.load(open(METHODS[method]))


def reproduce(tune, method):
    """rule 26: the frozen a6 trial reproduces its objective (the ST-RETUNE control, registered terms file)."""
    import dataclasses
    import importlib.util
    spec = importlib.util.spec_from_file_location("tow2", ROOT / "experiments/exploratory/ST-RETUNE/tow2_retune.py")
    T2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(T2)
    tune_cli, L, PL, SP, TU = T2._mods()
    recs = []
    for s in T2.SETS:
        path = str(Path(tune) / s / "tune_phasenet.json")
        for r in TU.load_manifest(path, method):
            if "ridgecrest" in path:
                r.data["terms"] = tune_cli.load_terms(str(T2.HERE / "terms_ridgecrest_2019.json"), r.data["frame"])
            recs.append(r)
    if TU.partition_hash(recs) != T2.PARTITION:
        raise SystemExit("not the registered tuning partition: stop")
    reg = frozen(method)
    got = TU.objective(recs, [PL.runner(method)(dict(reg["params"]), r) for r in recs])[0]
    ok = abs(got - reg["objective"]) <= 1e-6
    print(f"{method}: frozen a6 trial {reg['trial']}: {got:.6f} vs {reg['objective']:.6f} -> {'OK' if ok else 'FAILS'}")
    if not ok:
        raise SystemExit("rule 26 control fails: nothing else runs")
    return dict(method=method, trial=reg["trial"], got=float(got), frozen=float(reg["objective"]),
                diff=float(abs(got - reg["objective"])), commit=head_commit())


def head_commit():
    import subprocess
    return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()


def gate_path(out, method):
    return Path(out).with_suffix(f".{method}.reproduced.json")


def check_gate(out, method):
    """rule 26 gate for `real`: the file written by `reproduce` for this output, |diff| <= 1e-6, same commit."""
    p = gate_path(out, method)
    if not p.exists():
        sys.exit(f"run `reproduce ... --out {out}` for {method} first (rule 26)")
    g = json.load(open(p))
    if g.get("method") != method or not (g.get("diff", 1.0) <= 1e-6) or g.get("commit") != head_commit():
        sys.exit(f"{p.name}: not a passing reproduction at this commit ({g}); run `reproduce` again (rule 26)")
    return g


class AssocRunner:
    """one frozen pick-based pipeline on one (7, 3, n) window; returns Detections in window time."""

    def __init__(self, method, sta_xyz, codes, picker="phasenet", associate=None):
        from ttmt.associate.base import Frame
        from ttmt.associate.velocity import Velocity1D
        from ttmt.atlas.schema import Stations
        self.method, self.cfg = method, dict(frozen(method)["params"]) if method in METHODS else {}
        self.codes, self.picker, self.sta = list(codes), picker, np.asarray(sta_xyz, float)
        self.frame = Frame.around(Stations(np.array(self.codes), self.sta), Velocity1D.jma2001())
        self.associate = associate                         # test stub only
        self.tmp = Path(tempfile.mkdtemp(prefix="limits_e2_"))

    def probs(self, raw, tp=None, ts=None):
        from ttmt.associate import pickers
        if self.picker == "synthetic":
            import run_e1p as E
            return E.ArmDRunner.probs(self, raw, tp, ts)
        import obspy
        st = obspy.Stream()
        for i, code in enumerate(self.codes):
            for c, comp in enumerate("ENZ"):
                st += obspy.Trace(np.nan_to_num(raw[i, c]).astype(np.float32),
                                  dict(network="N", station=code, channel=f"HH{comp}", sampling_rate=100.0))
        return pickers.annotate_seisbench(st, self.codes, weights=self.cfg.get("pk_weights", "original"), t0=0.0)

    def run(self, raw, tp=None, ts=None):
        from ttmt.associate import pickers, pipeline
        prob, dt, t0 = self.probs(raw, tp, ts)
        path = self.tmp / "prob.npz"
        pickers.save_probabilities(str(path), prob, dt, t0, self.codes, "PhaseNet", self.cfg.get("pk_weights"))
        if self.associate is not None:
            return self.associate(pickers.load_probabilities(str(path), self.codes))
        return pipeline.run_pipeline(self.method, self.cfg, self.frame, str(path)).det


def hit(det, thr, t_true, xy_true):
    if len(det.s) == 0:
        return False
    ok = (det.s >= thr) & (np.abs(det.t - t_true) <= ST.TOL_S) & \
         (np.hypot(*(np.asarray(det.xyz)[:, :2] - np.asarray(xy_true)).T) <= ST.TOL_KM)
    return bool(np.any(ok))


def real_stage(W, ids, methods, runners, ev_xy, usable=None, log=print, accept_empty=False):
    """E2 on the 80: per method, threshold on the noise windows, hits on the events, false per hour."""
    import run_e1p as E
    C, pools = E.load_pool(W, ids)
    noise_q = pools[0] + pools[1]
    by = {e["id"]: e for e in C["isolated"]}
    out = dict(n=len(ids), methods={}, hits={})
    for m in methods:
        R = runners[m]
        sc, fp_windows = [], 0
        for q in noise_q:
            x = np.load(Path(W) / "win" / f"win_{int(round(q))}.npz")["data"]
            d = R.run(E.slice_of(x)) if m.startswith("armd") else R.run(x)
            sc += list(d.s)
        span = E.SCAN if m.startswith("armd") else 150.0
        hours = len(noise_q) * span / 3600.0
        if m.startswith("armd"):
            thr, hours = E.noise_threshold(sc, len(noise_q), accept_empty=accept_empty)
        elif sc:
            thr = ST.operating_point(np.asarray(sc), np.full(len(sc), ST.FALSE), hours, BUDGET)
        elif accept_empty:
            thr = -np.inf
        else:
            raise SystemExit(f"{m} gave no score on the noise windows: audit it before accepting -inf")
        false_n = int(np.sum(np.asarray(sc) >= thr)) if sc else 0
        h = []
        for i in ids:
            x = np.load(Path(W) / "win" / f"win_{int(round(by[i]['t'] + E.WIN0))}.npz")["data"]
            if m.startswith("armd"):
                d = R.run(E.slice_of(x))
                h.append(hit(d, thr, E.SL_PRE, ev_xy[i]))
            else:
                d = R.run(x)
                h.append(hit(d, thr, -E.WIN0, ev_xy[i]))
        out["hits"][m] = h
        k = int(np.sum(h))
        out["methods"][m] = dict(threshold=thr, hours=hours, false=false_n, false_per_hour=false_n / hours,
                                 hits=k, wilson=ST_wilson(k, len(ids)))
        if usable is not None:
            ku = int(np.sum([hh for hh, u in zip(h, usable) if u]))
            out["methods"][m]["hits_usable"] = (ku, int(np.sum(usable)))
        log(f"{m}: hits {k}/{len(ids)}, false {false_n} in {hours:.2f} h")
    if "armd" in out["hits"]:
        d = np.asarray(out["hits"]["armd"], bool)
        for m in methods:
            if m.startswith("phasenet+"):
                c = np.asarray(out["hits"][m], bool)
                out["methods"][m]["mcnemar_vs_armd"] = dict(only_m=int(np.sum(c & ~d)), only_armd=int(np.sum(d & ~c)),
                                                            p_m_better=ST.exact_mcnemar(int(np.sum(c & ~d)),
                                                                                        int(np.sum(d & ~c))),
                                                            p_armd_better=ST.exact_mcnemar(int(np.sum(d & ~c)),
                                                                                           int(np.sum(c & ~d))))
    return out


def ST_wilson(k, n):
    from ttmt.limits import wilson
    return wilson(k, n)


def fake(Wd):
    """plumbing check: a fake isolated.json with 3 events and 8 noise windows, a stub associator that finds an event
    when both P probabilities peak, and arm D with the synthetic picker."""
    import run_e1p as E
    from ttmt.atlas.schema import Detections
    Wd = Path(Wd)
    if Wd.exists() and any(Wd.iterdir()):
        sys.exit("fake mode needs an empty folder")
    rng = np.random.default_rng(12)
    rec = E.FakeRec(rng)
    W = Wd / "hinet"; (W / "win").mkdir(parents=True)
    d0 = 1346598000
    pool = [d0 + 600 + 200 * k for k in range(8)]
    for q in pool:
        np.savez_compressed(W / "win" / f"win_{q}.npz", data=1e3 * E._ar(rng, (7, 3, 15000)), t0=q)
    ids, iso, ev_xy = [], [], {}
    for k, e in enumerate(rec.catalogue):
        t = d0 + 30000 + 300 * k
        x = rec.cut(e["t"] - 60.0, e["t"] + 90.0)
        np.savez_compressed(W / "win" / f"win_{int(round(t + E.WIN0))}.npz", data=x, t0=t + E.WIN0)
        ids.append(f"fake:{k}"); iso.append(dict(id=f"fake:{k}", t=float(t))); ev_xy[f"fake:{k}"] = (e["x"], e["y"])
    json.dump(dict(noise_pool={str(d0): pool}, isolated=iso), open(W / "isolated.json", "w"))

    def stub(loaded):
        prob, dt, t0, _ = loaded
        pk = prob[:, :, 0].max(1)
        if np.sum(pk > 0.5) >= 4:
            j = int(np.median(prob[:, :, 0].argmax(1)))
            return Detections(np.array([60.0]), np.array([[0.0, 0.0, 8.0]]), np.array([float(pk.mean())]))
        return Detections(np.zeros(0), np.zeros((0, 3)), np.zeros(0))
    model = E.RD.pred_model("hinet_2012")
    arr = {i: E.arrivals((e["x"], e["y"], e["z"]), rec.xyz, model) for i, e in zip(ids, rec.catalogue)}

    class Syn(AssocRunner):                                  # synthetic picks at the true arrivals of event windows
        def run(self, raw, tp=None, ts=None):
            key = next((i for i in ids if np.allclose(raw, np.load(W / "win" / f"win_{int(round(iso[ids.index(i)]['t'] + E.WIN0))}.npz")["data"])), None)
            tp, ts = (arr[key][0] + 60.0, arr[key][1] + 60.0) if key else (None, None)
            return super().run(raw, tp, ts)
    runners = {"phasenet+stub": Syn("phasenet+stub", rec.xyz, E.STATIONS, picker="synthetic", associate=stub)}
    ev_xy = {i: (0.0, 0.0) for i in ids}
    out = real_stage(W, ids, ["phasenet+stub"], runners, ev_xy, accept_empty=True)
    ok = out["methods"]["phasenet+stub"]["hits"] == 3 and out["methods"]["phasenet+stub"]["false"] == 0
    print(json.dumps(out["methods"], default=float))
    print("FAKE E2 PLUMBING", "OK" if ok else "FAILS")
    return ok


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("reproduce"); r.add_argument("tune"); r.add_argument("--method", required=True,
                                                                             choices=list(METHODS))
    r.add_argument("--out", required=True, help="the OUT.json that `real` will write")
    q = sub.add_parser("real"); q.add_argument("--work", required=True); q.add_argument("--sample", required=True)
    q.add_argument("--out", required=True); q.add_argument("--usable")
    q.add_argument("--methods", default="phasenet+gamma,phasenet+pyocto,armd,armd_ray")
    q.add_argument("--accept-empty-noise", action="store_true", help="only after an audit")
    f = sub.add_parser("fake"); f.add_argument("--work", required=True)
    a = ap.parse_args()
    if a.cmd == "reproduce":
        g = reproduce(a.tune, a.method)
        json.dump(g, open(gate_path(a.out, a.method), "w"), indent=1)
        print(f"wrote {gate_path(a.out, a.method).name}"); return
    if a.cmd == "fake":
        sys.exit(0 if fake(a.work) else 1)
    import run_e1p as E
    from ttmt import datasets as DS
    ids = [ln.strip() for ln in open(a.sample) if ln.strip()]
    if len(ids) != 80:
        sys.exit(f"the sample has {len(ids)} ids, the card says 80: stop")
    for m in a.methods.split(","):
        if m in METHODS:
            check_gate(a.out, m)
    rec_xyz = E.RD.load_record("hinet_2012").xyz
    C = json.load(open(Path(a.work) / "isolated.json"))
    by = {e["id"]: e for e in C["isolated"]}
    cen = DS.HINET.frame()
    ev_xy = {i: tuple(float(v) for v in DS.HINET.to_xy(by[i]["lat"], by[i]["lon"], cen)) for i in ids}
    usable = None
    if a.usable:
        us = set(ln.strip() for ln in open(a.usable) if ln.strip())
        usable = [i in us for i in ids]
    runners = {}
    for m in a.methods.split(","):
        if m in METHODS:
            runners[m] = AssocRunner(m, rec_xyz, E.STATIONS)
        elif m in ("armd", "armd_ray"):
            runners[m] = E.ArmDRunner(rec_xyz, "straight" if m == "armd" else "ray", "phasenet")
    out = real_stage(a.work, ids, a.methods.split(","), runners, ev_xy, usable,
                     accept_empty=a.accept_empty_noise)
    json.dump(out, open(a.out, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
