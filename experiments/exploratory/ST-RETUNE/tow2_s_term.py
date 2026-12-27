"""Effect of the TOW2 S station term on the frozen a6 comparators (exploratory; card `tow2_s_card.md`, written before
any run). Two steps:

    python tow2_s_term.py terms <scedc_dir> --out terms_ridgecrest_2019_tow2fix.json     (cloud; catalogue only)
    python tow2_s_term.py rescore <tune> --fix terms_ridgecrest_2019_tow2fix.json --out OUT.json   (laptop, CPU)

terms: rebuilds the registered terms from the SCSN analyst picks of days 190-196 (`tools/fetch_scedc_phases.py`) and
must reproduce `terms_ridgecrest_2019.json` (all 22 terms within 1e-3 s, same pick counts: wiring control; the
travel-time code changed after the file was written (E65), which moves terms by up to 6e-4 s),
then recomputes the S term of TOW2 from plausible S picks only: events with both a P and an S pick of TOW2 that pass
the registered selection, whose observed S - P lies within [0.8, 1.6] times the S - P of the frame's model at the
catalogue depth and distance. If at least 30 remain, the term is their median S residual; otherwise it is filled with
the median of the other stations' S terms (the registered rule for a missing term). Only that one number changes.
Controls (rule 40): the same plausibility filter applied to every other station must move its S term by less than
0.1 s (positive: their S picks are taken to be S); the filter keeps fewer than half of TOW2's S picks (negative: the
reviewer's measurement, S - P observed / predicted median 0.43, says most are not S; if not, the premise fails and
nothing is rescored).

rescore: for the frozen a6 configurations of PyOcto and GaMMA (`COMPARATORS/frozen/*_a6.json`, no retuning), with the
registered terms it must reproduce the frozen objective, recall T and recall C exactly (|diff| <= 1e-6, rule 26;
else that method stops), then with the corrected file. Paired difference (corrected minus registered) of recall T,
recall C and the objective, with a 95 % interval from the registered stratified bootstrap by block (2000 replicates,
seed 20261226; the operating point is recomputed in every replicate), and the false detections and threshold at the
operating point (30 per hour). Hi-net carries no terms, as registered, so only Ridgecrest can move.
"""
import argparse
import csv
import json
import os
import pathlib
import sys
import warnings

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
REG = HERE / "terms_ridgecrest_2019.json"
FROZEN = REPO / "experiments" / "exploratory" / "COMPARATORS" / "frozen"
SETS = ("ss_ridgecrest_2019_egf_v1", "ss_hinet_2012_egf_v1")
RATIO = (0.8, 1.6)
SEL = dict(min_weight=0.5, max_dist_km=60.0, gross_s=3.0, min_picks=30)
SEED, NB = 20261226, 2000


def residuals(codes, vel, picks, depth):
    """per (station, phase) list of (evid, residual, observed tt, model tt) under the registered selection (every pick
    line counts, as in `station_terms.from_catalogue`)."""
    idx = {c: i for i, c in enumerate(codes)}
    out = [[[], []] for _ in codes]
    for r in picks:
        s, ph = idx.get(str(r["sta"])), "PS".find(str(r["phase"]))
        if s is None or ph < 0 or float(r["weight"]) < SEL["min_weight"] or float(r["dist_km"]) > SEL["max_dist_km"]:
            continue
        z = max(float(depth[str(r["evid"])]), 0.01)
        tt = np.asarray(vel.times(np.array([0.0, 0.0, z]), np.array([[float(r["dist_km"]), 0.0, 0.0]])))[:, 0]
        x = float(r["tt_s"]) - tt[ph]
        if abs(x) < SEL["gross_s"]:
            out[s][ph].append((str(r["evid"]), x, float(r["tt_s"]), tt))
    return out


def plausible_s(res_s):
    """S residuals of the picks whose observed S - P (against the earliest P pick of the same event and station) is
    within RATIO of the model's."""
    res_p, res_s = res_s
    tp = {}
    for ev, _x, t, _tt in res_p:
        tp[ev] = min(t, tp.get(ev, np.inf))
    keep = []
    for ev, x, ts, tt in res_s:
        if ev in tp:
            r = (ts - tp[ev]) / (tt[1] - tt[0])
            if RATIO[0] <= r <= RATIO[1]:
                keep.append(x)
    return np.array(keep)


def cmd_terms(a):
    from ttmt.associate.velocity import Velocity1D
    from ttmt.associate import station_terms as ST
    reg = json.load(open(REG))
    codes = reg["codes"]
    depth = {e["evid"]: float(e["depth_km"]) for e in csv.DictReader(open(os.path.join(a.scedc_dir, "events.csv")))}
    res = residuals(codes, Velocity1D.hadley_kanamori(), csv.DictReader(open(os.path.join(a.scedc_dir, "picks.csv"))),
                    depth)
    d, n = ST.from_catalogue(codes, Velocity1D.hadley_kanamori(),
                             csv.DictReader(open(os.path.join(a.scedc_dir, "picks.csv"))), depth)
    d = ST.fill_missing(d)
    if [[len(res[i][0]), len(res[i][1])] for i in range(len(codes))] != n.tolist():
        raise SystemExit("the script's selection differs from station_terms.from_catalogue")
    err = float(np.abs(np.round(d, 4) - np.asarray(reg["terms_P_S_s"])).max())
    same_n = n.tolist() == reg["n_picks_P_S"]
    print(f"wiring: rebuilt terms vs registered, max |diff| {err:.1e} s, pick counts {'equal' if same_n else 'DIFFER'}")
    if err > 1e-3 or not same_n:
        raise SystemExit("wiring control fails: the catalogue does not rebuild the registered terms")
    rows, moved = {}, []
    for i, c in enumerate(codes):
        k = plausible_s(res[i])
        new = float(np.median(k)) if k.size >= SEL["min_picks"] else float("nan")
        rows[c] = dict(n_S=int(n[i, 1]), n_plausible=int(k.size), registered=float(d[i, 1]), plausible_median=new)
        print(f"  {c:5s} S: registered {d[i, 1]:+.4f} (n {n[i, 1]}), plausible {new:+.4f} (n {k.size})")
        if c != "TOW2" and np.isfinite(new):
            moved.append(abs(new - d[i, 1]))
    t = codes.index("TOW2")
    pos = bool(moved) and max(moved) < 0.1
    neg = rows["TOW2"]["n_plausible"] < 0.5 * rows["TOW2"]["n_S"]
    print(f"positive control (other stations move < 0.1 s): max move {max(moved) if moved else float('nan'):.3f} -> "
          f"{'ok' if pos else 'FAIL'}; negative control (TOW2 keeps < half): "
          f"{rows['TOW2']['n_plausible']}/{rows['TOW2']['n_S']} -> {'ok' if neg else 'FAIL'}")
    if not (pos and neg):
        raise SystemExit("a control fails: nothing is written")
    fix = np.asarray(reg["terms_P_S_s"], float)
    if rows["TOW2"]["n_plausible"] >= SEL["min_picks"]:
        fix[t, 1], how = round(rows["TOW2"]["plausible_median"], 4), "median of plausible S picks"
    else:
        fix[t, 1], how = round(float(np.median(np.delete(fix[:, 1], t))), 4), "median of the other S terms (too few)"
    out = dict(reg, terms_P_S_s=fix.tolist(), tow2_s_fix={"rule": how, "ratio_window": list(RATIO),
               "value": float(fix[t, 1]), "registered": float(reg["terms_P_S_s"][t][1]), "per_station": rows})
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(f"TOW2 S term: {reg['terms_P_S_s'][t][1]:+.4f} -> {fix[t, 1]:+.4f} ({how}); written {a.out}")


def cmd_rescore(a):
    sys.path.insert(0, str(REPO / "experiments" / "exploratory" / "COMPARATORS"))
    import tune_cli
    from ttmt.associate import pipeline as PL, tune as TU
    from ttmt.atlas import froc as F
    warnings.simplefilter("ignore", RuntimeWarning)
    out = {}
    for name in ("phasenet+pyocto_a6.json", "phasenet+gamma_a6.json"):
        fz = json.load(open(FROZEN / name))
        m, cfg = fz["method"], dict(fz["params"])
        runs, recs_by = {}, {}
        for key, tfile in (("registered", REG), ("corrected", pathlib.Path(a.fix))):
            recs = []
            for s in SETS:
                path = str(pathlib.Path(a.tune) / s / "tune_phasenet.json")
                for r in TU.load_manifest(path, m):
                    if "ridgecrest" in path:
                        r.data["terms"] = tune_cli.load_terms(str(tfile), r.data["frame"])
                    recs.append(r)
            if TU.partition_hash(recs) != fz["partition"]:
                raise SystemExit(f"{m}: not the frozen partition")
            runner = PL.runner(m)
            runs[key] = [runner(cfg, r) for r in recs]
            recs_by[key] = recs
        recs = recs_by["registered"]
        obj = TU.objective(recs, runs["registered"])
        rep = max(abs(obj[0] - fz["objective"]), abs(obj[1] - fz["recall_T"]), abs(obj[2] - fz["recall_C"]))
        print(f"{m}: registered terms objective {obj[0]:.6f} T {obj[1]:.6f} C {obj[2]:.6f}; frozen "
              f"{fz['objective']:.6f} / {fz['recall_T']:.6f} / {fz['recall_C']:.6f}; max |diff| {rep:.1e}")
        if rep > 1e-6:
            out[m] = {"reproduced": False, "max_abs_diff": rep}
            print(f"{m}: frozen number not reproduced: stop for this method (rule 26)")
            continue
        hours = np.concatenate([r.block_hours for r in recs])
        strata = np.concatenate([np.full(len(r.block_hours), r.stratum) for r in recs])
        pool, off = F.Pool(hours, strata), 0
        for i, r in enumerate(recs):
            ev_block = np.array([r.block(t) for t in r.truth.t], int) + off
            F.score_record(pool, r.truth, r.k, r.subsets, r.centroid, ev_block, lambda t, r=r, o=off: r.block(t) + o,
                           {k: runs[k][i] for k in runs}, weights=r.weights)
            off += len(r.block_hours)
        T = pool.ev_regime == "T"
        C = (pool.ev_regime == "C") | (pool.ev_regime == "iso")

        def stat(mult=None):
            g = {k: F.hits(pool, k, TU.BUDGET, mult) for k in runs}
            v = {k: (F.recall(pool, g[k], T, mult), F.recall(pool, g[k], C, mult)) for k in runs}
            dT = v["corrected"][0] - v["registered"][0]
            dC = v["corrected"][1] - v["registered"][1]
            return np.array([dT, dC, (dT + dC) / 2]), v

        d0, v0 = stat()
        draw, rng = F._resampler(pool), np.random.default_rng(SEED)
        bs = np.array([stat(draw(rng))[0] for _ in range(NB)])
        lo, hi = np.quantile(bs, 0.025, axis=0), np.quantile(bs, 0.975, axis=0)
        fa = {}
        for k in runs:
            s, lab, _ = pool.runs[k]
            thr = F.operating_point(s, lab, np.ones(len(s)), float(hours.sum()), TU.BUDGET)
            fa[k] = dict(threshold=thr, false=int(((s >= thr) & (lab == F.FALSE)).sum()),
                         detections=int((s >= thr).sum()))
        hT = {k: F.hits(pool, k, TU.BUDGET) for k in runs}
        out[m] = {"reproduced": True, "n_T": int(T.sum()), "n_C": int(C.sum()), "hours": float(hours.sum()),
                  "recall": {k: {"T": v0[k][0], "C": v0[k][1]} for k in runs},
                  "diff_corrected_minus_registered": {n_: {"estimate": float(d0[j]), "lo95": float(lo[j]),
                                                           "hi95": float(hi[j])}
                                                      for j, n_ in enumerate(("recall_T", "recall_C", "objective"))},
                  "targets_T_gained_lost": [int((hT["corrected"] & ~hT["registered"] & T).sum()),
                                            int((~hT["corrected"] & hT["registered"] & T).sum())],
                  "targets_C_gained_lost": [int((hT["corrected"] & ~hT["registered"] & C).sum()),
                                            int((~hT["corrected"] & hT["registered"] & C).sum())],
                  "operating_point": fa}
        print(json.dumps({m: out[m]}, indent=1))
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("terms")
    t.add_argument("scedc_dir")
    t.add_argument("--out", required=True)
    r = sub.add_parser("rescore")
    r.add_argument("tune")
    r.add_argument("--fix", required=True)
    r.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    (cmd_terms if a.cmd == "terms" else cmd_rescore)(a)


if __name__ == "__main__":
    main()
