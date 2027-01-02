"""Descriptive reading of EQNet2's 60 tuning trials (ATLAS-0 amendment 5, `tuning_ledger_a5.csv`): what the ledger
cannot give. Written before it was run; every figure is descriptive, no rule of ATLAS-0 reads it.

    python eqnet2_a5_read.py <tune_eqnet2.json of Ridgecrest> <tune_eqnet2.json of Hi-net> --out PATH   # laptop, CPU

For the frozen trial (the registered best, `ledger.best`):
- interval: stratified block bootstrap (`froc._resampler`, the registered unit) of objective, recall T and recall C,
  seed 20270102, 2000 draws;
- per network: recall T and C of each network at the joint operating point (the one the objective uses), and the
  objective of each network alone at its own operating point (30 false detections per hour on its own hours);
- selection: the optimism of taking the best of 60 (Efron's bootstrap estimate: in each of 500 draws the best of
  the 60 trials on the draw, its value on the draw minus its value on the original records; the mean is the
  optimism), and the rank of the frozen trial across draws.
Positive control (rule 40): every trial's objective recomputed here equals its ledger row within 1e-6, else stop.
Negative control: the same reading with every detection moved 150 s later must give recall T and C near 0
(printed; must be below 0.05).
"""
import argparse
import csv
import json
import os
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("manifests", nargs=2)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    import warnings
    warnings.simplefilter("ignore", RuntimeWarning)
    import eqnet2_stage1 as S1
    from ttmt.associate import eqnet2_assoc as EQ, ledger as L, tune as TU
    from ttmt.atlas import froc as F
    from ttmt.atlas.schema import Detections

    rows = sorted((r for r in csv.DictReader(open(L.LEDGER_A5)) if r["method"] == "eqnet2" and r["status"] == "ok"),
                  key=lambda r: int(r["trial"]))
    best = L.best("eqnet2", L.LEDGER_A5)
    recs, rec_set = [], []
    for m in a.manifests:
        rs = S1.load_records([m])
        recs += rs
        rec_set += [os.path.basename(os.path.dirname(os.path.abspath(m)))] * len(rs)
    run = EQ.runner()
    dets = {}
    for r in rows:
        d = [run(json.loads(r["params"]), rec) for rec in recs]
        got = TU.objective(recs, d)[0]
        if abs(got - float(r["objective"])) > 1e-6:
            raise SystemExit(f"trial {r['trial']}: objective {got:.6f}, ledger {r['objective']}: not reproduced")
        dets[int(r["trial"])] = d
    print(f"positive control: {len(rows)} trials reproduce their ledger objectives within 1e-6", flush=True)
    bt = int(best["trial"])
    shifted = [Detections(np.asarray(x.t) + 150.0, np.asarray(x.xyz), np.asarray(x.s)) for x in dets[bt]]

    hours = np.concatenate([r.block_hours for r in recs])
    strata = np.concatenate([np.full(len(r.block_hours), r.stratum) for r in recs])
    pool, off = F.Pool(hours, strata), 0
    ev_set = []
    for i, r in enumerate(recs):
        n0 = len(pool.ev_cell)
        ev_block = np.array([r.block(t) for t in r.truth.t], int) + off
        runs = {f"t{k}": dets[k][i] for k in dets}
        runs["neg"] = shifted[i]
        F.score_record(pool, r.truth, r.k, r.subsets, r.centroid, ev_block, lambda t, r=r, o=off: r.block(t) + o,
                       runs, weights=r.weights)
        ev_set += [rec_set[i]] * (len(pool.ev_cell) - n0)
        off += len(r.block_hours)
    ev_set = np.array(ev_set)
    T = pool.ev_regime == "T"
    C = (pool.ev_regime == "C") | (pool.ev_regime == "iso")

    def obj(name, mult=None):
        g = F.hits(pool, name, TU.BUDGET, mult)
        rT, rC = F.recall(pool, g, T, mult), F.recall(pool, g, C, mult)
        return (rT + rC) / 2, rT, rC, g

    o0 = obj(f"t{bt}")
    neg = obj("neg")
    out = {"frozen_trial": bt, "params": json.loads(best["params"]), "objective": o0[0], "recall_T": o0[1],
           "recall_C": o0[2], "n_T": int(T.sum()), "n_C": int(C.sum()),
           "negative_control": {"recall_T": neg[1], "recall_C": neg[2],
                                "ok": bool(neg[1] < 0.05 and neg[2] < 0.05)}}
    draw, rng = F._resampler(pool), np.random.default_rng(20270102)
    bs = np.array([obj(f"t{bt}", draw(rng))[:3] for _ in range(2000)])
    out["interval95"] = {k: [float(np.quantile(bs[:, j], 0.025)), float(np.quantile(bs[:, j], 0.975))]
                         for j, k in enumerate(("objective", "recall_T", "recall_C"))}
    per = {}
    for nm in sorted(set(rec_set)):
        ms = ev_set == nm
        per[nm] = {"recall_T_joint_op": F.recall(pool, o0[3], T & ms), "recall_C_joint_op": F.recall(pool, o0[3], C & ms),
                   "n_T": int((T & ms).sum()), "n_C": int((C & ms).sum())}
        sub = [k for k in range(len(recs)) if rec_set[k] == nm]
        own = TU.objective([recs[k] for k in sub], [dets[bt][k] for k in sub])
        per[nm]["own_op"] = {"objective": own[0], "recall_T": own[1], "recall_C": own[2], "hours": own[5]}
    out["per_network"] = per
    base = {k: obj(f"t{k}")[0] for k in dets}
    opt, rank = [], []
    rng2 = np.random.default_rng(20270103)
    for _ in range(500):
        mu = draw(rng2)
        v = {k: obj(f"t{k}", mu)[0] for k in dets}
        kb = max(v, key=lambda k: (v[k], -k))
        opt.append(v[kb] - base[kb])
        rank.append(1 + sum(v[k] > v[bt] for k in v))
    out["selection"] = {"optimism_mean": float(np.mean(opt)), "optimism_q95": float(np.quantile(opt, 0.95)),
                        "objective_minus_optimism": o0[0] - float(np.mean(opt)),
                        "frozen_rank_median": float(np.median(rank)),
                        "frozen_rank_1_share": float(np.mean(np.array(rank) == 1)), "draws": 500}
    print(json.dumps(out, indent=1, sort_keys=True))
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    return 0 if out["negative_control"]["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
