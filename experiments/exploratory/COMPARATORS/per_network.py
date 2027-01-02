"""Per-network reading of the frozen comparators on the tuning partition (descriptive; written 2 January 2027 before
it was run; no rule of ATLAS-0 reads it). The tuning partition is already used: nothing here touches the read
partition.

    python per_network.py <tune dir> --frozen FILE [--frozen FILE ...] [--eqnet2 DIR] [--cache DIR] --out PATH

<tune dir> holds ss_ridgecrest_2019_egf_v1/ and ss_hinet_2012_egf_v1/ with tune_phasenet.json (and tune_eqnet2.json
for EQNet2, in --eqnet2 or in <tune dir>). Each frozen configuration runs as it was tuned: a6 files with the
registered Ridgecrest terms (`ST-RETUNE/terms_ridgecrest_2019.json`, Hi-net without terms), a5 files without terms.
Detections can be read from --cache (<method>.pkl, a list in record order) instead of being recomputed.
Per method, with the score of `tune.objective` (30 false detections per hour):
- positive control (rule 40): the objective recomputed here must equal the frozen one within 1e-6 (rule 29: this
  also checks the cloud against the environment that tuned it); a method that does not reproduce is reported and
  left out of the table, never replaced by a value chosen afterwards;
- recall T and C per network at the joint operating point (the one the objective uses), with a stratified block
  bootstrap interval (`froc._resampler`, seed 20270104, 2000 draws);
- each network alone at its own operating point (objective, recall T, recall C);
- negative control: detections moved 150 s later must give recalls below 0.05.
"""
import argparse
import json
import os
import pathlib
import pickle
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
SETS = ("ss_ridgecrest_2019_egf_v1", "ss_hinet_2012_egf_v1")
TERMS = HERE.parent / "ST-RETUNE" / "terms_ridgecrest_2019.json"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tune")
    ap.add_argument("--frozen", action="append", required=True)
    ap.add_argument("--eqnet2", default=None)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    import warnings
    warnings.simplefilter("ignore", RuntimeWarning)
    import tune_cli
    from ttmt.associate import pipeline as PL, tune as TU
    from ttmt.atlas import froc as F
    from ttmt.atlas.schema import Detections

    out = {}
    for fpath in a.frozen:
        fz = json.load(open(fpath))
        m, cfg, a6 = fz["method"], dict(fz["params"]), "_a6" in os.path.basename(fpath)
        recs, rec_set = [], []
        for s in SETS:
            if m == "eqnet2":
                import eqnet2_stage1 as S1
                rs = S1.load_records([os.path.join(a.eqnet2 or a.tune, s, "tune_eqnet2.json")])
            else:
                rs = TU.load_manifest(os.path.join(a.tune, s, "tune_phasenet.json"), m)
                if a6 and "ridgecrest" in s:
                    for r in rs:
                        r.data["terms"] = tune_cli.load_terms(str(TERMS), r.data["frame"])
            recs += rs
            rec_set += [s] * len(rs)
        if TU.partition_hash(recs) != fz["partition"]:
            raise SystemExit(f"{m}: not the frozen partition")
        cache = os.path.join(a.cache, f"{m}.pkl") if a.cache else None
        if cache and os.path.exists(cache):
            dets = pickle.load(open(cache, "rb"))
        else:
            run = PL.runner(m) if m != "eqnet2" else __import__("ttmt.associate.eqnet2_assoc", fromlist=["x"]).runner()
            dets = [run(cfg, r) for r in recs]
            if cache:
                pickle.dump(dets, open(cache, "wb"))
        got = TU.objective(recs, dets)
        rep = abs(got[0] - fz["objective"])
        print(f"{m}: objective {got[0]:.6f}, frozen {fz['objective']:.6f}, |diff| {rep:.1e}", flush=True)
        key = os.path.basename(fpath).replace(".json", "")
        if rep > 1e-6:
            out[key] = {"reproduced": False, "objective_here": got[0], "frozen": fz["objective"]}
            continue
        shifted = [Detections(np.asarray(d.t) + 150.0, np.asarray(d.xyz), np.asarray(d.s)) for d in dets]
        hours = np.concatenate([r.block_hours for r in recs])
        strata = np.concatenate([np.full(len(r.block_hours), r.stratum) for r in recs])
        pool, off, ev_set = F.Pool(hours, strata), 0, []
        for i, r in enumerate(recs):
            n0 = len(pool.ev_cell)
            ev_block = np.array([r.block(t) for t in r.truth.t], int) + off
            F.score_record(pool, r.truth, r.k, r.subsets, r.centroid, ev_block, lambda t, r=r, o=off: r.block(t) + o,
                           {"m": dets[i], "neg": shifted[i]}, weights=r.weights)
            ev_set += [rec_set[i]] * (len(pool.ev_cell) - n0)
            off += len(r.block_hours)
        ev_set = np.array(ev_set)
        T = pool.ev_regime == "T"
        C = (pool.ev_regime == "C") | (pool.ev_regime == "iso")

        def per(name, mult=None):
            g = F.hits(pool, name, TU.BUDGET, mult)
            return [F.recall(pool, g, msk & (ev_set == s), mult) for s in SETS for msk in (T, C)]

        v0, neg = per("m"), per("neg")
        draw, rng = F._resampler(pool), np.random.default_rng(20270104)
        bs = np.array([per("m", draw(rng)) for _ in range(2000)])
        res = {"reproduced": True, "objective": got[0], "negative_control_ok": bool(max(neg) < 0.05)}
        j = 0
        for s in SETS:
            sub = [k for k in range(len(recs)) if rec_set[k] == s]
            own = TU.objective([recs[k] for k in sub], [dets[k] for k in sub])
            res[s] = {"n_T": int((T & (ev_set == s)).sum()), "n_C": int((C & (ev_set == s)).sum()),
                      "own_op": {"objective": own[0], "recall_T": own[1], "recall_C": own[2]}}
            for nm in ("recall_T_joint", "recall_C_joint"):
                res[s][nm] = [v0[j], float(np.nanquantile(bs[:, j], 0.025)), float(np.nanquantile(bs[:, j], 0.975))]
                j += 1
        out[key] = res
        print(json.dumps({key: res}, indent=1), flush=True)
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    sys.exit(main())
