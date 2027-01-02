"""EQNet2 signal check in the same context (ATLAS-0 card, proposal after amendment 7; draft, needs the owner's approval).

Per injected target e of the tune records: near_e = largest EQNet2 score whose origin estimate (peak time - tt, EQNet2's frame) is within
+-3 s of its origin on the record;
ref_e = the same on the counterfactual record without e's own injected signal (record - s_e). s_e is rebuilt by
re-running the set's injection (`tools/build_semisynth.py` inputs, anchored seed of the realisation) and capturing
each event's scaled waveform; the rebuild must reproduce the stored signal (wiring control).
Controls (rule 40), all with the same counterfactual:
  wiring    (i) sum of the rebuilt event waveforms = stored sig (max abs error / max abs sig <= 1e-5) and rebuilt origin
            times = stored truth; (ii) the record re-scored here = the stage-1 scores (max abs difference printed).
  positive  all injected signals on Gaussian noise at the block's robust sd (1.4826 MAD, seed 20261207): near and ref
            as above on that background (must pass).
  negative  near and ref read at the target's time shifted circularly by 150 s within the 300 s record (the shifted
            window holds neither s_e nor its absence; must not pass).
Targets within +-3 s of a catalogued event of the block are excluded from the rule and reported (count and the
statistic with them, descriptive). The counts of targets, of targets near the catalogue and of targets used are
printed per record before any score (also with --only-wiring, which scores nothing).
Rule (rule 36, three outcomes, fixed before the run): validity = bootstrap 2.5th percentile of the median of d > EPS
(EQNet2 responds to the injected signal; EPS = 1e-4, the float32 tolerance of wiring control (ii)); goal = median of
d >= GOAL (0.10). pass: validity and goal; near: validity without goal (the owner decides); fail: no validity.
Positive control must give pass; negative control must give fail. Descriptive: median of ref_e, headroom SMAX - ref_e
and relative effect d_e / (SMAX - ref_e) where the headroom is > 0.01 (SMAX = 0.96, largest score of an event alone in
the context control; a hypothesis, not part of the rule).
Usage: python eqnet2_same_context.py tune_eqnet2.json [...] --checkpoint PTH --eqnet-path DIR --scale ...
       [--only-wiring] [--records N] [--out JSON]
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NEAR_S, SHIFT_S, SEED, B = 3.0, 150.0, 20261207, 10000
EPS, GOAL, SMAX = 1e-4, 0.10, 0.96
REL_GOAL = 0.20     # the same demand as 0.10 on a gap of about 0.5 (card, item 3): a fifth of the headroom


def group_of(t_ev, te, group):
    """injected events removed for the counterfactual of a target at te: only that target (group False, attempts 1-3),
    or every injected event, target or not, whose origin is within +-NEAR_S of te (group True, attempt 4)."""
    t_ev = np.asarray(t_ev, float)
    if not group:
        return [int(np.argmin(np.abs(t_ev - te)))]
    return [int(g) for g in np.flatnonzero(np.abs(t_ev - te) <= NEAR_S)]


def outcome(lo, med):
    """rule 36: pass / near / fail (see the module docstring)."""
    return "fail" if not lo > EPS else ("pass" if med >= GOAL else "near")


def _mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _egf_kw():
    """EGF_KW of tools/build_semisynth.py, read from its source (importing it calls pin_blas after numpy)."""
    import ast
    tree = ast.parse((ROOT / "tools/build_semisynth.py").read_text())
    node = next(n for n in tree.body if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "EGF_KW")
    return ast.literal_eval(node.value)


def rebuild(set_id, ds, rd, lab):
    """(event waveforms list, origin times) of one realisation, by re-running the anchored injection."""
    from ttmt.synth import inject as INJ, realdata as RD
    from ttmt.atlas import seeds as SEEDS
    egf_kw = _egf_kw()
    key = (set_id,)
    if key not in rebuild.cache:
        rec = RD.load_record(ds)
        atoms, atom_ids = RD.template_candidates(rec)
        lib = RD.egf_library(rec, **egf_kw[ds])
        rebuild.cache[key] = (rec, [INJ.Source.from_egf(g, rec.fs) for g in lib], atoms, atom_ids)
    rec, src, atoms, atom_ids = rebuild.cache[key]
    r = next(x for x in rd.man["realisations"] if x["label"] == lab)
    a, b = r["block"]
    seed = SEEDS.realisation_rng(set_id, r["block_index"], r["r"])
    cap, orig = [], INJ.radiated_vectors

    def spy(w, *k, **kw):
        cap.append(np.array(w, copy=True))
        return orig(w, *k, **kw)
    INJ.radiated_vectors = spy
    try:
        sig, _n, truth = INJ.realise(rec, (a, b), src, seed, INJ.config(None), atoms, atom_ids, lab)
    finally:
        INJ.radiated_vectors = orig
    return cap, np.asarray(truth.t, float)[:len(cap)], sig


rebuild.cache = {}


def near_max(sc, t):
    """largest score whose origin estimate (sample time - tt) is within +-NEAR_S of t: EQNet2's own frame (the
    station-time reading of attempts 1-2 missed every station whose peak comes > 3 s after the origin; frame check)."""
    from ttmt.associate.eqnet2_assoc import near_origin_max
    return near_origin_max(sc, t, NEAR_S)


def boot(d, groups, rng):
    labs = sorted(set(groups))
    by = {l: [x for x, g in zip(d, groups) if g == l] for l in labs}
    bs = [np.median(np.concatenate([by[labs[i]] for i in rng.choice(len(labs), len(labs))])) for _ in range(B)]
    return float(np.median(d)), float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("manifests", nargs="+")
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--eqnet-path", required=True)
    ap.add_argument("--scale", action="append", default=[])
    ap.add_argument("--only-wiring", action="store_true")
    ap.add_argument("--records", type=int, default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--group", action="store_true", help="attempt 4: remove every injected event within +-NEAR_S")
    a = ap.parse_args(argv)
    from ttmt.synth.sets import SetReader
    from ttmt import datasets as DS
    scales = dict((k, float(v)) for k, v in (s.split("=") for s in a.scale))
    if not a.only_wiring:
        st1 = _mod("eqnet2_stage1", HERE / "eqnet2_stage1.py")
        sys.path.insert(0, a.eqnet_path)
        from ttmt.associate import eqnet2_assoc as EQ
        model, device = EQ.load_model(a.checkpoint, a.eqnet_path, None)
    rng_g = np.random.default_rng(SEED)
    res = []
    for path in a.manifests:
        man = json.load(open(path))
        ds = {r["dataset"] for r in man["records"]}.pop()
        rd = SetReader(man["set_id"], "tune", verify="fingerprint")
        root = Path(path).resolve().parent
        files = {r["label"]: r["eqnet2"] for r in man["records"]}
        labs = sorted(files)[:a.records]
        cat = [e["t"] for e in {"ridgecrest_2019": DS.RIDGECREST, "hinet_2012": DS.HINET}[ds].read_catalogue()]
        if not a.only_wiring:
            lld = st1.lonlat_depth(rd.man["xyz"], st1.dataset_centre(ds))
            order = [rd.man["stations"].index(c) for c in man["eqnet2"]["station_order"]]

            def score(x):
                # stage-1 cast order (eqnet2_stage1.py): float32 first, then the scale (float32 product)
                return EQ.annotate(model, device, (np.asarray(x, np.float32) * scales[ds])[order], lld[order], t0)
        rows = []
        for lab in labs:
            sig, noise = rd.arrays(lab)
            tr = rd.truth(lab)
            t0, fs = float(tr.t0), float(rd.man["fs"])
            dur = sig.shape[-1] / fs
            evs, t_ev, sig_re = rebuild(man["set_id"], ds, rd, lab)
            err = float(np.abs(np.sum(evs, axis=0) - sig).max() / np.abs(sig).max())
            dt_err = float(np.abs(t_ev - np.asarray(tr.t, float)[:len(evs)]).max()) if evs else 0.0
            print(f"{lab}: {len(evs)} injected events rebuilt, sum vs stored sig rel. max error {err:.2e}, "
                  f"origin times max |diff| {dt_err:.2e} s -> {'ok' if err <= 1e-5 and dt_err < 1e-9 else 'FAIL'}")
            if err > 1e-5 or dt_err >= 1e-9:
                raise SystemExit("wiring control fails: the rebuild does not reproduce the stored set")
            tt = np.asarray(tr.t, float)[:len(evs)]
            tg = [e for e in range(len(evs)) if tr.target[e]]
            n_cat = sum(any(abs(tt[e] - c) <= NEAR_S for c in cat) for e in tg)
            print(f"  targets {len(tg)}, within +-{NEAR_S:g} s of a catalogued event {n_cat}, used {len(tg) - n_cat}")
            if a.only_wiring:
                continue
            z = np.load(root / files[lab])
            rec_sc = score(sig + noise)
            dmax = float(np.abs(rec_sc["score"] - z["score"]).max())
            print(f"  re-scored record vs stage-1 scores: max |diff| {dmax:.2e}")
            if dmax > 1e-4:
                raise SystemExit("wiring control (ii) fails: re-scored record differs from stage 1")
            sd = 1.4826 * np.median(np.abs(noise - np.median(noise, -1, keepdims=True)), -1, keepdims=True)
            gauss = rng_g.standard_normal(noise.shape) * sd
            pos_sc = score(sig + gauss)
            for e in range(len(evs)):
                if not tr.target[e]:
                    continue
                te = float(t_ev[e])
                near_cat = any(abs(te - c) <= NEAR_S for c in cat)
                grp = group_of(t_ev, te, a.group) if a.group else [e]
                s_g = np.sum([evs[g] for g in grp], axis=0)
                ref_sc = score(sig - s_g + noise)
                posref = score(sig - s_g + gauss)
                ts = t0 + ((te - t0 + SHIFT_S) % dur)
                rows.append(dict(label=lab, event=e, t=te, near_catalogue=near_cat, group_size=len(grp),
                                 near=near_max(rec_sc, te), ref=near_max(ref_sc, te),
                                 pos_near=near_max(pos_sc, te),
                                 pos_ref=near_max(posref, te),
                                 neg_near=near_max(rec_sc, ts),
                                 neg_ref=near_max(ref_sc, ts)))
        if a.only_wiring:
            continue
        rng = np.random.default_rng(SEED)
        out = {"set_id": man["set_id"], "n_targets": len(rows),
               "n_near_catalogue": int(sum(r["near_catalogue"] for r in rows))}
        use = [r for r in rows if not r["near_catalogue"]]
        g = [r["label"] for r in use]
        out["n_used_per_record"] = {l: g.count(l) for l in sorted(set(r["label"] for r in rows))}
        for k, (n_, r_) in {"main": ("near", "ref"), "positive": ("pos_near", "pos_ref"),
                            "negative": ("neg_near", "neg_ref")}.items():
            d = np.array([r[n_] - r[r_] for r in use])
            out[k] = dict(zip(("median", "lo95", "hi95"), boot(d, g, rng)))
            out[k]["outcome"] = outcome(out[k]["lo95"], out[k]["median"])
        ok = out["positive"]["outcome"] == "pass" and out["negative"]["outcome"] == "fail"
        out["controls_ok"] = ok
        out["result"] = out["main"]["outcome"] if ok else "not read (a control fails)"
        ref = np.array([r["ref"] for r in use])
        dm = np.array([r["near"] - r["ref"] for r in use])
        head = SMAX - ref
        m = head > 0.01
        out["descriptive"] = {"median_ref": float(np.median(ref)), "median_headroom": float(np.median(head)),
                              "n_headroom_le_0.01": int((~m).sum()),
                              "median_relative_effect": float(np.median(dm[m] / head[m])) if m.any() else None}
        d_all = np.array([r["near"] - r["ref"] for r in rows])
        out["main_with_catalogue_descriptive"] = dict(zip(("median", "lo95", "hi95"),
                                                         boot(d_all, [r["label"] for r in rows], rng)))
        # rule 44 (attempt 4): the original demand and a relative measure with the same demand, separate stream so
        # every figure above is unchanged
        rng2 = np.random.default_rng(SEED + 1)
        out["original_rule"] = {k: ("pass" if out[k]["median"] >= GOAL and out[k]["lo95"] > 0 else "fail")
                                for k in ("main", "positive", "negative")}
        for k, (n_, r_) in {"main": ("near", "ref"), "positive": ("pos_near", "pos_ref"),
                            "negative": ("neg_near", "neg_ref")}.items():
            ref_k = np.array([r[r_] for r in use])
            dk = np.array([r[n_] - r[r_] for r in use])
            hk = SMAX - ref_k
            mk = hk >= GOAL                     # only targets where the absolute 0.10 is reachable (review of efab7a3)
            rel = dk[mk] / hk[mk]
            gk = [l for l, z in zip(g, mk) if z]
            med, lo, hi = boot(rel, gk, rng2) if rel.size else (float("nan"),) * 3
            pos = hk > 0
            out.setdefault("relative", {})[k] = dict(
                label="relative measure, not equivalent to 0.10", median=med, lo95=lo, hi95=hi, n=int(mk.sum()),
                n_headroom_below_goal=int((hk < GOAL).sum()),
                ratio_of_sums=float(dk[pos].sum() / hk[pos].sum()) if pos.any() else float("nan"),
                median_abs_d_of_targets_passing_r=float(np.median(dk[mk][rel >= REL_GOAL])) if (rel >= REL_GOAL).any()
                else float("nan"),
                outcome="pass" if med >= REL_GOAL and lo > EPS else "fail")
        out["rows"] = rows
        res.append(out)
        print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=1))
    if a.out and res:
        Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
