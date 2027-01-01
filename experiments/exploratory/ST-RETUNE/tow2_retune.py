"""Exploratory retune of PyOcto and GaMMA with the corrected TOW2 S term (card `tow2_retune_card.md`, written before
any run; rule 44). Not a registered ledger: rows go to an exploratory file and no rule of ATLAS-0 reads them.

    python tow2_retune.py check                       # cloud: trial list and terms file, no trial
    python tow2_retune.py run <tune> --method phasenet+pyocto|phasenet+gamma [--ledger PATH]   # laptop, CPU, resumable
    python tow2_retune.py read [--ledger PATH]        # reading of the card
    python tow2_retune.py gainci <tune> --out PATH    # laptop: descriptive bootstrap interval of the best-of-60 gain

The 60 trials of each method are those of amendment 6 (`space.trials(method, 60)`, the same seeds and parameters as
`tuning_ledger_a6.csv`), on the same tuning partition, with `terms_ridgecrest_2019_tow2fix.json` on Ridgecrest (Hi-net
without terms, as registered). Same budget, same objective (`tune.objective`), so each trial pairs with its a6 row.
"""
import argparse
import dataclasses
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
FIX = HERE / "terms_ridgecrest_2019_tow2fix.json"
LEDGER = REPO / "results" / "tow2_retune" / "ledger_tow2fix.csv"
FROZEN = REPO / "experiments" / "exploratory" / "COMPARATORS" / "frozen"
METHODS = {"phasenet+pyocto": FROZEN / "phasenet+pyocto_a6.json", "phasenet+gamma": FROZEN / "phasenet+gamma_a6.json"}
SETS = ("ss_ridgecrest_2019_egf_v1", "ss_hinet_2012_egf_v1")
PARTITION = "b60d99b3d0bbbbfa"
GAIN = 0.01                                                 # amendment 6, item 5: the same yardstick


def _mods():
    sys.path.insert(0, str(REPO / "experiments" / "exploratory" / "COMPARATORS"))
    import tune_cli
    from ttmt.associate import ledger as L, pipeline as PL, space as SP, tune as TU
    return tune_cli, L, PL, SP, TU


def a6_rows(L, method):
    return {int(r["trial"]): r for r in L.read(L.LEDGER_A6) if r["method"] == method}


def cmd_check(a):
    tune_cli, L, PL, SP, TU = _mods()
    bad = []
    print(f"corrected terms file sha256 {L.sha256(FIX)}")
    for m in METHODS:
        rows = a6_rows(L, m)
        mism = [i for i, s, c in SP.trials(m, SP.N_TRIALS)
                if i not in rows or int(rows[i]["seed"]) != s or json.loads(rows[i]["params"]).keys() != c.keys()
                or any(not np.isclose(json.loads(rows[i]["params"])[k], v, rtol=1e-12)
                       if isinstance(v, float) else json.loads(rows[i]["params"])[k] != v for k, v in c.items())]
        print(f"{m}: a6 rows {len(rows)}, trials differing from space.trials {len(mism)}")
        if len(rows) != SP.N_TRIALS or mism:
            bad.append(m)
    print("check passed: nothing was run" if not bad else f"FAIL: {bad}")
    return 1 if bad else 0


def cmd_run(a):
    tune_cli, L, PL, SP, TU = _mods()
    m = a.method
    led = pathlib.Path(a.ledger).resolve()
    if led in {pathlib.Path(x).resolve() for x in (L.LEDGER, L.LEDGER_A3, L.LEDGER_A4, L.LEDGER_A5, L.LEDGER_A6)}:
        raise SystemExit(f"{led}: a registered ledger; this exploratory retune writes only to its own file")
    recs = []
    for s in SETS:
        path = str(pathlib.Path(a.tune) / s / "tune_phasenet.json")
        for r in TU.load_manifest(path, m):
            if "ridgecrest" in path:
                r.data["terms"] = tune_cli.load_terms(str(FIX), r.data["frame"])
            recs.append(r)
    if TU.partition_hash(recs) != PARTITION:
        raise SystemExit("not the registered tuning partition")
    TU.check_records(recs)
    runner, code = PL.runner(m), TU.code_version()
    # positive control (rule 40): the frozen a6 trial with the REGISTERED file reproduces its a6 row (|diff| <= 1e-6)
    reg = json.load(open(METHODS[m]))
    ctrl = []
    for r in recs:
        q = r
        if "terms" in r.data:
            q = dataclasses.replace(r, data={**r.data, "terms": tune_cli.load_terms(
                str(HERE / "terms_ridgecrest_2019.json"), r.data["frame"])})
        ctrl.append(q)
    got = TU.objective(ctrl, [runner(dict(reg["params"]), r) for r in ctrl])[0]
    print(f"{m}: control, frozen a6 trial {reg['trial']} with the registered file: {got:.6f} vs {reg['objective']:.6f}")
    if abs(got - reg["objective"]) > 1e-6:
        raise SystemExit("control fails: the registered number is not reproduced; nothing is run")
    have = L.done(m, a.ledger) if pathlib.Path(a.ledger).exists() else set()
    env = f"{a.env} terms:ridgecrest:{L.sha256(FIX)[:12]}".strip()
    for i, seed, cfg in SP.trials(m, SP.N_TRIALS):
        if i in have:
            continue
        t0 = time.time()
        row = dict(method=m, trial=i, seed=seed, params=L.params_json(cfg), code=code, env=env, partition=PARTITION)
        try:
            obj, rT, rC, nT, nC, hrs = TU.objective(recs, [runner(cfg, r) for r in recs])
            row.update(objective=obj, recall_T=rT, recall_C=rC, n_T=nT, n_C=nC, hours=hrs, status="ok")
        except Exception as e:                                     # noqa: BLE001
            row.update(objective=float("nan"), status="error", error=(type(e).__name__ + ": " + str(e))[:300])
        row.update(wall_s=round(time.time() - t0, 2), time_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        L.append(row, a.ledger)
        print(f"{m} trial {i}: {row['status']} objective {row.get('objective')} ({row['wall_s']} s)", flush=True)


def cmd_read(a):
    tune_cli, L, PL, SP, TU = _mods()
    out = {}
    for m, fz in METHODS.items():
        new = {int(r["trial"]): r for r in L.read(a.ledger) if r["method"] == m}
        if len(new) < SP.N_TRIALS:
            out[m] = {"trials": len(new), "reading": "not read (fewer than 60 trials)"}
            continue
        old = a6_rows(L, m)
        ok = [i for i in range(SP.N_TRIALS) if new[i]["status"] == "ok" and old[i]["status"] == "ok"]
        d = np.array([float(new[i]["objective"]) - float(old[i]["objective"]) for i in ok])
        best_i = max((i for i in new if new[i]["status"] == "ok"), key=lambda i: float(new[i]["objective"]))
        reg = json.load(open(fz))
        gain = float(new[best_i]["objective"]) - float(reg["objective"])
        out[m] = {"trials_ok": sum(r["status"] == "ok" for r in new.values()), "registered_best": reg["objective"],
                  "registered_trial": reg["trial"], "corrected_best": float(new[best_i]["objective"]),
                  "corrected_trial": best_i, "corrected_recall_T": float(new[best_i]["recall_T"]),
                  "corrected_recall_C": float(new[best_i]["recall_C"]), "gain_of_best": gain,
                  "paired_trials": len(d), "paired_up_down_equal": [int((d > 0).sum()), int((d < 0).sum()),
                                                                     int((d == 0).sum())],
                  "paired_median": float(np.median(d)), "paired_mean": float(np.mean(d)),
                  "reading": ("stronger rival with the corrected term" if gain >= GAIN else
                              "not stronger" if gain > -GAIN else "weaker with the corrected term")}
    stronger = [m for m, v in out.items() if v.get("reading", "").startswith("stronger")]
    out["proposal"] = (f"amendment: P1 compares against the corrected configuration of {stronger}; HARPA retuned "
                       "with the corrected file after its a6 run" if stronger else
                       "registered file stays; no HARPA retune")
    print(json.dumps(out, indent=1, sort_keys=True))
    if a.out:
        pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


def cmd_gainci(a):
    """Descriptive only (review of 6751de4): paired block-bootstrap interval of the best-of-60 gain, i.e. of the
    corrected best configuration (with the corrected file) minus the frozen a6 configuration (with the registered
    file), on the same records and the same resampling as `tow2_s_term.py rescore`. Conditional on the configuration
    chosen: it does not account for picking the best of 60. Positive control: each run must reproduce its ledger /
    frozen objective within 1e-6, else stop for that method. Negative control: the registered run against itself must
    give exactly 0 in every draw."""
    import warnings
    tune_cli, L, PL, SP, TU = _mods()
    from ttmt.atlas import froc as F
    warnings.simplefilter("ignore", RuntimeWarning)
    reg_terms = HERE / "terms_ridgecrest_2019.json"
    out = {}
    for m, fz_path in METHODS.items():
        fz = json.load(open(fz_path))
        new = {int(r["trial"]): r for r in L.read(a.ledger) if r["method"] == m and r["status"] == "ok"}
        bi = max(new, key=lambda i: float(new[i]["objective"]))
        arms = {"registered": (dict(fz["params"]), reg_terms, float(fz["objective"])),
                "corrected": (json.loads(new[bi]["params"]), FIX, float(new[bi]["objective"]))}
        runs, recs = {}, None
        for key, (cfg, tfile, want) in arms.items():
            rs = []
            for s in SETS:
                path = str(pathlib.Path(a.tune) / s / "tune_phasenet.json")
                for r in TU.load_manifest(path, m):
                    if "ridgecrest" in path:
                        r.data["terms"] = tune_cli.load_terms(str(tfile), r.data["frame"])
                    rs.append(r)
            if TU.partition_hash(rs) != PARTITION:
                raise SystemExit(f"{m}: not the tuning partition")
            runner = PL.runner(m)
            runs[key] = [runner(cfg, r) for r in rs]
            got = TU.objective(rs, runs[key])[0]
            print(f"{m} {key}: objective {got:.6f}, expected {want:.6f}", flush=True)
            if abs(got - want) > 1e-6:
                out[m] = {"reproduced": False, "arm": key, "got": got, "expected": want}
                break
            recs = rs
        if m in out:
            continue
        hours = np.concatenate([r.block_hours for r in recs])
        strata = np.concatenate([np.full(len(r.block_hours), r.stratum) for r in recs])
        pool, off = F.Pool(hours, strata), 0
        runs["self"] = runs["registered"]
        for i, r in enumerate(recs):
            ev_block = np.array([r.block(t) for t in r.truth.t], int) + off
            F.score_record(pool, r.truth, r.k, r.subsets, r.centroid, ev_block, lambda t, r=r, o=off: r.block(t) + o,
                           {k: runs[k][i] for k in runs}, weights=r.weights)
            off += len(r.block_hours)
        T = pool.ev_regime == "T"
        C = (pool.ev_regime == "C") | (pool.ev_regime == "iso")

        def stat(mult=None):
            v = {}
            for k in runs:
                g = F.hits(pool, k, TU.BUDGET, mult)
                v[k] = (F.recall(pool, g, T, mult) + F.recall(pool, g, C, mult)) / 2
            return v["corrected"] - v["registered"], v["self"] - v["registered"]

        d0, n0 = stat()
        draw, rng = F._resampler(pool), np.random.default_rng(20270101)
        bs = np.array([stat(draw(rng)) for _ in range(2000)])
        out[m] = {"reproduced": True, "corrected_trial": bi, "gain": float(d0),
                  "lo95": float(np.quantile(bs[:, 0], 0.025)), "hi95": float(np.quantile(bs[:, 0], 0.975)),
                  "negative_control_max_abs": float(max(abs(n0), np.abs(bs[:, 1]).max())),
                  "note": "descriptive; conditional on the chosen configuration (best of 60 not accounted for)"}
        print(json.dumps({m: out[m]}, indent=1), flush=True)
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check")
    r = sub.add_parser("run")
    r.add_argument("tune")
    r.add_argument("--method", required=True, choices=list(METHODS))
    r.add_argument("--ledger", default=str(LEDGER))
    r.add_argument("--env", default="")
    d = sub.add_parser("read")
    d.add_argument("--ledger", default=str(LEDGER))
    d.add_argument("--out", default=None)
    g = sub.add_parser("gainci")
    g.add_argument("tune")
    g.add_argument("--ledger", default=str(LEDGER))
    g.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return {"check": cmd_check, "run": cmd_run, "read": cmd_read, "gainci": cmd_gainci}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
