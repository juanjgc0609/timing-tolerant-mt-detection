"""Pilot P1 on the tuning partition (`experiments/exploratory/P1/card.md` and its amendments): P-1 smoke and P-2.

    python run_p1.py --run smoke --cells cells_registered.json --out C:/Users/juanj/ttmt/p1/smoke \
        --manifests <tune>/ss_ridgecrest_2019_egf_v1/tune_phasenet.json <tune>/ss_hinet_2012_egf_v1/tune_phasenet.json \
        --frozen ../COMPARATORS/frozen/phasenet+pyocto_a6.json ../COMPARATORS/frozen/phasenet+gamma_a6.json \
        --terms ridgecrest_2019=experiments/exploratory/ST-RETUNE/terms_ridgecrest_2019.json

Stages run in order and each is resumable (re-run the same command after a cut; the report is always made from
what is stored): comparators on the 50 records (for
control 1), arm D of every cell on the run's records (smoke: the 5 of the card; full: the 50), then the report
(out/report_<run>.json and a text summary). A stored result made with another key stops the run. The code must be a
clean checkout (no local change under src/) unless --allow-dirty, which marks the report as not valid for P1.
Needs TTMT_WORK_ROOT (the generator's sets) as for the comparators' tuning; the reader checks the waveforms with
--verify (default "content" when the installed SetReader supports it).
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]

from ttmt.runtime import pin_blas  # noqa: E402

pin_blas(strict=False)


def lower_priority():
    """run below normal priority (the laptop is shared): BELOW_NORMAL_PRIORITY_CLASS on Windows, nice +10 elsewhere.
    Returns what was set, for the log."""
    if os.name == "nt":
        import ctypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p              # a HANDLE, not an int
        k.GetPriorityClass.argtypes = [ctypes.c_void_p]
        k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        ok = k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)
        return "BelowNormal" if ok and k.GetPriorityClass(k.GetCurrentProcess()) == 0x4000 else "not set"
    return f"nice {os.nice(10)}"

from ttmt.associate import tune as TU  # noqa: E402
from ttmt.p1 import pilot as P  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, choices=("smoke", "full"))
    ap.add_argument("--cells", required=True)
    ap.add_argument("--manifests", nargs="+", required=True)
    ap.add_argument("--frozen", nargs="+", required=True)
    ap.add_argument("--not-eligible", nargs="*", default=[], help="frozen names reported but left out of 'best'")
    ap.add_argument("--terms", action="append", default=[], metavar="DATASET=FILE")
    ap.add_argument("--out", required=True)
    ap.add_argument("--verify", default="content")
    ap.add_argument("--weights", default="original")
    ap.add_argument("--n-boot", type=int, default=P.N_BOOT)
    ap.add_argument("--allow-dirty", action="store_true")
    ap.add_argument("--smoke-hinet", action="store_true",
                    help="smoke run: add the Hi-net path check record (descriptive; only if the card adds it)")
    ap.add_argument("--prob-manifest", help="registered picker-probability set (COMPARATORS/prob_manifest_laptop.json)")
    ap.add_argument("--eqnet2-manifest", action="append", default=[],
                    help="tune_eqnet2.json of each set (stored EQNet2 stage-1 scores); needed with an EQNet2 frozen file")
    ap.add_argument("--smoke-report", help="--run full: the P-1 report_smoke.json that passed (same code and inputs)")
    ap.add_argument("--low-priority", action="store_true", help="run below normal priority (shared laptop)")
    ap.add_argument("--no-prob-manifest", action="store_true", help="skip that check (report not valid for P1)")
    a = ap.parse_args(argv)
    prio = lower_priority() if a.low_priority else "normal"

    os.makedirs(a.out, exist_ok=True)
    logf = open(os.path.join(a.out, f"log_{a.run}.txt"), "a", encoding="utf-8")

    def log(msg):
        line = f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    code = TU.code_version()
    if code.endswith("+dirty") and not a.allow_dirty:
        sys.exit(f"code {code}: local changes under src/; commit them or pass --allow-dirty (report not valid for P1)")
    cells = P.load_cells(a.cells)
    terms = dict(t.split("=", 1) for t in a.terms)
    frozen_names = [os.path.splitext(os.path.basename(f))[0] for f in a.frozen]
    for f in a.frozen:
        fz = json.load(open(f))
        for part in fz.get("env", "").split():
            if part.startswith("terms:"):
                _t, key, pre = part.split(":")
                ds = next((d for d in terms if key in d), None)
                if ds is None or not P._sha(P.repo_path(terms[ds], str(REPO))).startswith(pre):
                    sys.exit(f"{f}: frozen with terms {key}:{pre}; --terms does not give that file")
    bad = set(a.not_eligible) - set(frozen_names)
    if bad:
        sys.exit(f"--not-eligible names not among --frozen: {sorted(bad)}")
    try:
        eligible = P.check_comparators(cells, a.frozen, a.not_eligible, str(REPO))
    except RuntimeError as e:
        sys.exit(str(e))
    if a.run == "full" and not a.smoke_report:
        sys.exit("--run full needs --smoke-report (the P-1 report that passed; card amendment 4)")

    all_records = P.load_records(a.manifests)
    part = TU.partition_hash([r for _a, _m, r in all_records])
    if part != P.PARTITION:
        sys.exit(f"partition {part} is not the card's {P.PARTITION}")
    if a.prob_manifest:
        n = P.check_prob_manifest(all_records, P.repo_path(a.prob_manifest, str(REPO)),
                                  tuple({a.weights} | {json.load(open(f))["params"].get("pk_weights", "original")
                                                       for f in a.frozen}))
        print(f"{n} probability files match {a.prob_manifest}")
    elif not a.no_prob_manifest:
        sys.exit("--prob-manifest is required (every method reads the one registered probability set)")
    smoke = P.select(all_records, P.smoke_names(all_records))
    records = smoke if a.run == "smoke" else all_records
    extra = [P.hinet_check_name(all_records)] if a.run == "smoke" and a.smoke_hinet else []
    read = cells.get("datasets_read")                  # optional: the endpoint is read on these datasets only
    if read:
        records = [r for r in records if r[0]["dataset"] in read]
        if not records:
            sys.exit(f"no records of {read} among the run's records")
    meta = {"run": a.run, "code": code, "cells": a.cells, "cells_sha256": cells["sha256"], "partition": part,
            "records": [r.name for _a, _m, r in records],
            "hinet_check": extra, "frozen": a.frozen, "eligible": eligible, "terms": terms,
            "verify": a.verify, "weights": a.weights, "allow_dirty": a.allow_dirty,
            "prob_manifest": a.prob_manifest, "prob_manifest_sha256": P._sha(P.repo_path(a.prob_manifest, str(REPO)))
            if a.prob_manifest else None,
            "frozen_sha256": {os.path.splitext(os.path.basename(f))[0]: P._sha(P.repo_path(f, str(REPO)))
                              for f in a.frozen}}
    if a.run == "full":
        try:
            meta["smoke_report_sha256"] = P.check_smoke_report(a.smoke_report, meta)
        except RuntimeError as e:
            sys.exit(str(e))
    json.dump(meta, open(os.path.join(a.out, f"run_{a.run}.json"), "w"), indent=1)
    log(f"P1 {a.run}: code {code}, cells {cells['sha256'][:12]}, {len(records)} records, partition {part}, priority {prio}")
    store = P.Store(a.out)

    eq_scores = P.load_eqnet2_scores(a.eqnet2_manifest) if a.eqnet2_manifest else None
    frozen, dets = P.run_comparators(a.frozen, all_records, terms, store, str(REPO), log=log,
                                     eqnet2_scores=eq_scores)
    from ttmt.synth import sets as SETS
    if a.verify not in ("sha256", "fingerprint") and not (a.verify == "content" and hasattr(SETS, "content_ref_path")):
        sys.exit(f"--verify {a.verify}: not supported by the installed SetReader (it would check nothing)")
    readers = {}

    def reader_of(sid):
        if sid not in readers:
            readers[sid] = SETS.SetReader(sid, "tune", verify=a.verify)
        return readers[sid]
    dets.update(P.run_arm(cells, records + P.select(all_records, extra), reader_of, store, str(REPO), code,
                          weights=a.weights, log=log))
    prec = P.of_datasets(records, sorted(P.primary(cells)["datasets"]))
    snr_rec = P.records_snr_rec(prec, reader_of)              # amendment 2 parts D-E: the endpoint's events
    sources = P.records_sources(prec, reader_of)              # amendment 4: the interval's unit
    rep = P.score(cells, all_records, records, dets, frozen, eligible, a.run == "smoke", smoke, n_boot=a.n_boot,
                  snr_rec=snr_rec, sources=sources)
    rep["run_meta"] = meta
    rep["timings"] = P.timings(store, list(frozen) + [c["name"] for c in cells["cells"]],
                               [r.name for _a, _m, r in all_records])
    if extra and rep.get("control1_passes"):
        ds = next(a["dataset"] for a, _m, r in all_records if r.name == extra[0])
        meths = list(frozen) + [c["name"] for c in cells["cells"] if ds in c["datasets"]]
        pool, _ = P.build_pool(P.of_datasets(records, rep["primary_datasets"]), {m: dets[m] for m in meths})
        thr = {m: P.threshold(pool, m) for m in meths}
        rep["hinet_check"] = {"record": extra[0], "note": "descriptive path check; no zone, no control; thresholds "
                              "set on the primary's smoke records",
                              "methods": P.describe_record(all_records, dets, meths, extra[0], thr)}
    rep["prob_sha256"] = P.same_probabilities(store, list(frozen) + [c["name"] for c in cells["cells"]],
                                              [r.name for _a, _m, r in all_records])
    out = os.path.join(a.out, f"report_{a.run}.json")
    json.dump(P._jsonable(rep), open(out, "w"), indent=1)
    log(f"report {out}")
    log(summary(rep))


def summary(rep):
    lines = [f"control 1: {'passes' if rep['control1_passes'] else 'FAILS'}"]
    for n, v in rep["control1"].items():
        lines.append(f"  {n}: {v['got']} vs frozen {v['frozen']}")
    if not rep["control1_passes"]:
        return "\n".join(lines + [rep["stop"]])
    lines.append(f"best comparator: {rep['best_comparator']} (eligible {rep['eligible_for_best']})")
    lines.append(f"primary {rep['primary']} on {rep['primary_datasets']} ({len(rep['primary_records'])} records)")
    for c, v in rep["cells"].items():
        t, cc = v["delta_T"], v["delta_C"]
        lines.append(f"  {c}{' (primary)' if c == rep['primary'] else ''}: dT {t['diff']:+.4f} [{t['lo']:+.4f}, "
                     f"{t['hi']:+.4f}] n_T {t['n']}, only arm {t['only_a']:.0f} / only comp {t['only_b']:.0f}; "
                     f"dC {cc['diff']:+.4f} [{cc['lo']:+.4f}, {cc['hi']:+.4f}] n_C {cc['n']}")
    for c, c4 in rep["control4"].items():
        lines.append(f"control 4 {c}: iso recall arm {c4['recall_iso_arm']:.4f} vs best {c4['recall_iso_best']:.4f} "
                     f"(n {c4['n_iso']}): {'passes' if c4['passes'] else 'FAILS'}")
    if "best_of_cells" in rep and "diff" in rep["best_of_cells"]:
        b = rep["best_of_cells"]
        lines.append(f"best of cells (descriptive): {b['best']} dT {b['diff']:+.4f} [{b['best_lo']:+.4f}, "
                     f"{b['best_hi']:+.4f}]; optimism {b['optimism']:+.4f}, "
                     f"dT - optimism {b['diff_minus_optimism']:+.4f}; "
                     f"interval of the maximum (biased up) [{b['max_lo']:+.4f}, {b['max_hi']:+.4f}]")
    c5 = rep["control5"]
    lines.append(f"control 5 (duplicator): p {c5['p']:.4g}: {'passes' if c5['passes'] else 'FAILS'}")
    lines.append(f"control 6 (descriptive): {rep['control6']}")
    lines.append(f"stage loss (primary, thr {rep['threshold_primary']:.4g}): {rep['loss_table_primary']}")
    lines.append(f"validity: {rep['validity']}")
    lines.append(f"reading: {rep['reading']}")
    return "\n".join(lines)


if __name__ == "__main__":
    sys.exit(main())
