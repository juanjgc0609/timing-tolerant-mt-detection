"""Runner of pilot P1 on the tuning partition (`experiments/exploratory/P1/card.md`, with its amendments): the loop
over the records, the frozen comparators, the scoring, the card's controls, the stage-loss table of arm D and the
data-use ledger row.

Nothing here chooses a parameter. What runs is read from a cells file (JSON, committed before the run, see
``load_cells``): every arm-D cell, its per-dataset ``ArmDConfig`` overrides and station terms, and exactly one primary
cell. Only the fields in ``OVERRIDABLE`` may be overridden (the card freezes every other value of ``ArmDConfig``).

Stages (each resumable: a finished (method, record) is stored once under ``out/dets/`` with its key, and a stored
result whose key differs from the current one stops the run instead of being reused or overwritten):

- ``arm``: arm D of every cell on every record (``ttmt.p1.arm_d.run_tuning_record``).
- ``comparators``: every frozen comparator re-run through ``ttmt.associate.pipeline.runner`` with its frozen
  parameters and the amendment-6 station terms (control 1 compares these with the frozen numbers).
- ``score``: one pool with every method (``ttmt.atlas.froc``, the module of the registered scoring, rule 27), the
  operating point at 30 false detections per hour, the endpoint and the controls.

Scoring and definitions come only from ``ttmt.atlas.froc``, ``ttmt.associate.tune`` and ``ttmt.stats``.
"""
import hashlib
import json
import os
import time

import numpy as np

from ..atlas import froc as F
from ..atlas.schema import Detections
from ..associate import tune as TU

PARTITION = "b60d99b3d0bbbbfa"                  # ATLAS-0 amendment 1 item 4 (card, "Data")
BOOT_SEED, N_BOOT = 20261206, 10000             # card, "Endpoint and reading"
NI_MARGIN = 0.05                                # card, validity conditions (Δ_C ≥ −0.05 on the point estimate)
CONTROL4_MARGIN = 0.05                          # card, control 4
OVERRIDABLE = ("operator", "gcal_file", "matched_fc", "lag_ps", "lag_fc")
SOURCE_INTERVAL_DECIDES = False                 # amendment 4 item 3: True only after the owner approves CR2 + IK
EVENT_FREE_S = 10.0                             # control 6: a detection this far (s) from every catalogued origin
LEDGER_ROW = ("| P1 | tuning partition b60d99b3 (50 records) | first end-to-end read by arm D; the partition's EGF "
              "sources already chose arm D's operator family and filter (RAY1D, GCAL select, select2, pulse "
              "exploration; card, corrections before P-1, A4); comparators re-run frozen | development number, not "
              "a claim | `experiments/exploratory/P1/card.md` |")


# ------------------------------------------------------------------------------------------------------- cells
def load_cells(path):
    """the cells file: {"cells": [{"name", "primary": bool, "datasets": {dataset: {"overrides": {...}, "terms":
    path | null}}}], "contrasts": [[cell a, cell b], ...] optional, "datasets_read": optional list (only these
    datasets' records are run and read; control 1 always on all records), ...}. A cell runs on the records of the
    datasets it declares; the primary's endpoint is read on the primary's datasets; every cell covers them.
    Exactly one primary; names unique; only OVERRIDABLE fields
    overridden. Paths inside are
    relative to the repository root (the file's parents until a .git) or absolute."""
    raw = open(path, "rb").read()
    d = json.loads(raw)
    cells = d.get("cells")
    if not cells:
        raise ValueError(f"{path}: no cells")
    read = d.get("datasets_read")
    if read is not None and (not isinstance(read, list) or not read):
        raise ValueError(f"{path}: datasets_read must be a non-empty list")
    names = [c["name"] for c in cells]
    if len(set(names)) != len(names):
        raise ValueError(f"{path}: repeated cell names")
    if sum(bool(c.get("primary")) for c in cells) != 1:
        raise ValueError(f"{path}: exactly one cell must be primary")
    for c in cells:
        if not c.get("datasets"):
            raise ValueError(f"cell {c['name']}: no datasets")
        for ds, spec in c["datasets"].items():
            bad = set(spec.get("overrides", {})) - set(OVERRIDABLE)
            if bad:
                raise ValueError(f"cell {c['name']} / {ds}: frozen ArmDConfig fields overridden: {sorted(bad)}")
            if set(spec) - {"overrides", "terms"}:
                raise ValueError(f"cell {c['name']} / {ds}: unknown keys {sorted(set(spec) - {'overrides', 'terms'})}")
    pds = set(primary(d)["datasets"])
    for c in cells:
        if not pds <= set(c["datasets"]):
            raise ValueError(f"cell {c['name']} does not cover the primary's datasets {sorted(pds)}")
    for a, b in d.get("contrasts", []):
        if a not in names or b not in names:
            raise ValueError(f"{path}: contrast {a} - {b} names an unknown cell")
    comp = d.get("comparators")
    if comp is not None and (not isinstance(comp.get("files"), dict) or not comp["files"]
                             or any(set(v) != {"path", "sha256"} for v in comp["files"].values())):
        raise ValueError(f"{path}: comparators must be {{'files': {{name: {{'path', 'sha256'}}}}}}")
    d["sha256"] = hashlib.sha256(raw).hexdigest()
    d["path"] = str(path)
    return d


def check_comparators(cells, frozen_paths, not_eligible, root):
    """card amendment 3: when the cells file fixes the comparators, the run gets exactly those files with those
    sha256 and every one is eligible for "best". Returns the eligible names; stops otherwise."""
    comp = cells.get("comparators")
    names = [os.path.splitext(os.path.basename(f))[0] for f in frozen_paths]
    if comp is None:
        return [n for n in names if n not in not_eligible]
    if not_eligible:
        raise RuntimeError("the cells file fixes the comparators (amendment 3): --not-eligible is not allowed")
    want = comp["files"]
    if sorted(names) != sorted(want):
        raise RuntimeError(f"comparators {sorted(names)} are not the registered {sorted(want)}")
    for f, n in zip(frozen_paths, names):
        got = _sha(repo_path(f, root))
        if got != want[n]["sha256"]:
            raise RuntimeError(f"{n}: sha256 {got[:12]} is not the registered {want[n]['sha256'][:12]}")
    return sorted(names)


def check_smoke_report(path, meta):
    """card, Procedure: P-2 runs only on a P-1 report that passed (controls 1, 4 and 5 of the primary) with the same
    code, cells, partition, comparators and probability set. Returns the smoke report's sha256; stops otherwise."""
    rep = json.load(open(path))
    sm = rep.get("run_meta", {})
    if sm.get("run") != "smoke":
        raise RuntimeError(f"{path} is not a smoke report")
    if not rep.get("control1_passes") or not rep.get("smoke_passes"):
        raise RuntimeError(f"{path}: the smoke run did not pass (control 1, or control 4 / 5 of the primary); "
                           "P-2 does not run (card amendment 4)")
    for k in ("code", "cells_sha256", "partition", "frozen_sha256", "prob_manifest_sha256"):
        if sm.get(k) != meta.get(k):
            raise RuntimeError(f"{path}: {k} {sm.get(k)} differs from this run's {meta.get(k)}")
    return _sha(path)


def frozen_kmax():
    """kmax of arm D: an ArmDConfig field the cells cannot override, so the merged default is every cell's value."""
    from .arm_d import ArmDConfig
    return int(ArmDConfig().kmax)


def primary(cells):
    return next(c for c in cells["cells"] if c.get("primary"))


def repo_path(p, root):
    return p if os.path.isabs(p) else os.path.join(root, p)


def subset_terms(path, codes):
    """(k, 2) onset station terms of the file (codes + terms_P_S_s, as ST-RETUNE writes it) for the stations codes,
    in that order; a missing station stops."""
    d = json.load(open(path))
    have = [str(c) for c in d["codes"]]
    miss = [c for c in codes if c not in have]
    if miss:
        raise ValueError(f"{path}: stations {miss} have no terms")
    T = np.asarray(d["terms_P_S_s"], float)
    return T[[have.index(c) for c in codes]]


def subset_gcal(path, codes, out_dir):
    """a calibration file (``ttmt.p1.arm_d.load_gcal`` format) restricted to the stations codes, in that order: rows
    of c4 (order P block then S block, 3 components per station) and delays taken, nothing renormalised (the span of
    the operator is unchanged by one overall scale); ``excluded`` and ``delay_exempt`` keep only the kept stations.
    Written once to out_dir/<parent sha 12>_<codes>.json with ``parent_sha256``; returns its path."""
    raw = open(path, "rb").read()
    d = json.loads(raw)
    st = [str(s) for s in d["stations"]]
    miss = [c for c in codes if c not in st]
    if miss:
        raise ValueError(f"{path}: stations {miss} are not in the calibration file")
    ns, idx = len(st), [st.index(c) for c in codes]
    c4 = np.asarray(d["c4"], float).reshape(2, ns, 3)[:, idx, :].reshape(-1)
    out = dict(d)
    out.update(c4=c4.tolist(), delays=np.asarray(d["delays"], float)[idx].tolist(), stations=list(codes),
               parent_sha256=hashlib.sha256(raw).hexdigest(), parent_path=str(path))
    for key in ("excluded", "delay_exempt"):
        if key in d:
            out[key] = [x for x in d[key] if str(x[0]) in codes]
    os.makedirs(out_dir, exist_ok=True)
    p = os.path.join(out_dir, f"{out['parent_sha256'][:12]}_{'-'.join(codes)}.json")
    body = json.dumps(out, indent=1, sort_keys=True).encode()
    if os.path.exists(p):
        if open(p, "rb").read() != body:
            raise ValueError(f"{p} exists with other content")
    else:
        _atomic_write(p, body)
    return p


def cell_setup(cell, rec, root, derived_dir):
    """(ArmDConfig, terms (k, 2) or None, key) of a cell on one record (raw manifest entry)."""
    from .arm_d import ArmDConfig
    ds = rec["dataset"]
    if ds not in cell["datasets"]:
        raise ValueError(f"cell {cell['name']} declares no configuration for dataset {ds!r} (record {rec['name']})")
    spec = cell["datasets"][ds]
    ov = dict(spec.get("overrides", {}))
    sub = record_subset(rec)
    codes = [rec["stations"]["code"][i] for i in sub]
    key = {"cell": cell["name"], "dataset": ds, "overrides": dict(ov), "codes": codes}
    if ov.get("gcal_file"):
        src = repo_path(ov["gcal_file"], root)
        key["gcal_sha256"] = _sha(src)
        # the arm cuts the file to the record's stations itself when its load_gcal takes codes (p1/operador-senal
        # 6f7761a, run_tuning_record passes them); otherwise the runner writes the cut file (subset_gcal)
        ov["gcal_file"] = src if _arm_cuts_gcal() else subset_gcal(src, codes, derived_dir)
    if "lag_ps" in ov:
        ov["lag_ps"] = tuple(ov["lag_ps"])
    terms = None
    if spec.get("terms"):
        tp = repo_path(spec["terms"], root)
        terms = subset_terms(tp, codes)
        key["terms_sha256"] = _sha(tp)
    return ArmDConfig(**ov), terms, key


def _arm_cuts_gcal():
    import inspect

    from . import arm_d
    f = getattr(arm_d, "load_gcal", None)
    return f is not None and "codes" in inspect.signature(f).parameters


def record_subset(rec):
    subs = {tuple(s) for s in rec["subsets"] if s is not None}
    if len(subs) != 1:
        raise ValueError(f"record {rec['name']}: {len(subs)} station subsets; arm D needs one per record")
    return list(next(iter(subs)))


# ------------------------------------------------------------------------------------------------------ records
def load_records(manifests, method="arm_d"):
    """[(raw manifest entry, manifest dir, TuningRecord)] of every manifest, in file order."""
    out = []
    for m in manifests:
        raw = json.load(open(m))["records"]
        recs = TU.load_manifest(m, method)
        if [r["name"] for r in raw] != [r.name for r in recs]:
            raise ValueError(f"{m}: record order differs between the manifest and load_manifest")
        out += [(a, os.path.dirname(os.path.abspath(m)), b) for a, b in zip(raw, recs)]
    names = [r[2].name for r in out]
    if len(set(names)) != len(names):
        raise ValueError("repeated record names across the manifests")
    return out


def smoke_names(records, n=5, k=8):
    """card, Procedure step 3: the first five records with k = 8 in run_name order."""
    names = sorted(r[2].name for r in records if int(r[2].k) == k)
    if len(names) < n:
        raise ValueError(f"only {len(names)} records with k = {k}")
    return names[:n]


def hinet_check_name(records, dataset="hinet_2012"):
    """the Hi-net record added to the smoke run as a descriptive path check (proposed with amendment 2, review of
    3d6abd6): the first in run_name order among the records of the largest k of that dataset (7 stations -> k = 6)."""
    rs = [r[2] for r in records if r[0]["dataset"] == dataset]
    if not rs:
        raise ValueError(f"no {dataset} records")
    kmax = max(int(r.k) for r in rs)
    return sorted(r.name for r in rs if int(r.k) == kmax)[0]


def describe_record(records, dets, methods, name, thr_of, kmax=None):
    """descriptive reading of one record (the Hi-net path check): per method its detections, the targets it hits at
    the operating point thr_of[method] (set on the run's records, not on this one), and for arm cells the control-7
    count. Reads no zone and enters no control."""
    rec = select(records, [name])
    kmax = frozen_kmax() if kmax is None else kmax
    out = {}
    for m in methods:
        d = dets[m][name]
        pool, _ = build_pool(rec, {m: {name: d}})
        s, lab, _b = pool.runs[m]
        got = np.zeros(len(pool.ev_cell), bool)
        sel = (s >= thr_of[m]) & (lab >= 0)
        got[lab[sel]] = True
        mk = masks(pool)
        out[m] = {"detections": len(d), "threshold": thr_of[m],
                  **{f"hits_{k}": int((got & v).sum()) for k, v in mk.items()},
                  **{f"n_{k}": int(v.sum()) for k, v in mk.items()}}
        if "window_scores" in d.meta:
            out[m]["control7"] = control7({m: {name: d}}, m, thr_of[m], kmax)[name]
    return out


def select(records, names):
    have = {r[2].name: r for r in records}
    miss = [x for x in names if x not in have]
    if miss:
        raise ValueError(f"records not in the manifests: {miss}")
    return [have[x] for x in names]


# -------------------------------------------------------------------------------------------------------- store
def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _atomic_write(path, body):
    tmp = f"{path}.tmp{os.getpid()}"
    with open(tmp, "wb") as fh:
        fh.write(body)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


class Store:
    """one file per (method, record): out/dets/<method>/<record>.npz (t, xyz, s) plus .json (key and meta). A
    stored result is reused only when its key equals the current one; another key stops the run (never overwritten
    silently). Writes are atomic, so a cut leaves either nothing or a complete file."""

    def __init__(self, out):
        self.root = os.path.join(out, "dets")

    def _paths(self, method, name):
        d = os.path.join(self.root, method.replace("/", "_").replace(":", "_"))
        return os.path.join(d, name + ".npz"), os.path.join(d, name + ".json")

    def get(self, method, name, key):
        pz, pj = self._paths(method, name)
        if not (os.path.exists(pz) and os.path.exists(pj)):
            return None
        side = json.load(open(pj))
        if side["key"] != _jsonable(key):
            raise RuntimeError(f"stored {method}/{name} has another key:\n stored {side['key']}\n now    "
                               f"{_jsonable(key)}\nmove {os.path.dirname(pz)} away to recompute")
        z = np.load(pz, allow_pickle=False)
        return Detections(z["t"], z["xyz"], z["s"], side["meta"])

    def put(self, method, name, key, det, wall_s):
        pz, pj = self._paths(method, name)
        os.makedirs(os.path.dirname(pz), exist_ok=True)
        import io
        buf = io.BytesIO()
        np.savez(buf, t=np.asarray(det.t, float), xyz=np.asarray(det.xyz, float), s=np.asarray(det.s, float))
        _atomic_write(pz, buf.getvalue())
        side = {"key": _jsonable(key), "meta": _jsonable(det.meta), "wall_s": round(float(wall_s), 2),
                "time_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        _atomic_write(pj, json.dumps(side, indent=1, sort_keys=True).encode())


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return v if np.isfinite(v) else str(v)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


# ---------------------------------------------------------------------------------------------------- arm D run
def run_arm(cells, records, reader_of, store, root, code, weights="original", log=print, run_record=None):
    """arm D of every cell on every record (resumable); returns {cell: {record: Detections}} as stored (the score reads
    exactly what is on disk). reader_of(set_id) -> SetReader of the "tune" partition.
    run_record: injectable ``run_tuning_record`` (tests). Records of one (cell, set, k, dataset) share one ArmD."""
    from .arm_d import run_tuning_record
    run_record = run_record or run_tuning_record
    derived = os.path.join(store.root, "..", "derived")
    dets = {}
    for cell in cells["cells"]:
        arms, got = {}, dets.setdefault(cell["name"], {})
        for raw, mdir, rec in records:
            if raw["dataset"] not in cell["datasets"]:
                continue
            cfg, terms, key = cell_setup(cell, raw, root, derived)
            key.update(method="arm_d", code=code, weights=weights, record=rec.name, cells_sha256=cells["sha256"],
                       prob_sha256=_sha(os.path.join(mdir, raw["prob"][weights])))
            have = store.get(cell["name"], rec.name, key)
            if have is not None:
                got[rec.name] = have
                continue
            t0 = time.time()
            ak = (raw["set_id"], tuple(key["codes"]), json.dumps(_jsonable(key["overrides"]), sort_keys=True))
            det, arms[ak] = run_record(raw, mdir, reader_of(raw["set_id"]), weights=weights, terms=terms, cfg=cfg,
                                       arm=arms.get(ak))
            store.put(cell["name"], rec.name, key, det, time.time() - t0)
            got[rec.name] = store.get(cell["name"], rec.name, key)
            log(f"{cell['name']} {rec.name}: {len(det)} detections ({time.time() - t0:.1f} s)")
    return dets


# ------------------------------------------------------------------------------------------------- comparators
WAVEFORM_METHODS = ("eqnet2",)   # read stored stage-1 scores, not picker probabilities; no station terms (a5)


def load_eqnet2_scores(manifest_paths):
    """{record name: stage-1 score file} from the tune_eqnet2.json manifests (COMPARATORS/eqnet2_stage1.py scores)."""
    out = {}
    for m in manifest_paths:
        root = os.path.dirname(os.path.abspath(m))
        for r in json.load(open(m))["records"]:
            if r["name"] in out:
                raise RuntimeError(f"record {r['name']} in two EQNet2 manifests")
            out[r["name"]] = os.path.join(root, r["eqnet2"])
    return out


def _default_runner(method):
    if method in WAVEFORM_METHODS:
        from ..associate import eqnet2_assoc as EQ
        return EQ.runner()
    from ..associate import pipeline as PL
    return PL.runner(method)


def run_comparators(frozen_paths, records, terms_by_dataset, store, root, log=print, runner_of=None,
                    eqnet2_scores=None):
    """every frozen comparator on every record with its frozen parameters (resumable). terms_by_dataset: dataset ->
    terms path (amendment 6) or None; not applied to EQNet2, which takes no picks (registered a5). eqnet2_scores:
    {record: stored stage-1 score file}, needed when an EQNet2 file is given; its sha256 enters the key in place of
    the picker probabilities. Returns ({name: frozen dict}, {name: {record: Detections}}). Each record is run, as
    tune.run does (the k subset enters only the scoring)."""
    runner_of = runner_of or _default_runner
    out, dets = {}, {}
    for fp in frozen_paths:
        fz = json.load(open(fp))
        method = fz["method"]
        name = os.path.splitext(os.path.basename(fp))[0]
        run, got = runner_of(method), dets.setdefault(name, {})
        wave = method in WAVEFORM_METHODS
        for raw, _mdir, rec in records:
            tp = None if wave else terms_by_dataset.get(raw["dataset"])
            key = {"method": method, "frozen": name, "frozen_sha256": _sha(fp), "record": rec.name,
                   "terms_sha256": _sha(repo_path(tp, root)) if tp else None}
            if wave:
                sp = (eqnet2_scores or {}).get(rec.name)
                if sp is None:
                    raise RuntimeError(f"{name}: no stored EQNet2 stage-1 scores for {rec.name}")
                key["stage1_sha256"] = _sha(sp)
            else:
                key["prob_sha256"] = _sha(rec.data["prob"](fz["params"].get("pk_weights")))
            have = store.get(name, rec.name, key)
            if have is not None:
                got[rec.name] = have
                continue
            r = rec
            if wave:
                r.data["eqnet2"] = sp
            elif tp:
                r.data["terms"] = subset_terms(repo_path(tp, root), list(rec.data["frame"].codes))
            t0 = time.time()
            det = run(dict(fz["params"]), r)
            store.put(name, rec.name, key, det, time.time() - t0)
            got[rec.name] = store.get(name, rec.name, key)
            log(f"{name} {rec.name}: {len(det)} detections ({time.time() - t0:.1f} s)")
        out[name] = fz
    return out, dets


def same_probabilities(store, methods, names):
    """rule 26/29: every method read the same stored picker probabilities of each record (same sha256, from the
    stored keys). Returns {record: sha256}; stops when two methods read different files for one record."""
    out = {}
    for m in methods:
        for n in names:
            pj = store._paths(m, n)[1]
            if not os.path.exists(pj):
                continue
            sha = json.load(open(pj))["key"].get("prob_sha256")
            if sha is None:          # EQNet2 reads stage-1 scores (stage1_sha256 in its key)
                continue
            if out.setdefault(n, sha) != sha:
                raise RuntimeError(f"{m} read other picker probabilities for {n}: {sha} vs {out[n]}")
    return out


def check_prob_manifest(records, manifest_path, weights=("original",)):
    """every picker-probability file the records point to (for the given weights) has the sha256 and size of the
    registered set (COMPARATORS/prob_manifest.py: files "<set dir>/<file>" -> {sha256, bytes}). Returns the number of
    files checked; stops on a missing or different file."""
    man = json.load(open(manifest_path))["files"]
    seen = set()
    for raw, mdir, _r in records:
        for w in weights:
            name = raw["prob"][w]
            key = f"{os.path.basename(os.path.normpath(mdir))}/{name}"
            if key in seen:
                continue
            seen.add(key)
            if key not in man:
                raise RuntimeError(f"{key} is not in the registered probability manifest {manifest_path}")
            p = os.path.join(mdir, name)
            if os.path.getsize(p) != man[key]["bytes"] or _sha(p) != man[key]["sha256"]:
                raise RuntimeError(f"{key} differs from the registered probability manifest {manifest_path}")
    return len(seen)


# ------------------------------------------------------------------------------------------------------ scoring
def build_pool(records, dets, duplicator_of=None):
    """one pool with every method: dets[method][record name] -> Detections (the same scoring as tune.objective,
    which builds one pool per method over the same events). duplicator_of: the comparator whose duplicator is
    added as "dup:<name>" (control 5)."""
    hours = np.concatenate([r.block_hours for _a, _m, r in records])
    strata = np.concatenate([np.full(len(r.block_hours), r.stratum) for _a, _m, r in records])
    pool = F.Pool(hours, strata)
    off, index = 0, []
    for _a, _m, r in records:
        ev_block = np.array([r.block(t) for t in r.truth.t], int) + off
        runs = {m: d[r.name] for m, d in dets.items()}
        F.score_record(pool, r.truth, r.k, r.subsets, r.centroid, ev_block, lambda t, r=r, o=off: r.block(t) + o,
                       runs, duplicator_of=duplicator_of, weights=r.weights)
        index += [(r.name, e) for e in range(r.truth.n_events)]
        off += len(r.block_hours)
    return pool, index


def masks(pool):
    T = pool.ev_regime == "T"
    Cm = (pool.ev_regime == "C") | (pool.ev_regime == "iso")
    return {"T": T, "C": Cm, "iso": pool.ev_regime == "iso"}


def recalls(pool, method, budget=TU.BUDGET, mk=None):
    got = F.hits(pool, method, budget)
    mk = masks(pool) if mk is None else mk
    rT, rC = F.recall(pool, got, mk["T"]), F.recall(pool, got, mk["C"])
    return dict(objective=(rT + rC) / 2, recall_T=rT, recall_C=rC,
                recall_iso=F.recall(pool, got, mk["iso"]) if mk["iso"].any() else float("nan"),
                n_T=int(mk["T"].sum()), n_C=int(mk["C"].sum()), n_iso=int(mk["iso"].sum()))


def threshold(pool, method, budget=TU.BUDGET):
    s, lab, _ = pool.runs[method]
    return F.operating_point(s, lab, np.ones(len(s)), float(pool.block_hours.sum()), budget)


def control1(records, dets, frozen):
    """card control 1: each frozen comparator re-run reproduces its frozen objective, recall_T and recall_C (the
    frozen files store 6 decimals: equality at that rounding), through tune.objective itself."""
    rows = {}
    for name, fz in frozen.items():
        recs = [r for _a, _m, r in records]
        obj, rT, rC, nT, nC, _h = TU.objective(recs, [dets[name][r.name] for r in recs])
        got = {"objective": round(obj, 6), "recall_T": round(rT, 6), "recall_C": round(rC, 6)}
        want = {k: round(float(fz[k]), 6) for k in got}
        rows[name] = dict(got=got, frozen=want, n_T=nT, n_C=nC, passes=got == want)
    return rows


def best_comparator(rec_rows, eligible, objective=None):
    """P1 amendment 3: the highest recall in T among the eligible comparators, at the operating point of the
    primary's records; ties go to the higher tuning objective (objective: {name: frozen objective}), then to the
    first in name order."""
    el, obj = sorted(eligible), objective or {}
    return max(el, key=lambda m: (rec_rows[m]["recall_T"], obj.get(m, float("-inf")), -el.index(m)))


def zone(dT, lo):
    """card reading table (four zones of ADR-0013 item 2) on the primary cell."""
    if dT >= 0.05:
        return "target met (>= 0.05)"
    if dT > 0.02:
        return "director's minimum met, target not met (0.02 < dT < 0.05)"
    if dT > 0 and lo > 0:
        return "real effect below the minimum (0 < dT <= 0.02, interval excludes 0)"
    return "clear failure of this pilot (stage-loss table before any decision)"


def loss_table(pool, index, records, dets, method, budget=TU.BUDGET):
    """stage of every missed target of method (P-3): proposal (no detection within LOC+T, cost <= 1), resolution (a
    detection within LOC+T but labelled to another event or neutral), budget (a detection labelled to this target
    below the operating point). Counts per regime."""
    from .. import stats as S
    thr = threshold(pool, method, budget)
    got = F.hits(pool, method, budget)
    by = {r.name: r for _a, _m, r in records}
    stage = np.array(["hit"] * len(index), object)
    for j, (name, e) in enumerate(index):
        if got[j] or pool.ev_regime[j] == "":
            continue
        r, d = by[name], dets[method][name]
        if len(d) == 0:
            stage[j] = "proposal"
            continue
        c = S.cost_matrix(d.xyz[:, :2], d.t, r.truth.xyz[:, :2], r.truth.t)
        if not (c[:, e] <= 1.0 + 1e-12).any():
            stage[j] = "proposal"
            continue
        lab = F.label(d, r.truth, np.ones(r.truth.n_events, bool))
        stage[j] = "budget" if ((lab == e) & (d.s < thr)).any() else "resolution"
    out = {}
    for k, mk in masks(pool).items():
        out[k] = {s: int((stage[mk] == s).sum()) for s in ("hit", "proposal", "resolution", "budget")}
    return out, thr


def control4(records, dets, arm, best, budget=TU.BUDGET):
    """card control 4 on the given (smoke) records: recall on the isolated targets of arm D >= the best comparator's
    minus 0.05, each with its operating point on these records."""
    pool, _ = build_pool(records, {m: dets[m] for m in (arm, best)})
    a, b = recalls(pool, arm, budget), recalls(pool, best, budget)
    return dict(arm=arm, best=best, recall_iso_arm=a["recall_iso"], recall_iso_best=b["recall_iso"], n_iso=a["n_iso"],
                passes=bool(np.isfinite(a["recall_iso"]) and np.isfinite(b["recall_iso"])
                            and a["recall_iso"] >= b["recall_iso"] - CONTROL4_MARGIN))


def control5(records, dets, arm, best, budget=TU.BUDGET):
    """card control 5: the duplicator of the best comparator must not beat it in T at 0.025 (froc.gate's control)."""
    pool, _ = build_pool(records, {m: dets[m] for m in (arm, best)}, duplicator_of=best)
    g = F.gate(pool, arm, [best], budget, duplicator_of=(best, "dup:" + best))
    return dict(g["control"], passes=not g["control"]["broken"])


def control6(pool, records, dets, methods, budget=TU.BUDGET):
    """card control 6 (descriptive): detections at or above each method's operating point that lie more than
    EVENT_FREE_S from every catalogued origin of their record."""
    out = {}
    for m in methods:
        thr, n = threshold(pool, m, budget), 0
        for _a, _m, r in records:
            d = dets[m][r.name]
            sel = d.t[d.s >= thr]
            if len(sel):
                gap = np.min(np.abs(sel[:, None] - np.asarray(r.truth.t)[None]), axis=1) if r.truth.n_events else \
                    np.full(len(sel), np.inf)
                n += int((gap > EVENT_FREE_S).sum())
        out[m] = n
    return out


def control7(dets, arm, thr, kmax):
    """card control 7 (descriptive): per record, windows that fill kmax atoms whose lowest gate score is >= thr."""
    out = {}
    for name, d in dets[arm].items():
        ws = d.meta.get("window_scores", [])
        out[name] = int(sum(len(w) >= kmax and min(w) >= thr for w in ws if len(w)))
    return out


def of_datasets(records, datasets):
    return [r for r in records if r[0]["dataset"] in datasets]


SNR_BAND = 5.0                                  # amendment 2 part D: the band SNR <= 5 is descriptive only


def event_snr(records):
    """(E,) network SNR of every pooled event in pool order: the median over its subset stations of the truth's
    per-station SNR (ttmt.atlas.cells.network_snr, the atlas SNR axis). This is the label SNR of the frozen sets
    (SNR_lab); amendment 2 part E makes the record SNR the project's definition, which needs the waveforms and is not
    computed here, so every band reading says it uses SNR_lab."""
    from ..atlas import cells as C
    return np.concatenate([C.network_snr(r.truth.snr, [s if s is not None else np.zeros(0, int) for s in r.subsets])
                           for _a, _m, r in records])


def record_snr(data, fs, truth, subsets):
    """(m,) SNR_rec (amendment 2 part E) of every event of one record: per station ``inject.card_snr(x, x, ...)`` on
    the record the arms read (x = signal plus noise from the truth's t0; P window [tP, tP + 2] s over the noise window
    [tP - 5, tP - 0.5] s), network value = median over the event's subset stations (``atlas.cells.network_snr``)."""
    from ..atlas import cells as C
    from ..synth import inject as INJ
    per = np.full(truth.arr_t.shape[:2], np.nan)
    for e in range(truth.n_events):
        per[e] = INJ.card_snr(data, data, fs, truth.arr_t[e, :, 0], truth.t0)
    return C.network_snr(per, [s if s is not None else np.arange(per.shape[1]) for s in subsets])


def records_snr_rec(records, reader_of):
    """{record name: (m,) SNR_rec} of the given records, read through the same SetReader as the arms."""
    out = {}
    for raw, _m, r in records:
        rd = reader_of(raw["set_id"])
        out[r.name] = record_snr(rd.data(raw["label"]), float(rd.man["fs"]), r.truth, r.subsets)
    return out


def pool_values(index, by_record):
    """per pool event (build_pool's index order) the value of by_record[record][event]."""
    return np.array([by_record[n][e] for n, e in index], float)


def records_sources(records, reader_of):
    """{record: [EGF source of each event or None]} from the set's own truth (``truth.meta["targets"]``; the pilot's
    Truth carries no meta). Stops if a target has no source."""
    out = {}
    for raw, _m, r in records:
        tm = reader_of(raw["set_id"]).truth(raw["label"]).meta.get("targets", [])
        src = [str(tm[e]["source"]) if e < len(tm) else None for e in range(r.truth.n_events)]
        if any(src[e] is None for e in np.flatnonzero(r.truth.target)):
            raise RuntimeError(f"{r.name}: a target has no EGF source")
        out[r.name] = src
    return out


def jackknife_diff(hit_a, hit_b, weight, cluster):
    """amendment 4 (owner 2027-01-02 19:29 UTC): Δ = weighted recall of a minus b over the given events, its
    leave-one-cluster-out jackknife standard error and the interval Δ ± t(0.975, G − 1) se, G = number of clusters.
    hit_a, hit_b bool (n,), weight (n,), cluster (n,) labels. The operating point stays that of the full pool."""
    hit_a, hit_b, w = np.asarray(hit_a, float), np.asarray(hit_b, float), np.asarray(weight, float)
    cl = np.asarray(cluster, object)
    d = float((w * (hit_a - hit_b)).sum() / w.sum())
    labs = sorted(set(cl.tolist()), key=str)
    g = len(labs)
    if g < 2:
        return {"diff": d, "se": float("nan"), "lo": float("nan"), "hi": float("nan"), "G": g, "loo": {}}
    loo = {}
    for c in labs:
        k = cl != c
        loo[str(c)] = float((w[k] * (hit_a[k] - hit_b[k])).sum() / w[k].sum())
    v = np.array(list(loo.values()))
    se = float(np.sqrt((g - 1) / g * ((v - v.mean()) ** 2).sum()))
    from scipy import stats
    tc = float(stats.t.ppf(0.975, g - 1))
    return {"diff": d, "se": se, "lo": d - tc * se, "hi": d + tc * se, "G": g, "t_crit": tc,
            "n": int(len(w)), "loo": loo}


def cr2_ik_diff(hit_a, hit_b, weight, cluster):
    """Δ = weighted recall of a minus b with the bias-reduced cluster-robust standard error (CR2; for this
    intercept-only estimate each cluster's score is divided by sqrt(1 - h_g), h_g its weight share) and the
    Imbens-Kolesár degrees of freedom under an intra-cluster-correlation working model whose rho is estimated by
    moments (clipped to [0, 1]); interval Δ ± t(0.975, df) se. Chosen after the jackknife with t(G - 1) fell short of
    the declared coverage (card, amendment 4, coverage check)."""
    from scipy import stats
    a, b, w = np.asarray(hit_a, float), np.asarray(hit_b, float), np.asarray(weight, float)
    cl = np.asarray(cluster, object)
    W = w.sum()
    d = a - b
    D = float((w * d).sum() / W)
    e = d - D
    labs = sorted(set(cl.tolist()), key=str)
    g = len(labs)
    if g < 2:
        return {"diff": D, "se": float("nan"), "lo": float("nan"), "hi": float("nan"), "G": g}
    idx = [cl == c for c in labs]
    sg = np.array([(w[k] * e[k]).sum() for k in idx])
    hg = np.array([w[k].sum() / W for k in idx])
    se = float(np.sqrt(((sg ** 2) / (1 - hg)).sum()) / W)
    w2g = np.array([(w[k] ** 2).sum() for k in idx])
    Wg = np.array([w[k].sum() for k in idx])
    s2 = float((w ** 2 * e ** 2).sum() / (w ** 2).sum()) if (w ** 2).sum() > 0 else 0.0
    den = float(((Wg ** 2 - w2g) * s2).sum())
    rho = float(np.clip(((sg ** 2).sum() - (w ** 2 * e ** 2).sum()) / den, 0, 1)) if den > 0 else 0.0
    lam = w2g + rho * (Wg ** 2 - w2g)
    df = float(lam.sum() ** 2 / (lam ** 2).sum())
    tc = float(stats.t.ppf(0.975, df))
    return {"diff": D, "se": se, "lo": D - tc * se, "hi": D + tc * se, "G": g, "df": df, "rho": rho, "t_crit": tc,
            "n": int(len(w))}


def source_interval(pool, index, a, b, mask, sources, budget=TU.BUDGET):
    """the source-clustered Δ of a minus b over the events of mask (amendment 4), from the pool's hits."""
    ga, gb = F.hits(pool, a, budget), F.hits(pool, b, budget)
    sel = np.flatnonzero(mask)
    src = [sources[index[j][0]][index[j][1]] for j in sel]
    out = cr2_ik_diff(ga[sel], gb[sel], pool.ev_weight[sel], src)
    out["method"] = "CR2 + Imbens-Kolesar df (amendment 4 coverage check)"
    out["jackknife"] = jackknife_diff(ga[sel], gb[sel], pool.ev_weight[sel], src)     # reported, does not decide
    return out


def snr_bands(pool, records, methods, best, n_boot, seed, snr=None):
    """descriptive Δ_T and Δ_C of each method against best within SNR <= 5 and > 5 (part D: the low band counts
    toward no zone, labelled "generator not validated at SNR <= 5"). snr: SNR_rec per pool event (part E); None:
    SNR_lab from the truth (stated)."""
    lab = snr is None
    snr = event_snr(records) if lab else snr
    mk = masks(pool)
    out = {"definition": ("SNR_lab (network median of the truth's per-station SNR)" if lab else
                          "SNR_rec (record SNR, amendment 2 part E)"), "label_low":
           "generator not validated at SNR <= 5", "n_nan": int(np.isnan(snr).sum())}
    for name, sel in (("snr<=5", snr <= SNR_BAND), ("snr>5", snr > SNR_BAND)):
        m2 = {"T": mk["T"] & sel, "C": mk["C"] & sel}
        out[name] = {m: F.paired_describe(pool, m, best, m2, n_boot=n_boot, seed=seed) for m in methods
                     if m2["T"].any() or m2["C"].any()}
        out[name + "_n"] = {k: int(v.sum()) for k, v in m2.items()}
    return out


def timings(store, methods, names):
    """wall time per record (s) of each method, from the store (the P-1 cost reading of amendment 2 part C)."""
    out = {}
    for m in methods:
        w = []
        for n in names:
            pj = store._paths(m, n)[1]
            if os.path.exists(pj):
                w.append(float(json.load(open(pj))["wall_s"]))
        if w:
            out[m] = {"n": len(w), "median_s": float(np.median(w)), "max_s": float(np.max(w)),
                      "sum_s": float(np.sum(w))}
    return out


def score(cells, all_records, records, dets, frozen, eligible, smoke, smoke_records, n_boot=N_BOOT, seed=BOOT_SEED,
          kmax=None, snr_rec=None, sources=None):
    """the report of a run. Control 1 on all_records (the 50: the frozen numbers are those of the whole partition);
    if it fails nothing else is read. Then, on records (the 5 smoke records for P-1, the 50 for P-2):
    - the best comparator and the primary's endpoint on the primary's datasets (its records only);
    - every cell against that comparator on the primary's records (so the cells are comparable), and, for cells that
      cover more datasets, per dataset (descriptive);
    - the best of the cells that pass control 4, with the bootstrap maximum and its optimism; declared contrasts;
    - controls 4 and 7 per cell (4 on smoke_records), 5 and 6 once, the primary's validity and zone, the primary's
      stage-loss table. smoke: P-1 (controls 1, 4 and 5 of the primary decide; no zone is read).
    snr_rec: {record: (m,) SNR_rec}. Given, the endpoint, the zones and the validity conditions are read on the events
    with SNR_rec > 5 (amendment 2 part D: the SNR <= 5 band counts toward no zone); all events are descriptive.
    sources: {record: [EGF source per event]}. Given, the primary's Δ_T gets the source-clustered interval
    (amendment 4), which decides the "real effect below the minimum" zone; the block interval is reported next to it."""
    kmax = frozen_kmax() if kmax is None else kmax
    p = primary(cells)["name"]
    pds = sorted(primary(cells)["datasets"])
    prec = of_datasets(records, pds)
    rep = {"cells_sha256": cells["sha256"], "records": [r.name for _a, _m, r in records],
           "primary": p, "primary_datasets": pds, "primary_records": [r.name for _a, _m, r in prec],
           "partition_all": TU.partition_hash([r for _a, _m, r in all_records]),
           "partition": TU.partition_hash([r for _a, _m, r in records]), "budget": TU.BUDGET}
    rep["control1"] = control1(all_records, dets, frozen)
    rep["control1_passes"] = all(v["passes"] for v in rep["control1"].values())
    if not rep["control1_passes"]:
        rep["stop"] = "control 1 fails: nothing is read (rule 26)"
        return rep
    comps = list(frozen)
    arms = [c["name"] for c in cells["cells"]]
    pool, index = build_pool(prec, {m: dets[m] for m in comps + arms})
    mk_all = masks(pool)
    mk = dict(mk_all)
    snr_pool = None
    if snr_rec is not None:
        snr_pool = pool_values(index, snr_rec)
        keep = snr_pool > SNR_BAND                       # nan (no measurable SNR) counts as low
        mk = {k: v & keep for k, v in mk_all.items()}
        rep["endpoint_events"] = {"rule": "SNR_rec > 5 (amendment 2 part D)", "n_T": int(mk["T"].sum()),
                                  "n_C": int(mk["C"].sum()), "n_T_all": int(mk_all["T"].sum()),
                                  "n_C_all": int(mk_all["C"].sum())}
    else:
        rep["endpoint_events"] = {"rule": "all events (no SNR_rec given: not valid for P1, part D)",
                                  "n_T": int(mk["T"].sum()), "n_C": int(mk["C"].sum())}
    rows = {m: recalls(pool, m, mk=mk) for m in comps + arms}      # the endpoint's events (amendment 3: same base)
    rep["recalls"] = rows
    if snr_rec is not None:
        rep["recalls_all_snr"] = {m: recalls(pool, m) for m in comps + arms}
    best = best_comparator(rows, eligible, {m: frozen[m].get("objective") for m in comps
                                            if frozen[m].get("objective") is not None})
    rep["best_comparator"], rep["eligible_for_best"] = best, sorted(eligible)
    if snr_rec is not None:
        rep["cells_all_snr"] = {a: F.paired_describe(pool, a, best, {"T": mk_all["T"], "C": mk_all["C"]},
                                                     n_boot=n_boot, seed=seed) for a in arms}
    rep["cells"] = {}
    for a in arms:
        pd_ = F.paired_describe(pool, a, best, {"T": mk["T"], "C": mk["C"]}, n_boot=n_boot, seed=seed)
        rep["cells"][a] = {"delta_T": pd_["T"], "delta_C": pd_["C"],
                           "objective_delta": rows[a]["objective"] - rows[best]["objective"]}
    rep["per_dataset"] = {}
    for c in cells["cells"]:
        extra = sorted(set(c["datasets"]) - set(pds))
        for ds in sorted(c["datasets"]) if extra else []:
            rr = of_datasets(records, [ds])
            if not rr:
                continue
            pl, _ = build_pool(rr, {m: dets[m] for m in (c["name"], best)})
            m_ = masks(pl)
            pd_ = F.paired_describe(pl, c["name"], best, {"T": m_["T"], "C": m_["C"]}, n_boot=n_boot, seed=seed)
            rep["per_dataset"].setdefault(c["name"], {})[ds] = {"delta_T": pd_["T"], "delta_C": pd_["C"],
                                                                 "recalls": recalls(pl, c["name"]),
                                                                 "best_recalls": recalls(pl, best)}
    el = sorted(eligible)
    if len(el) > 1:                      # descriptive: the best comparator re-chosen in every replicate
        mx = F.paired_max_describe(pool, el, p, mk["T"], n_boot=n_boot, seed=seed)
        rep["primary_vs_best_reselected"] = {
            "note": "Δ_T of the primary against the comparator with the highest recall in T in each replicate "
                    "(point: against the point-best); descriptive, the registered reading keeps the best fixed",
            "diff": -mx["diff"], "lo": -mx["max_hi"], "hi": -mx["max_lo"], "point_best": mx["best"]}
    if sources is not None:
        rep["primary_delta_T_by_source"] = source_interval(pool, index, p, best, mk["T"], sources)
        rep["primary_delta_C_by_source"] = source_interval(pool, index, p, best, mk["C"], sources)
    rep["snr_bands"] = snr_bands(pool, prec, arms, best, n_boot, seed, snr=snr_pool)
    c4 = {a: control4(smoke_records, dets, a, best) for a in arms}
    rep["control4"] = c4
    ok = [a for a in arms if c4[a]["passes"]]
    if len(arms) > 1:
        rep["best_of_cells"] = (F.paired_max_describe(pool, ok, best, mk["T"], n_boot=n_boot, seed=seed) if ok
                                else {"note": "no cell passes control 4"})
        rep["best_of_cells"]["cells"] = ok
    rep["contrasts"] = {f"{a} - {b}": F.paired_describe(pool, a, b, {"T": mk["T"], "C": mk["C"]}, n_boot=n_boot,
                                                        seed=seed) for a, b in cells.get("contrasts", [])}
    c5 = control5(prec, dets, p, best)
    rep["control5"] = c5
    rep["control6"] = control6(pool, prec, dets, comps + arms)
    lt, thr = loss_table(pool, index, prec, dets, p)
    rep["loss_table_primary"], rep["threshold_primary"] = lt, thr
    rep["control7"] = {a: control7({a: {r.name: dets[a][r.name] for _a, _m, r in prec}}, a, threshold(pool, a), kmax)
                       for a in arms}
    dC = rep["cells"][p]["delta_C"]
    validity = {"control1": True, "control5": c5["passes"], "noninferiority_C": dC["diff"] >= -NI_MARGIN}
    rep["validity"] = validity
    if smoke:
        rep["smoke_passes"] = bool(c4[p]["passes"] and c5["passes"])
        rep["reading"] = "smoke run (P-1): controls 1, 4 and 5 decide; no zone is read"
    elif not all(validity.values()):
        rep["reading"] = "a validity condition fails: nothing is read; the failure is reported first"
    else:
        dT = rep["cells"][p]["delta_T"]
        use_src = sources is not None and SOURCE_INTERVAL_DECIDES
        lo = rep["primary_delta_T_by_source"]["lo"] if use_src else dT["lo"]
        rep["reading"] = zone(dT["diff"], lo)
        rep["reading_interval"] = ("source-clustered CR2 with Imbens-Kolesar df (amendment 4)" if use_src else
                                   "block bootstrap, as registered (amendment 4: the source interval decides only "
                                   "once the owner approves CR2; until then it is descriptive)")
    rep["ledger_row"] = LEDGER_ROW
    return rep
