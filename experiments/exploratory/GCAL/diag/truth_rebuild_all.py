import sys, json, re
src, set_id, copydir = sys.argv[1:4]
sys.path.insert(0, src)
import numpy as np
from ttmt.synth import realdata as RD, inject as INJ, sets as S
from ttmt.atlas import seeds as SEEDS
ds = "ridgecrest_2019"
rec = RD.load_record(ds); atoms, atom_ids = RD.template_candidates(rec)
src_ = [INJ.Source.from_egf(g, rec.fs) for g in RD.egf_library(rec)]
man = json.load(open(f"data/manifests/synth/{set_id}.json"))
EXACT_INT = ("id", "target", "pair")
SCORE_F = ("t", "xyz", "mag", "arr_t", "arr_t_obs", "t0", "t1", "kmec")
def cmp(x, y, rtol, path, bad):
    if isinstance(x, dict):
        if set(x) != set(y): bad.append((path, "keys")); return
        for k in x: cmp(x[k], y[k], rtol, path + "/" + k, bad)
    elif isinstance(x, list):
        if not isinstance(y, list) or len(x) != len(y): bad.append((path, "len")); return
        for u, v in zip(x, y): cmp(u, v, rtol, path, bad)
    elif isinstance(x, float) and isinstance(y, float) and rtol is not None:
        if not np.isclose(x, y, rtol=rtol, atol=0, equal_nan=True): bad.append((path, f"{x} {y}"))
    elif x != y: bad.append((path, f"{str(x)[:40]} {str(y)[:40]}"))
for R in [x for x in man["realisations"] if x["partition"] == "tune"]:
    a, b = R["block"]; r = R["r"]; i = int(round((a - rec.t0) / RD.BLOCK_S)); label = R["label"]
    seed = SEEDS.realisation_rng(set_id, i, r); rng_sub = SEEDS.realisation_rng(set_id, i, r, "subset")
    _s, _n, truth = INJ.realise(rec, (a, b), src_, seed, INJ.config(None), atoms, atom_ids, label)
    sub4 = S.subset_k(rec.xyz, rec.codes, 4)
    truth.meta.update({"set_id": set_id, "block_index": i, "r": r, "master_seed_hex": f"{SEEDS.master_seed():016x}", "streams": ["inject", "subset"]})
    truth.meta.update({"partition": R["partition"], "subset4": sub4, "contamination_variants": INJ.contamination_variants(sub4, rng_sub),
                       "generator": S.GENERATOR_VERSION, "anchor": "ATLAS-0", "set_id": set_id, "source_meta": man["source_meta"]})
    A = json.loads(json.dumps(S.truth_to_dict(truth))); B = json.load(open(f"{copydir}/{R['truth']}"))
    bad = []
    for k in A:
        rt = None if k in EXACT_INT else (1e-12 if k in SCORE_F else 1e-9)
        cmp(A[k], B.get(k), rt, k, bad)
    print(label, "OK" if not bad else f"FAIL {bad[:3]}", flush=True)
