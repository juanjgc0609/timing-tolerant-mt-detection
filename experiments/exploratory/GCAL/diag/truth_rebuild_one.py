"""Rebuild one ATLAS-0 realisation with the generator of a given checkout (e.g. a worktree at e79c024, the commit
of the EGF manifests) and compare its truth with the manifest sha256 and with a stored copy, field by field.
    TTMT_DATA_ROOT=... python truth_rebuild_one.py <checkout>/src <set id> <label> <stored truth json>
(run from the repository root). p1_cal_card 17.17.4."""
import re
"""Rebuild one ATLAS-0 realisation with the generator of a given checkout; compare truth bytes and values."""
import sys, json, hashlib
src, set_id, label, copy = sys.argv[1:5]
sys.path.insert(0, src)
import numpy as np
from ttmt.synth import realdata as RD, inject as INJ, sets as S
from ttmt.atlas import seeds as SEEDS
ds = "ridgecrest_2019" if "ridgecrest" in set_id else "hinet_2012"
EGF_KW = {"ridgecrest_2019": {}, "hinet_2012": {"iso_pre": 4.0, "iso_post": 15.0, "iso_dm": 1.0, "pre": 4.0, "post": 20.0}}
rec = RD.load_record(ds)
atoms, atom_ids = RD.template_candidates(rec)
lib = RD.egf_library(rec, **EGF_KW[ds])
src_ = [INJ.Source.from_egf(g, rec.fs) for g in lib]
man = json.load(open(f"data/manifests/synth/{set_id}.json"))
R = next(x for x in man["realisations"] if x["label"] == label)
a, b = R["block"]; r = R["r"]; i = int(round((a - rec.t0) / RD.BLOCK_S))
seed = SEEDS.realisation_rng(set_id, i, r); rng_sub = SEEDS.realisation_rng(set_id, i, r, "subset")
sig, _n, truth = INJ.realise(rec, (a, b), src_, seed, INJ.config(None), atoms, atom_ids, label)
sub4 = S.subset_k(rec.xyz, rec.codes, 4)
truth.meta.update({"set_id": set_id, "block_index": i, "r": r, "master_seed_hex": f"{SEEDS.master_seed():016x}",
                   "streams": ["inject", "subset"]})
truth.meta.update({"partition": R["partition"], "subset4": sub4,
                   "contamination_variants": INJ.contamination_variants(sub4, rng_sub),
                   "generator": S.GENERATOR_VERSION, "anchor": "ATLAS-0", "set_id": set_id,
                   "source_meta": man["source_meta"]})
txt = json.dumps(S.truth_to_dict(truth))
sha = hashlib.sha256(txt.encode()).hexdigest()
exp = man["files"][R["truth"]]["sha256"]
cb = open(copy, "rb").read()
print("rebuilt", sha[:16], "manifest", exp[:16], "copy", hashlib.sha256(cb).hexdigest()[:16])
print("rebuilt == manifest:", sha == exp, "| rebuilt == copy:", txt.encode() == cb)
A, B = json.loads(txt), json.loads(cb)

import collections
stat=collections.defaultdict(lambda:[0,0,0.0])
def walk(x,y,path):
    key=re.sub(r"\[\d+\]","",path)
    if isinstance(x,dict):
        for k in sorted(set(x)|set(y)):
            if k not in x or k not in y: stat[key+"/"+k+" (missing)"][1]+=1; continue
            walk(x[k],y[k],path+"/"+k)
    elif isinstance(x,list) and isinstance(y,list) and len(x)==len(y):
        for j,(u,v) in enumerate(zip(x,y)): walk(u,v,f"{path}[{j}]")
    else:
        st=stat[key]; st[0]+=1
        if x!=y:
            st[1]+=1
            if isinstance(x,(int,float)) and isinstance(y,(int,float)) and not isinstance(x,bool):
                st[2]=max(st[2],abs(x-y)/max(abs(x),abs(y),1e-300))
            else: st[2]=float("inf")
walk(A,B,"")
for k,(n,d,m) in sorted(stat.items()):
    if d: print(f"{k}: {d}/{n} differ, max rel {m:.2g}")
top=[k for k in A if k!="meta"]
print("scoring fields identical:", {k:A[k]==B[k] for k in top})
