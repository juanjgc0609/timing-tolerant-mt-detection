"""Dry run of run.py confirm_calfile on 3 of the 550 already-used events (no new event is read): the sample is
forced to those 3, the excluded sets and the files' calibration lists are rewritten to leave them out. Checks only
that the code path runs end to end (rule: run a script with harmless data before its one real use)."""
import json, sys, tempfile, types
sys.argv = ["x"]; sys.path.insert(0, ".")
import run as G
rows = json.load(open("confirm_ext.json"))["rows"]
pick3 = [r["scsn_id"] for r in rows[:3]]
tmp = tempfile.mkdtemp()
json.dump({"rows": [r for r in rows if r["scsn_id"] not in pick3]}, open(f"{tmp}/ce.json", "w"))
json.dump({"ids": []}, open(f"{tmp}/lag.json", "w"))
files = []
for f in ("diag/s176/V2i.cal.json", "diag/s176/V5.cal.json"):
    cf = json.load(open(f))
    cf["calibration_events"]["scsn_id"] = [i for i in cf["calibration_events"]["scsn_id"] if i not in pick3]
    json.dump(cf, open(f"{tmp}/{f.split('/')[-1]}", "w")); files.append(f"{tmp}/{f.split('/')[-1]}")
ev = {e["scsn_id"]: e for e in G._tsv(G.D3 / "isolated_events.tsv")}
G.ext_sample = lambda events, picks, excl, seed=0, n=0: ([ev[i] for i in pick3], 3)
a = types.SimpleNamespace(files=files, confirm="confirm.json", confirm_ext=f"{tmp}/ce.json", lag=f"{tmp}/lag.json",
                          work=sys.argv_work if hasattr(sys, "argv_work") else "/home/user/gcal_ext",
                          out=f"{tmp}/out.json", n=3, seed=20261232, cand_fc=2.0, ray_fc=4.0)
G.confirm_calfile_stage(a)
print(json.dumps(json.load(open(a.out))["summaries"], default=str)[:1500])
