"""p1_cal_card §12.2: confirmation of the Ridgecrest reading lag fixed in §12 (owner decision §12.1).

Sample: 150 events drawn with default_rng(20261230) by run.ext_sample from the gcal half of the D-3 list, excluding
the origins already used (confirm.json rows and the 550 confirm_ext rows). The P1-target check of p1_cal.load stops
the run if a tune EGF source enters. Day files are fetched only for the sample and checked against fetched.sha256.
Estimate: diag/lag_picker_ridgecrest.py (PhaseNet original v2 onset, R1 estimator), unchanged.
Rule (declared before running): it passes if, for each phase, |lag - fixed| <= 0.03 s and the 95 % bootstrap CI lies
inside fixed +/- 0.05 s (P 0.125, S 0.19). Otherwise it fails, and the owner decides.
Controls (rule 40), on the same sample before the rule counts:
  wiring (passes by construction, review of 013af77 B): picker onsets shifted by -0.05 s -> each lag +0.05 +/- 0.02 s;
  positive (waveform): the waveforms delayed by 5 samples (0.05 s at 100 Hz, zero-filled) with the picker onsets kept
    -> each lag must grow by 0.05 +/- 0.02 s;
  negative: the rule applied to the frozen 0.25 s must fail for P.
Run from experiments/exploratory/GCAL with SEISBENCH_CACHE_ROOT and both TTMT_*_ROOT:
    python lag_confirm.py <work dir>"""
import hashlib, json, sys, warnings
from datetime import datetime, timezone
from pathlib import Path
work = sys.argv[1]
sys.argv = sys.argv[:1]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import run as G
import p1_cal as P
from ttmt import datasets as DS
FIXED = {"P": 0.125, "S": 0.19}
SEED, N = 20261230, 150
t0e = __import__("obspy").UTCDateTime(DS.RIDGECREST.t0_utc).timestamp
seen = [t0e + r["t"] for r in json.load(open("confirm.json"))["rows"] if r["set_id"] == G.RC_SET]
ev = {e["scsn_id"]: e for e in G._tsv(G.D3 / "isolated_events.tsv")}
used = [float(ev[r["scsn_id"]]["origin_utc_epoch"]) for r in json.load(open("confirm_ext.json"))["rows"]]
sample, n_elig = G.ext_sample(list(ev.values()), G._tsv(G.D3 / "isolated_picks.tsv"), seen + used, seed=SEED, n=N)
ids = [e["scsn_id"] for e in sample]
used_ids = {r["scsn_id"] for r in json.load(open("confirm_ext.json"))["rows"]}
if set(ids) & used_ids:
    sys.exit("an already used event is in the sample: stop")
print(f"sample {len(ids)} of {n_elig} eligible (gcal half, not used); seed {SEED}")
spec = __import__("importlib").util.spec_from_file_location("ri", G.ROOT / "tools/data/ridgecrest_isolated.py")
RI = __import__("importlib").util.module_from_spec(spec); spec.loader.exec_module(RI)
names = list(RI.STATIONS)
days = {datetime.fromtimestamp(float(ev[i]["origin_utc_epoch"]), timezone.utc).replace(hour=0, minute=0, second=0,
                                                                                     microsecond=0) for i in ids}
byname = {Path(RI.day_key(d, s, ch)).name: RI.day_key(d, s, ch) for d in days for s in names for ch in ("HHE", "HHN", "HHZ")}
listed = dict(reversed(ln.split("  ", 1)) for ln in (G.D3 / "fetched.sha256").read_text().split("\n") if ln)
absent = {Path(x).name for x in (G.D3 / "missing_day_files.txt").read_text().split()}
if set(byname) - set(listed) - absent:
    sys.exit("day files in neither fetched.sha256 nor missing_day_files.txt: stop")
raw = Path(work) / "raw"; raw.mkdir(parents=True, exist_ok=True)
for f in sorted(set(byname) & set(listed)):
    if not (raw / f).exists():
        (raw / f).write_bytes(RI._get(f"{RI.BUCKET}/{byname[f]}"))
    if hashlib.sha256((raw / f).read_bytes()).hexdigest() != listed[f]:
        sys.exit(f"{f}: sha256 differs from fetched.sha256: stop")

src = open("diag/lag_picker_ridgecrest.py").read()
pre = src[src.index("import obspy, torch"):src.index("E, names, STA, model = P.load(a[0])")]
pick = src[src.index("off = [[], []]"):src.index("rng = np.random.default_rng(20261231)")]
est = open("diag/lag_r1_ridgecrest.py").read()
est = est[est.index("rows = []"):est.index("print(json.dumps(res")]
ns = dict(globals()); exec(pre, ns)
ns["E"], ns["names"], ns["STA"], ns["model"] = P.load(work, ids)
ns["DROP"] = set()
exec(pick, ns)
picks = [e["arr"].copy() for e in ns["E"]]
segs = [e["seg"].copy() for e in ns["E"]]

def estimate(shift, wave_delay=0):
    for e, p, g in zip(ns["E"], picks, segs):
        e["arr"] = p + shift
        e["seg"] = g if not wave_delay else np.concatenate([np.zeros(g.shape[:-1] + (wave_delay,)), g[..., :-wave_delay]], -1)
    exec(est, ns)
    r = ns["res"]
    return {"P": (r["lag_P"], r["ci95_P"]), "S": (r["lag_S"], r["ci95_S"]), "energy_ratio": r["energy_ratio_at_0p25_vs_measured_median"]}

def rule(m, fixed):
    return {ph: bool(abs(m[ph][0] - fixed[ph]) <= 0.03 and fixed[ph] - 0.05 <= m[ph][1][0] and m[ph][1][1] <= fixed[ph] + 0.05)
            for ph in "PS"}

main = estimate(0.0)
shifted = estimate(-0.05)
wire = {ph: bool(abs(shifted[ph][0] - main[ph][0] - 0.05) <= 0.02) for ph in "PS"}
delayed = estimate(0.0, wave_delay=5)
pos = {ph: bool(abs(delayed[ph][0] - main[ph][0] - 0.05) <= 0.02) for ph in "PS"}
estimate(0.0)
neg = not rule(main, {"P": 0.25, "S": 0.25})["P"]
ok_controls = all(wire.values()) and all(pos.values()) and neg
res = {"n": len(ids), "n_eligible": n_elig, "seed": SEED, "ids": ids, "fixed": FIXED, "measured": main,
       "controls": {"wiring_onsets_-0.05": shifted, "wiring_pass": wire, "positive_waveform_+0.05": delayed,
                    "positive_pass": pos, "negative_0.25_P_fails": neg},
       "controls_ok": ok_controls, "rule": rule(main, FIXED) if ok_controls else None,
       "verdict": None if not ok_controls else ("pasa" if all(rule(main, FIXED).values()) else "no pasa")}
print(json.dumps({k: v for k, v in res.items() if k != "ids"}, indent=1))
json.dump(res, open("lag_confirm.json", "w"), indent=1)
