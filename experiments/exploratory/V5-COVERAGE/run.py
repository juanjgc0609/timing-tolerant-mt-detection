"""V5-COVERAGE step 2 (card.md): PhaseNet measures of one donor variant on the V4 window (2019-08-08..08-22, already
read), with the V4 harness unchanged (../V4-GEN-FIX/run.py stage_picks, imported and parameterised, not copied).

Variants (card): B, R5, R8, U20, Uinf, D+, Bst (and C, defined after the first measures). Seed 20261232 for all.
D+ donors = v3 half of D-3 + isolated events of 08-08..08-22 and 08-22..09-04 (never the target itself); their day
files are linked into one donor folder (day-of-year names do not overlap between windows).

    python experiments/exploratory/V5-COVERAGE/run.py prep   --variant D+
    python experiments/exploratory/V5-COVERAGE/run.py picks  --variant D+
    python experiments/exploratory/V5-COVERAGE/run.py report --variant D+
Work: /home/user/v5run/<variant>/ (links to /home/user/v4work data); outputs copied to out/<variant>_*.txt.
"""
import argparse
import importlib.util
import json
import shutil
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


R = _load("v4run", HERE.parent / "V4-GEN-FIX" / "run.py")
CF = _load("v4confirm", HERE.parent / "V4-GEN-FIX" / "confirm.py")   # sets R.MAX_USES = 10, R.SEED (reset below)
CF.R = R
V3 = R.V3
SEED = 20261232
VARIANTS = {"B": {}, "R5": dict(km=5.0), "R8": dict(km=8.0), "U20": dict(uses=20), "Uinf": dict(uses=10 ** 9),
            "D+": dict(pool="v3+used"), "Bst": dict(same_sta=True)}
BASE = dict(km=3.0, uses=10, ratio=4.0, pool="v3", same_sta=False)
SRC = {"v3": Path("/home/user/v3work"), "v4": Path("/home/user/v4work"), "v5": Path("/home/user/v5work")}
ROOT_RUN = Path("/home/user/v5run")


def configure(vn):
    v = dict(BASE, **VARIANTS[vn])
    R.SEED, R.MAX_KM, R.MAX_USES, R.RATIO = SEED, v["km"], v["uses"], v["ratio"]
    if v["same_sta"]:
        base_choose = R.choose_donor

        def choose_same_sta(e, donors, uses, codes_idx, kx, lat0, lon0):
            ok = [d for d in donors if all(d["picks"].get(s, {}).get(ph) is not None
                                           for s in e["picks"] for ph in "PS" if e["picks"][s].get(ph) is not None)]
            return base_choose(e, ok, uses, codes_idx, kx, lat0, lon0)
        R.choose_donor = choose_same_sta
    if v["pool"] == "v3+used":
        half = R.v3_half()
        extra = {e["id"] for w in ("v4", "v5") for e in json.load(open(SRC[w] / "isolated.json"))["isolated"]}
        R.v3_half = lambda: half | extra
        base_choose2 = R.choose_donor

        def choose_not_self(e, donors, uses, codes_idx, kx, lat0, lon0):
            return base_choose2(e, [d for d in donors if d["id"] != e["id"]], uses, codes_idx, kx, lat0, lon0)
        R.choose_donor = choose_not_self
    return v


def stage_prep(a):
    W = ROOT_RUN / a.variant
    D = ROOT_RUN / (a.variant + "_donors")
    for p in (W, D):
        p.mkdir(parents=True, exist_ok=True)
    for f in ("isolated.json", "events.json"):
        if not (W / f).exists():
            (W / f).symlink_to(SRC["v4"] / f)
    if not (W / "raw").exists():
        (W / "raw").symlink_to(SRC["v4"] / "raw")
    v = dict(BASE, **VARIANTS[a.variant])
    srcs = ["v3"] + (["v4", "v5"] if v["pool"] == "v3+used" else [])
    iso = json.load(open(SRC["v3"] / "isolated.json"))
    ev = json.load(open(SRC["v3"] / "events.json"))
    (D / "raw").mkdir(exist_ok=True)
    for s in srcs:
        for f in (SRC[s] / "raw").iterdir():
            if not (D / "raw" / f.name).exists():
                (D / "raw" / f.name).symlink_to(f)
        if s != "v3":
            o = json.load(open(SRC[s] / "isolated.json"))
            assert o["centre"] == iso["centre"] and o["stations"] == iso["stations"]
            iso["isolated"] += o["isolated"]
            ev += json.load(open(SRC[s] / "events.json"))
    json.dump(iso, open(D / "isolated.json", "w"))
    json.dump(ev, open(D / "events.json", "w"))
    print(f"{a.variant}: work {W}, donors {D} ({len(iso['isolated'])} isolated, sources {srcs})")


def stage_picks(a):
    configure(a.variant)
    a.work, a.donors = str(ROOT_RUN / a.variant), str(ROOT_RUN / (a.variant + "_donors"))
    R.stage_picks(a)
    W = Path(a.work)
    (W / "v4_picks_ridgecrest.json").rename(W / "confirm_picks_ridgecrest.json")


def components(events):
    """bootstrap groups = connected components of the donor-target graph (card A), as event index lists."""
    par = {}

    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for e in events:
        par[f(e["id"])] = f(e["donor"])
    g = {}
    for k, e in enumerate(events):
        g.setdefault(f(e["id"]), []).append(k)
    return list(g.values())


def stage_report(a):
    """corrected criterion (confirm.py report) and original criterion (V4 run.py report), both with the bootstrap
    grouped by graph components; outputs in out/<variant>_corrected.txt and out/<variant>_original.txt."""
    W = ROOT_RUN / a.variant
    R.groups = components
    a.work = str(W)
    CF.stage_report(a)
    shutil.copy(W / "confirm_report_ridgecrest.txt", HERE / "out" / f"{a.variant}_corrected.txt")
    src = W / "v4_picks_ridgecrest.json"
    if not src.exists():
        src.symlink_to(W / "confirm_picks_ridgecrest.json")
    R.stage_report(a)
    shutil.copy(W / "v4_report_ridgecrest.txt", HERE / "out" / f"{a.variant}_original.txt")
    d = json.load(open(W / "confirm_picks_ridgecrest.json"))
    G = components(d["events"])
    print(f"{a.variant}: {len(d['events'])} events, {len(G)} components, largest {max(len(g) for g in G)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["prep", "picks", "report"])
    ap.add_argument("--variant", required=True, choices=list(VARIANTS))
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    {"prep": stage_prep, "picks": stage_picks, "report": stage_report}[a.stage](a)
