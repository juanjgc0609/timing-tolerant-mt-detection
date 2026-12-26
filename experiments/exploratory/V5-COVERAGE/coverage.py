"""V5-COVERAGE step 1 (card.md): donor coverage of every variant, analyst picks and SNR only (no PhaseNet, no new data).

Targets: isolated events of the V4 window (2019-08-08..08-22) and of the V4 confirmation (08-22..09-04), both already
read. Coverage = events with a donor; real <= 5 blocks lost = analyst P (S) picks at stations with SNR <= 5 of events
without a donor, over all such picks (count proxy; the report's denominator uses PhaseNet rows). Also: donor-target
graph components (bootstrap groups, card A), and c^2 for Q3 (card B).

    python experiments/exploratory/V5-COVERAGE/coverage.py --v4 /home/user/v4work --conf /home/user/v5work \
        --donors /home/user/v3work > experiments/exploratory/V5-COVERAGE/out/coverage.txt
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("v4run", HERE.parent / "V4-GEN-FIX" / "run.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)

BASE = dict(km=3.0, uses=10, ratio=4.0, pool="v3", stack=1, same_sta=False)
VARIANTS = {
    "B": {}, "R5": dict(km=5.0), "R8": dict(km=8.0), "U20": dict(uses=20), "Uinf": dict(uses=10 ** 9),
    "D+": dict(pool="v3+used"), "Q3": dict(ratio=3.0), "S3": dict(stack=3), "Bst": dict(same_sta=True),
}


def comps(pairs):
    """connected components of the donor-target graph (card A)."""
    par = {}

    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in pairs:
        par[f(a)] = f(b)
    return len({f(x) for x in list(par)})


def run(targets, donors_all, v, kx, lat0, lon0, codes):
    need_own = lambda e: max(R.MIN_OWN, v["ratio"] * e["snr_med"])
    uses, pairs, n_ok, c2 = {}, [], 0, []
    lost = {"P": 0, "S": 0}; tot = {"P": 0, "S": 0}
    for e in sorted(targets, key=lambda e: e["t"]):
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        ex, ey = (e["lon"] - lon0) * kx, (e["lat"] - lat0) * 111.19
        cand = []
        for d in donors_all:
            if d["id"] == e["id"] or uses.get(d["id"], 0) >= v["uses"]:
                continue
            if not all(np.isfinite(d["snr"][i]) for i in idx):
                continue
            dh = np.hypot((d["lon"] - lon0) * kx - ex, (d["lat"] - lat0) * 111.19 - ey)
            dz = abs(d["dep"] - e["dep"])
            if dh > v["km"] or dz > v["km"]:
                continue
            if v["same_sta"] and any(e["picks"].get(s, {}).get(ph) is not None and d["picks"].get(s, {}).get(ph) is None
                                     for s in e["picks"] for ph in "PS"):
                continue
            cand.append((float(np.hypot(dh, dz)), d))
        cand.sort(key=lambda x: x[0])
        chosen = None
        if v["stack"] == 1:
            for dist, d in cand:
                if d["snr_med"] >= need_own(e):
                    chosen = [d]; break
        else:                                   # stacked: k nearest whose sqrt(k)-scaled own SNR reaches the need
            ok = [d for _, d in cand if np.sqrt(v["stack"]) * d["snr_med"] >= need_own(e)]
            if len(ok) >= v["stack"]:
                chosen = ok[:v["stack"]]
        for i in idx:
            if e["snr"][i] <= 5:
                for ph in "PS":
                    if e["picks"].get(codes[i], {}).get(ph) is not None:
                        tot[ph] += 1
                        lost[ph] += chosen is None
        if chosen is None:
            continue
        n_ok += 1
        for d in chosen:
            uses[d["id"]] = uses.get(d["id"], 0) + 1
            pairs.append((e["id"], d["id"]))
        own = np.mean([d["snr_med"] for d in chosen]) * np.sqrt(len(chosen))
        c2.append(min(e["snr_med"] / own, 1.0) ** 2)
    return n_ok, lost, tot, comps(pairs), np.array(c2)


def main(a):
    W4, WC, WD = Path(a.v4), Path(a.conf), Path(a.donors)
    i4, ic, idn = (json.load(open(W / "isolated.json")) for W in (W4, WC, WD))
    half = R.v3_half()
    v3d = [d for d in idn["isolated"] if d["id"] in half]
    lat0, lon0 = i4["centre"]
    kx = 111.19 * np.cos(np.radians(lat0))
    codes = list(i4["stations"])
    for name, T, other in (("V4 window 08-08..08-22", i4["isolated"], ic["isolated"]),
                           ("confirmation 08-22..09-04", ic["isolated"], i4["isolated"])):
        print(f"\n[{name}] targets {len(T)}")
        print("variant  events_with_donor  frac   lost<=5 P      lost<=5 S      components  c^2 med/p90  label")
        for vn, ov in VARIANTS.items():
            v = dict(BASE, **ov)
            pool = v3d + (other + T if v["pool"] == "v3+used" else [])
            n, lost, tot, nc, c2 = run(T, pool, v, kx, lat0, lon0, codes)
            fe = 1 - n / len(T)
            fP, fS = lost["P"] / max(tot["P"], 1), lost["S"] / max(tot["S"], 1)
            lab = "partial" if fe > 0.25 or fP > 0.15 or fS > 0.15 else "full"
            q = (f"{np.median(c2):.3f}/{np.quantile(c2, .9):.3f}" if len(c2) else "-")
            print(f"{vn:7} {n:6d}/{len(T):<6d}      {n / len(T):.3f}  {lost['P']:4d}/{tot['P']:<4d} {fP:.3f}  "
                  f"{lost['S']:4d}/{tot['S']:<4d} {fS:.3f}  {nc:6d}      {q:13}  {lab}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--v4", required=True); ap.add_argument("--conf", required=True)
    ap.add_argument("--donors", default="/home/user/v3work")
    main(ap.parse_args())
