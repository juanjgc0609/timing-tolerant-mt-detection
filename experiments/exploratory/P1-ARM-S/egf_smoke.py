"""ARM-S-EGF smoke test (egf_card.md, "Smoke test"): plumbing, run time and a first look on `cal` sources of one
day only; descriptive, chooses nothing. Needs TTMT_DATA_ROOT (R0 frame and station file) and --work (day files).

    python egf_smoke.py fetch --work W            (the day's 33 files from scedc-pds; deleted by 'clean')
    python egf_smoke.py run --work W [--no-picker] > egf_smoke_out.txt
"""
import argparse
import csv
import hashlib
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools" / "data"))
import ridgecrest_isolated as RI  # noqa: E402

DAY = datetime(2019, 7, 28, tzinfo=timezone.utc)
NT, NPAIR, K = 20, 8, 8
SEED = 20261230
FS, LEN, PRE, POST, TAPER = 100.0, 150.0, 5.0, 35.0, 0.5
T_ORIG = 60.0                                   # target origin, s after the record start
T_ISO = 75.0                                    # isolated source of C3
DTAUS = (0.10, 0.25, 0.50, 1.00)


def u_arm(i):
    return int.from_bytes(hashlib.sha256(f"{i}|arm-s-v1".encode()).digest()[:8], "little") / 2 ** 64


def sources():
    ev = [r for r in csv.DictReader(open(ROOT / "data/manifests/d3_ridgecrest_2019/isolated_events.tsv"), delimiter="\t")
          if r["split"] == "v3" and u_arm(r["scsn_id"]) < 0.5]
    day = [r for r in ev if DAY.timestamp() <= float(r["origin_utc_epoch"]) < DAY.timestamp() + 86400]
    return sorted(day, key=lambda r: u_arm(r["scsn_id"]))


def all_day_origins():
    out = []
    for r in csv.DictReader(open(ROOT / "data/manifests/d3_ridgecrest_2019/isolated_events.tsv"), delimiter="\t"):
        out.append(float(r["origin_utc_epoch"]))
    return out


def fetch(work):
    raw = work / "raw"; raw.mkdir(parents=True, exist_ok=True)
    for s in RI.STATIONS:
        for ch in ("HHE", "HHN", "HHZ"):
            k = RI.day_key(DAY, s, ch)
            p = raw / Path(k).name
            if not p.exists():
                try:
                    p.write_bytes(RI._get(f"{RI.BUCKET}/{k}"))
                except Exception as ex:
                    print("missing", k, ex)
    print("fetched", len(list(raw.iterdir())))


def egf(work, e, codes):
    """EGF window [t - PRE, t + POST] (ns, 3, m) tapered, or None if a station lacks data."""
    t = float(e["origin_utc_epoch"])
    x = []
    for s in codes:
        a = RI.load_station(work, DAY, s, t - PRE, t + POST)
        if a is None:
            return None
        x.append(a - a.mean(-1, keepdims=True))
    from ttmt.synth.inject import _taper
    w = np.array(x)
    return w * _taper(w.shape[-1], FS, TAPER)[None, None]


def place(w, n, t_rel):
    from ttmt.synth.inject import _shift
    i0 = int(np.floor(t_rel * FS)); frac = t_rel * FS - i0
    w = _shift(w, FS, frac / FS)
    out = np.zeros((w.shape[0], 3, n))
    j0, j1 = max(i0, 0), min(i0 + w.shape[-1], n)
    out[:, :, j0:j1] = w[:, :, j0 - i0:j1 - i0]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["fetch", "run", "clean"])
    ap.add_argument("--work", required=True)
    ap.add_argument("--no-picker", action="store_true")
    a = ap.parse_args()
    work = Path(a.work)
    if a.stage == "fetch":
        return fetch(work)
    if a.stage == "clean":
        for p in (work / "raw").iterdir():
            p.unlink()
        return
    import dataclasses
    from ttmt import datasets as DS
    from ttmt.atlas.schema import Detections
    from ttmt.p1.arm_d import ArmD
    from ttmt.p1.arm_s import ArmS, ArmSConfig
    from ttmt.synth.realdata import pred_model
    rng = np.random.default_rng(SEED)
    centre = DS.RIDGECREST.frame()
    src = sources()
    # stations: the first K of RI.STATIONS with complete data for every source used and the noise windows
    t0s = [float(e["origin_utc_epoch"]) for e in src]
    codes = []
    for s in RI.STATIONS:
        ok = all(RI.load_station(work, DAY, s, t - PRE, t + POST) is not None for t in t0s[:NT + 2 * NPAIR + 2 * NT])
        if ok:
            codes.append(s)
        if len(codes) == K:
            break
    print(f"day {DAY.date()}; cal sources that day {len(src)}; stations {codes}", flush=True)
    if len(codes) < K:
        raise SystemExit("fewer than K complete stations")
    STA, _sens = DS.RIDGECREST.stations(codes, centre)
    quiet = RI and [q for q in __import__("numpy").arange(0, 86400 - LEN, LEN) + DAY.timestamp()
                    if not any(q - 60 <= t <= q + LEN + 60 for t in all_day_origins())]
    quiet = [q for q in quiet if all(RI.load_station(work, DAY, s, q, q + LEN) is not None for s in codes)]
    rng.shuffle(quiet)
    print(f"quiet complete noise windows: {len(quiet)}", flush=True)
    n = int(LEN * FS)
    W = {e["scsn_id"]: egf(work, e, codes) for e in src}
    src = [e for e in src if W[e["scsn_id"]] is not None]
    xyz = {e["scsn_id"]: np.r_[DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre), float(e["depth_km"])]
           for e in src}
    targets, rest = src[:NT], src[NT:]
    arm_d = ArmD(STA, pred_model("ridgecrest_2019"))
    model = None
    if not a.no_picker:
        import seisbench.models as sbm
        model = sbm.PhaseNet.from_pretrained("original")

    def probs(raw, t0):
        if model is None:
            return np.zeros((K, 10, 2)), 1.0, t0
        sys.path.insert(0, str(ROOT / "experiments/exploratory/V3-GEN-REALISM"))
        import run as V3
        P = V3.phasenet_probs(model, [raw], [t0], codes)
        dt = next(iter(P.values()))[2]; t0p = min(v[1] for v in P.values())
        m = max(len(v[0]) for v in P.values())
        pr = np.zeros((K, m, 2))
        for i, c in enumerate(codes):
            for b, ph in enumerate("PS"):
                d, ts, _ = P[(f"{c[:4]}0", ph)]
                k0 = int(round((ts - t0p) / dt)); pr[i, k0:k0 + len(d), b] = d[:m - k0]
        return pr, dt, t0p

    arms = {"K2-null": ArmSConfig(varpro=True, reacquire=6, polish=3),
            "K2-A2": ArmSConfig(varpro=True, reacquire=6, polish=3, shape_null=True)}
    qi = iter(quiet)
    scenes = []
    for k, e in enumerate(targets):
        scenes.append(("C1", [(e, T_ORIG)], 0))
        sec = rest[(2 * k) % len(rest)]; iso = rest[(2 * k + 1) % len(rest)]
        scenes.append(("C3", [(e, T_ORIG), (sec, T_ORIG + rng.uniform(0.1, 1.0)), (iso, T_ISO)], 0))
    for k in range(NPAIR):
        e1, e2 = rest[(2 * k) % len(rest)], targets[k]
        scenes.append((f"pair{DTAUS[k % 4]:.2f}", [(e1, T_ORIG), (e2, T_ORIG + DTAUS[k % 4])], None))
    rows = []
    for kind, parts, j in scenes:
        q0 = next(qi)
        noise = np.array([RI.load_station(work, DAY, s, q0, q0 + LEN) for s in codes])
        noise -= noise.mean(-1, keepdims=True)
        raw = noise + sum(place(W[e["scsn_id"]], n, t - PRE) for e, t in parts)
        pr, dtp, t0p = probs(raw, 0.0)
        if kind.startswith("pair"):        # the comparator saw ONE event: seed at the first member
            det = Detections([T_ORIG], [xyz[parts[0][0]["scsn_id"]]], [1.0])
        else:
            det = Detections([t for _e, t in parts], [xyz[e["scsn_id"]] for e, _t in parts], np.ones(len(parts)))
        for name, cfg in arms.items():
            t1 = time.time()
            out = ArmS(arm_d, cfg).run(raw, 0.0, pr, dtp, t0p, det)
            g = out.meta["tests"][0]
            rows.append(dict(kind=kind, arm=name, gain=g["gain"], split=g["split"], sec=round(time.time() - t1, 1)))
            print(json.dumps(rows[-1]), flush=True)
    for name in arms:
        for cls in ("C1", "C3"):
            r = [x for x in rows if x["arm"] == name and x["kind"] == cls]
            g = [x["gain"] for x in r if x["gain"] is not None]
            print(f"{name} {cls}: splits {sum(x['split'] for x in r)}/{len(r)}; gain median"
                  f" {np.median(g) if g else float('nan'):.1f}, 95th pct {np.percentile(g, 95) if g else float('nan'):.1f}")
        r = [x for x in rows if x["arm"] == name and x["kind"].startswith("pair")]
        print(f"{name} pairs: splits {sum(x['split'] for x in r)}/{len(r)}; mean seconds per test"
              f" {np.mean([x['sec'] for x in rows if x['arm'] == name]):.1f}")


if __name__ == "__main__":
    main()
