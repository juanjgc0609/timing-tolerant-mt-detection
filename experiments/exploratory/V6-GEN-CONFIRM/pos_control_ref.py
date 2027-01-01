"""Reference for pos_control_only.py, from the Ridgecrest V6 run (already used data; real and pos arms only):
out/pos_ref_ridgecrest.json. Also (a) the stand-in check of the rule on Ridgecrest subsamples sized as Hi-net
(72 events, each block kept with probability 7/11: about 14 station-phase blocks per event), clean and with the two injected defects, and (b) the chance that the
1-D reference-bias control fails (|difference| > 0.03) at Hi-net's block counts (P: 17 real, 44 injected; S: 39, 52)
when the implementation works, from the Ridgecrest --ref model run.

    python experiments/exploratory/V6-GEN-CONFIRM/pos_control_ref.py --work /home/user/v6work > experiments/exploratory/V6-GEN-CONFIRM/out/pos_control_ref.txt
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

OBS = {"P": 0.045, "S": 0.019}                  # Hi-net bias differences (report, 2026-12-27)

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("pco", HERE / "pos_control_only.py")
PC = importlib.util.module_from_spec(spec); spec.loader.exec_module(PC)


def main(a):
    W = Path(a.work)
    if a.bias_only:
        return bias(W, np.random.default_rng(20261237))
    cells, fan = PC.blocks(W, "ridgecrest")
    clean = lambda rows: [[r[0], r[1], None if not np.isfinite(r[2]) else r[2], r[3], None if not np.isfinite(r[4]) else r[4]] for r in rows]
    ref = dict(cells={c: clean(v) for c, v in cells.items()}, fan={k: list(v) for k, v in fan.items()})
    json.dump(ref, open(HERE / "out" / "pos_ref_ridgecrest.json", "w"))
    ref = json.load(open(HERE / "out" / "pos_ref_ridgecrest.json"))
    ref["cells"] = {c: [(r[0], r[1], np.nan if r[2] is None else r[2], r[3], np.nan if r[4] is None else r[4])
                        for r in v] for c, v in ref["cells"].items()}
    print(f"reference written: {len(fan)} events, cells " + ", ".join(f"{c} {len(v)}" for c, v in sorted(cells.items())))
    # (a) stand-in: Ridgecrest subsamples of 72 events keeping ~14 station-phase blocks per event (7 of the stations)
    rng = np.random.default_rng(20261237)
    ids = list(fan)
    res = {"clean": [], "drop": [], "jitter": []}
    for t in range(a.trials):
        ev = set(rng.choice(ids, 72, replace=False))
        sub = {c: [r for r in rows if r[0] in ev and rng.random() < 7 / 11] for c, rows in cells.items()}
        sf = {k: fan[k] for k in ev}
        ok, _ = PC.verdict(sub, sf, ref, rng, draws=a.draws)
        res["clean"].append(ok)
        for name, c2, f2 in PC.defects(sub, sf, rng):
            ok2, _ = PC.verdict(c2, f2, ref, rng, draws=a.draws)
            res["drop" if "removed" in name else "jitter"].append(not ok2)
    print(f"(a) stand-in, {a.trials} Ridgecrest subsamples sized as Hi-net: clean judged compatible "
          f"{np.mean(res['clean']):.2f}; defect caught: 30 % picks removed {np.mean(res['drop']):.2f}, "
          f"N(0, 0.10 s) residual jitter {np.mean(res['jitter']):.2f}")
    bias(W, rng)


def bias(W, rng):
    """(b) bias control at Hi-net's counts."""
    d = json.load(open(W / "v6_picks_ridgecrest.json")); rec = json.load(open(W / "v6_snr_ridgecrest.json"))["rec"]
    db = {(r["id"], r["sta"], r["ph"], r["arm"]): r["picked"] for r in json.load(open(W / "v6_picks_ridgecrest_refmodel.json"))["rows"]}
    for ph, nr, ni in (("P", 17, 44), ("S", 39, 52)):
        dd = {"real": [], "inj": []}
        for r in d["rows"]:
            if r["ph"] != ph or r["arm"] not in dd or r["id"] not in rec:
                continue
            e = rec[r["id"]]; k = e["codes"].index(r["sta"]); j = "PS".index(ph)
            snr = e["snr_inj"][k] if r["arm"] == "inj" else e["snr_real"][k]
            if e["an_real"][k][j] and e["an_inj"][k][j] and snr <= 5 and (r["id"], r["sta"], ph, r["arm"]) in db:
                dd[r["arm"]].append(int(r["picked"]) - int(db[(r["id"], r["sta"], ph, r["arm"])]))
        R_, I_ = np.array(dd["real"]), np.array(dd["inj"])
        diffs = np.array([rng.choice(R_, nr, replace=False).mean() - rng.choice(I_, ni, replace=False).mean()
                          for _ in range(20000)])
        print(f"(b) 1-D bias control {ph}: Ridgecrest blocks real {len(R_)} inj {len(I_)}; at Hi-net counts "
              f"({nr}, {ni}) P(|difference| > 0.03) = {np.mean(np.abs(diffs) > 0.03):.3f}; "
              f"P(|difference| >= observed Hi-net {OBS[ph]:.3f}) = {np.mean(np.abs(diffs) >= OBS[ph] - 1e-12):.3f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--trials", type=int, default=100)
    ap.add_argument("--draws", type=int, default=500)
    ap.add_argument("--bias-only", action="store_true")
    main(ap.parse_args())
