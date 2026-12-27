"""V6 Hi-net: how often does the registered positive control fail by chance at a small n when the implementation
works? Measured on the Ridgecrest V6 run (positive control passes there with 795 events): repeated draws without
replacement of n events, the registered control (V4 run.py: every judged cell |d_rate| <= 0.02 and sd ratio in
[0.9, 1.1], |d f_an_w| <= 0.02) on the analyst-referenced blocks, as run.py report. No Hi-net data is read.

    python experiments/exploratory/V6-GEN-CONFIRM/pos_control_n.py --work /home/user/v6work > experiments/exploratory/V6-GEN-CONFIRM/out/pos_control_n.txt
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v6run", HERE / "run.py")
V6 = importlib.util.module_from_spec(spec); spec.loader.exec_module(V6)
V3 = V6.V3


def main(a):
    W = Path(a.work)
    d = json.load(open(W / "v6_picks_ridgecrest.json")); rec = json.load(open(W / "v6_snr_ridgecrest.json"))["rec"]

    def analyst(r):
        e = rec.get(r["id"])
        if e is None:
            return False
        k = e["codes"].index(r["sta"]); j = "PS".index(r["ph"])
        return bool((e["an_inj"] if r["arm"] in ("inj", "neg") else e["an_real"])[k][j])
    T = V3.table([r for r in d["rows"] if analyst(r)], d["events"])
    m = len(d["events"])
    rng = np.random.default_rng(20261234)

    def check(sel):
        st, f = V3.stats(T, "pos", sel)
        jud = [v for v in st.values() if v["n"] >= V3.MIN_CELL]
        r = any(abs(v["d_rate"]) > 0.02 for v in jud)
        s = any(np.isfinite(v["ratio"]) and not 0.9 <= v["ratio"] <= 1.1 for v in jud)
        fa = abs(f["d"]) > 0.02
        return r, s, fa
    full = check(None)
    print(f"Ridgecrest V6, all {m} events: fails on rate {full[0]}, sd ratio {full[1]}, f_an_w {full[2]}")
    for n in (46, 72, 150, 300):
        res = np.array([check(rng.choice(m, n, replace=False)) for _ in range(a.draws)])
        anyf = res.any(axis=1)
        print(f"n {n:4d} events ({a.draws} draws): positive control fails {anyf.mean():.3f}; by part: rate "
              f"{res[:, 0].mean():.3f}, sd ratio {res[:, 1].mean():.3f}, f_an_w {res[:, 2].mean():.3f}")
    print("(n 72 = Hi-net targets with donor; n 46 = same number of station blocks at 11 stations as 72 events at 7)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True); ap.add_argument("--draws", type=int, default=1000)
    main(ap.parse_args())
