"""V6 Hi-net: print ONLY the positive control (pos arm against the real arm), never the sealed measures (inj, neg).
Decides whether the failed control is compatible with chance at this n (path 1 of the proposal, result.md). Rule
written before reading: three summaries of the control, the largest |d_rate| over judged cells, the largest
|log sd ratio| over judged cells, and |d f_an_w|, are each compared with the 99th percentile of the same summary in
1000 Ridgecrest V6 subsamples of the same number of events (pos_control_n.py, where the implementation works).
All three at or below their 99th percentile -> "compatible with chance at this n"; any above -> "not explained by n:
implementation audit of the Hi-net path before anything else".

    python experiments/exploratory/V6-GEN-CONFIRM/pos_control_only.py --hinet C:/Users/juanj/ttmt/v3_hinet/v6 --ref-quantiles q.json
    python experiments/exploratory/V6-GEN-CONFIRM/pos_control_only.py --ridgecrest /home/user/v6work --n 72 --out q.json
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


def pos_table(W, net):
    d = json.load(open(W / f"v6_picks_{net}.json")); rec = json.load(open(W / f"v6_snr_{net}.json"))["rec"]

    def keep(r):                                        # real and pos arms only: inj and neg rows are never loaded
        if r["arm"] not in ("real", "pos"):
            return False
        e = rec.get(r["id"])
        if e is None:
            return False
        return bool(e["an_real"][e["codes"].index(r["sta"])]["PS".index(r["ph"])])
    rows = [r for r in d["rows"] if keep(r)]
    ev = [dict(e, **{f"fan_{a}": e[f"fan_{a}"] if a in ("real", "pos") else np.nan for a in V3.ARMS}) for e in d["events"]]
    return V3.table(rows, ev), len(ev)


def summary(T, sel=None):
    st, f = V3.stats(T, "pos", sel)
    jud = [v for v in st.values() if v["n"] >= V3.MIN_CELL]
    r = max([abs(v["d_rate"]) for v in jud] or [0.0])
    s = max([abs(np.log(v["ratio"])) for v in jud if np.isfinite(v["ratio"]) and v["ratio"] > 0] or [0.0])
    return np.array([r, s, abs(f["d"])]), st, f


def main(a):
    if a.ridgecrest:
        T, m = pos_table(Path(a.ridgecrest), "ridgecrest")
        rng = np.random.default_rng(20261235)
        S = np.array([summary(T, rng.choice(m, a.n, replace=False))[0] for _ in range(1000)])
        q = dict(n=a.n, p99=np.quantile(S, 0.99, axis=0).tolist())
        json.dump(q, open(a.out, "w")); print("reference 99th percentiles (max|d_rate|, max|log ratio|, |d f|):", q)
        return
    T, m = pos_table(Path(a.hinet), "hinet")
    q = json.load(open(a.ref_quantiles))
    x, st, f = summary(T)
    print(f"Hi-net positive control only ({m} events; reference n {q['n']}):")
    for k, v in st.items():
        print(f"  {k}: n {v['n']}, d_rate {v['d_rate']:+.3f}, sd ratio {v['ratio']:.2f}"
              + ("" if v["n"] >= V3.MIN_CELL else " (not judged)"))
    print(f"  f_an_w pos - real {f['d']:+.3f}")
    names = ("max|d_rate|", "max|log sd ratio|", "|d f_an_w|")
    for nm, v, p in zip(names, x, q["p99"]):
        print(f"  {nm} {v:.3f} vs reference p99 {p:.3f} -> {'within' if v <= p else 'ABOVE'}")
    print("verdict:", "compatible with chance at this n" if np.all(x <= np.array(q["p99"])) else
          "not explained by n: audit the Hi-net implementation")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ridgecrest"); ap.add_argument("--n", type=int, default=72); ap.add_argument("--out")
    ap.add_argument("--hinet"); ap.add_argument("--ref-quantiles")
    main(ap.parse_args())
