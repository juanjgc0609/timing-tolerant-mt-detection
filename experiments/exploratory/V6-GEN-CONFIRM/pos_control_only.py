"""V6 Hi-net: read ONLY the positive control (real and pos arms; inj and neg rows are never loaded into the table) and
decide whether its failure is compatible with chance at Hi-net's size. Rule written before reading (review of
2680a83): for every judged cell (phase x band, >= 10 blocks) the reference is a set of Ridgecrest V6 draws with the
SAME number of blocks in that cell (events drawn in random order, their blocks of the cell taken until the count is
reached, so the event clustering is kept), and |d f_an_w| is referred to draws of the same number of events. Each
statistic (|d_rate| and |log sd ratio| per cell, |d f_an_w|) is compared with its (1 - 0.01 / k) quantile over 5000
draws, k = number of statistics (Bonferroni: family error about 1 %). All within -> "compatible with chance at this
size"; any above -> "not explained by size: audit the Hi-net implementation".
Rule control (rule 40): the same check is run on the target's own pos arm with two injected defects, 30 % of the pos
picks removed and N(0, 0.10 s) added to the pos residuals; each must come out ABOVE, or the verdict is void.
Reference (already used Ridgecrest data, real and pos arms only): out/pos_ref_ridgecrest.json (pos_control_ref.py).

    python experiments/exploratory/V6-GEN-CONFIRM/pos_control_only.py --dir C:/Users/juanj/ttmt/v3_hinet/v6 --net hinet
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
BANDS = V3.BAND_NAMES


def blocks(W, net):
    """real/pos analyst-referenced blocks: dict cell -> list of (event, pk_real, res_real, pk_pos, res_pos); fan per
    event (real, pos). inj and neg rows are skipped while reading."""
    d = json.load(open(W / f"v6_picks_{net}.json")); rec = json.load(open(W / f"v6_snr_{net}.json"))["rec"]
    B = {}
    for r in d["rows"]:
        if r["arm"] not in ("real", "pos") or r["id"] not in rec:
            continue
        e = rec[r["id"]]; k = e["codes"].index(r["sta"]); j = "PS".index(r["ph"])
        if not e["an_real"][k][j]:
            continue
        B.setdefault((r["id"], r["sta"], r["ph"]), {})[r["arm"]] = r
    cells = {}
    for (i_, s, p), v in B.items():
        if "real" not in v or "pos" not in v or v["real"]["snr"] is None or not np.isfinite(v["real"]["snr"]):
            continue
        b = BANDS[int(np.digitize(v["real"]["snr"], [5.0, 15.0], right=True))]
        res = lambda x: np.nan if x["res"] is None else x["res"]
        cells.setdefault(f"{p} {b}", []).append((i_, bool(v["real"]["picked"]), res(v["real"]),
                                                  bool(v["pos"]["picked"]), res(v["pos"])))
    fan = {e["id"]: (e["fan_real"], e["fan_pos"]) for e in d["events"]}
    return cells, fan


def cell_stats(rows):
    a = np.array([(r[1], r[2], r[3], r[4]) for r in rows], float)
    rate = a[:, 2].mean() - a[:, 0].mean()
    sr = V3._rsd(a[a[:, 0] > 0, 1]); sp = V3._rsd(a[a[:, 2] > 0, 3])
    return abs(rate), (abs(np.log(sp / sr)) if sr > 0 and sp > 0 else np.nan)


def fan_stat(fan, ids):
    f = np.array([fan[i] for i in ids], float)
    return abs(np.nanmedian(f[:, 1]) - np.nanmedian(f[:, 0]))


def verdict(cells, fan, ref, rng, draws=5000, label=""):
    jud = {c: v for c, v in cells.items() if len(v) >= V3.MIN_CELL}
    k = 2 * len(jud) + 1
    q = 1 - 0.01 / k
    out, ok = [], True
    rc, rfan = ref["cells"], ref["fan"]
    by_ev = {c: {} for c in rc}
    for c, rows in rc.items():
        for r in rows:
            by_ev[c].setdefault(r[0], []).append(r)
    ev_ids = list(rfan)
    for c, rows in sorted(jud.items()):
        n = len(rows)
        x = cell_stats(rows)
        evs = list(by_ev.get(c, {}))
        S = []
        for _ in range(draws):
            take = []
            for i in rng.permutation(len(evs)):
                take += by_ev[c][evs[i]]
                if len(take) >= n:
                    break
            S.append(cell_stats(take[:n]))
        S = np.array(S, float)
        lim = np.nanquantile(S, q, axis=0)
        for nm, v, l in zip(("|d_rate|", "|log sd ratio|"), x, lim):
            above = np.isfinite(v) and v > l
            ok &= not above
            out.append(f"  {label}{c:7} n {n:4d} {nm:15} {v:.3f} vs q{q:.4f} {l:.3f} {'ABOVE' if above else 'within'}")
    n_ev = len(fan)
    v = fan_stat(fan, list(fan))
    S = [fan_stat(rfan, list(rng.choice(ev_ids, n_ev, replace=False))) for _ in range(draws)]
    l = float(np.nanquantile(S, q)); above = v > l; ok &= not above
    out.append(f"  {label}f_an_w  events {n_ev} |d f| {v:.3f} vs q{q:.4f} {l:.3f} {'ABOVE' if above else 'within'}")
    return ok, out


def defects(cells, fan, rng):
    """two known defects injected into the pos arm of the target's own blocks."""
    drop = {c: [(r[0], r[1], r[2], r[3] and rng.random() > 0.30, r[4]) for r in rows] for c, rows in cells.items()}
    jit = {c: [(r[0], r[1], r[2], r[3], r[4] + rng.normal(0, 0.10) if np.isfinite(r[4]) else r[4]) for r in rows]
           for c, rows in cells.items()}
    return [("30 % of pos picks removed", drop, fan), ("N(0, 0.10 s) added to pos residuals", jit, fan)]


def main(a):
    rng = np.random.default_rng(20261236)
    ref = json.load(open(HERE / "out" / "pos_ref_ridgecrest.json"))
    cells, fan = blocks(Path(a.dir), a.net)
    ok, lines = verdict(cells, fan, ref, rng)
    print(f"{a.net}: positive control only (real and pos arms), {len(fan)} events; reference Ridgecrest V6")
    print("\n".join(lines))
    ctrl = True
    for name, c2, f2 in defects(cells, fan, rng):
        ok2, l2 = verdict(c2, f2, ref, rng, draws=2000, label="defect ")
        print(f"rule control, {name}: {'ABOVE (caught)' if not ok2 else 'NOT CAUGHT'}")
        ctrl &= not ok2
    if not ctrl:
        print("verdict: VOID (the rule did not catch an injected defect)")
    else:
        print("verdict:", "compatible with chance at this size" if ok else "not explained by size: audit the implementation")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True); ap.add_argument("--net", default="hinet")
    main(ap.parse_args())
