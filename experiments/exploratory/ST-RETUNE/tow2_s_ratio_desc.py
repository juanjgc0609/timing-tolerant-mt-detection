"""Descriptive companion of `tow2_s_term.py terms` (review of e6eaf91; changes no rule): quantiles 10/50/90 of TOW2's
observed / model S - P ratio over its S picks with a P pick of the same event, and the median S residual with the
windows [0.9, 1.4], [0.8, 1.6] (the rule) and [0.7, 2.0]. Usage: python tow2_s_ratio_desc.py <scedc_dir>"""
import csv, importlib.util, json, os, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("tow2", HERE / "tow2_s_term.py")
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)


def main(d):
    from ttmt.associate.velocity import Velocity1D
    reg = json.load(open(M.REG))
    codes = reg["codes"]
    depth = {e["evid"]: float(e["depth_km"]) for e in csv.DictReader(open(os.path.join(d, "events.csv")))}
    res = M.residuals(codes, Velocity1D.hadley_kanamori(), csv.DictReader(open(os.path.join(d, "picks.csv"))), depth)
    p, s = res[codes.index("TOW2")]
    tp = {}
    for ev, _x, t, _tt in p:
        tp[ev] = min(t, tp.get(ev, np.inf))
    rows = [((ts - tp[ev]) / (tt[1] - tt[0]), x) for ev, x, ts, tt in s if ev in tp]
    r, x = np.array(rows).T
    print(f"TOW2 S picks {len(s)}, with a P pick of the same event {len(r)}")
    print("ratio quantiles 10/50/90: " + " / ".join(f"{q:.3f}" for q in np.quantile(r, [0.1, 0.5, 0.9])))
    for lo, hi in [(0.9, 1.4), (0.8, 1.6), (0.7, 2.0)]:
        k = (r >= lo) & (r <= hi)
        print(f"window [{lo}, {hi}]: n {k.sum()}, median S residual {np.median(x[k]):+.4f} s")


if __name__ == "__main__":
    main(sys.argv[1])
