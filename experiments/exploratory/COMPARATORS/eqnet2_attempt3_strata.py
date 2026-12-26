"""Rule-39 reading of amendment 7b attempt 3 (descriptive, from the stored rows; no new score): d and the positive
control's d by the distance from each target to its nearest other target of the same record. Usage: python this.py"""
import json
from pathlib import Path
import numpy as np

R = json.load(open(Path(__file__).resolve().parent / "eqnet2_same_context_attempt3_out.json"))
for s in R:
    rows, by = s["rows"], {}
    for r in rows:
        by.setdefault(r["label"], []).append(r)
    nn = []
    for rs in by.values():
        t = np.array([r["t"] for r in rs])
        for r in rs:
            o = np.abs(t - r["t"])
            o = o[o > 0]
            nn.append(o.min() if o.size else np.inf)
    nn = np.array([nn[[id(x) for rs in by.values() for x in rs].index(id(r))] for r in rows])
    A = lambda k: np.array([r[k] for r in rows])
    d, dp = A("near") - A("ref"), A("pos_near") - A("pos_ref")
    print(s["set_id"], "targets", len(rows))
    for lo, hi in [(0, 1), (1, 3), (3, 6), (6, np.inf)]:
        m = (nn >= lo) & (nn < hi)
        if m.any():
            print(f"  nearest other target in [{lo}, {hi}) s: n {m.sum():3d}, median d {np.median(d[m]):+.3f}, "
                  f"positive d {np.median(dp[m]):+.3f} (pos_near {np.median(A('pos_near')[m]):.3f}, "
                  f"pos_ref {np.median(A('pos_ref')[m]):.3f}), near {np.median(A('near')[m]):.3f}, "
                  f"ref {np.median(A('ref')[m]):.3f}")
