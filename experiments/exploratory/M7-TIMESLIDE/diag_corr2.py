"""M7-TIMESLIDE review follow-up: is the excess |corr| of 101231 over the i.i.d. day spectral or coherent?
Same statistics as diag_corr.py on the same 300 slots (seed 5), for (a) the real pairs and (b) a surrogate where
station j is read at another random noise slot (same spectrum, no coherence; seed 6). Standard error of the signed
mean by a bootstrap over slots (500 draws)."""
import json, sys, numpy as np
sys.path[:0] = ["code"]
from task1o_consistent import matched
d = sys.argv[1]
X = np.load(d + "/noise.npy", mmap_mode="r"); m = json.load(open(d + "/meta.json"))
NT = int(round(m["slot_s"] * 16)); el = m["eligible"]
sl = np.random.default_rng(5).choice(el, size=min(300, len(el)), replace=False)
r6 = np.random.default_rng(6)
ns = X.shape[0]; L = 32


def norm(s):
    MF, _ = matched(np.asarray(X[:, :, s*NT:(s+1)*NT], float)); MF = MF[:, :, 64:-64]
    return (MF - MF.mean(-1, keepdims=True)) / MF.std(-1, keepdims=True)


res = {"real": [], "surrogate": []}
for s in sl:
    Y = norm(s)
    o = [x for x in sl if x != s]
    Ys = {j: norm(int(r6.choice(o))) for j in range(ns)}
    for name in res:
        z0, zm = [], []
        for c in range(3):
            for i in range(ns):
                for j in range(i + 1, ns):
                    a, b = Y[i, c], (Y[j, c] if name == "real" else Ys[j][j, c])
                    z0.append(np.mean(a * b))
                    zm.append(max(abs(np.mean(a[L:-L] * b[L + k:len(b) - L + k])) for k in range(-L, L + 1, 2)))
        res[name].append((np.array(z0), np.array(zm)))
rb = np.random.default_rng(7)
for name, rows in res.items():
    z0 = np.concatenate([r[0] for r in rows]); zm = np.concatenate([r[1] for r in rows])
    per = np.array([r[0].mean() for r in rows])
    bs = [per[rb.integers(len(per), size=len(per))].mean() for _ in range(500)]
    print(f"{d} {name:9s}: signed mean {z0.mean():+.4f} (bootstrap se by slot {np.std(bs):.4f}), "
          f"|corr| 95th pct {np.quantile(np.abs(z0), .95):.3f}, mean max|corr| over +-2 s {zm.mean():.3f}")
