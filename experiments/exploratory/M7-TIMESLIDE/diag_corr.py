"""Cross-station correlation of the matched-filtered noise of 101231 (eligible slots), zero lag and max over +-2 s."""
import json, sys, numpy as np
sys.path[:0] = ["code"]
from task1o_consistent import matched
d = sys.argv[1]
X = np.load(d + "/noise.npy", mmap_mode="r"); m = json.load(open(d + "/meta.json"))
NT = int(round(m["slot_s"] * 16)); el = m["eligible"]
rng = np.random.default_rng(5); sl = rng.choice(el, size=min(300, len(el)), replace=False)
ns = X.shape[0]; z0, zm = [], []
L = 32
for s in sl:
    MF, sd = matched(np.asarray(X[:, :, s*NT:(s+1)*NT], float)); MF = MF[:, :, 64:-64]
    for c in range(3):
        Y = MF[:, c]; Y = (Y - Y.mean(1, keepdims=True)) / Y.std(1, keepdims=True)
        for i in range(ns):
            for j in range(i+1, ns):
                z0.append(np.mean(Y[i]*Y[j]))
                cc = [np.mean(Y[i, L:-L]*Y[j, L+k:Y.shape[1]-L+k]) for k in range(-L, L+1, 2)]
                zm.append(np.max(np.abs(cc)))
z0 = np.array(z0); zm = np.array(zm)
print(f"{d}: slots {len(sl)}, pairs x comps x slots {len(z0)}")
print(f"zero-lag corr: mean {z0.mean():+.4f} (se {z0.std()/np.sqrt(len(z0)):.4f}), median {np.median(z0):+.4f}, |corr| 95th pct {np.quantile(np.abs(z0),.95):.3f}")
print(f"max |corr| over +-2 s: mean {zm.mean():.3f}")
