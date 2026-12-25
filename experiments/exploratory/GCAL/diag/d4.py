import sys, numpy as np
import importlib.util
sys.path.insert(0, __import__('os').path.dirname(__file__)); from d1lib import *
rng = np.random.default_rng(20261225)
def rand_mt(): return rng.normal(size=6)
for sid in SETS:
    man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA)
    S = list(src); n = len(S); X = [src[s][0][0] for s in S]
    G = [OP["ray_fs"](x, STA, model) for x in X]
    cstar = np.repeat(np.exp(rng.normal(0, 0.7, 2 * ns)) * rng.choice([-1, 1], 2 * ns, p=[.15, .85]), 3)
    def run(cal_same_mt, with_gain, noise=0.0):
        out = []
        for j in range(n):
            tr = [k for k in range(n) if k != j]
            m0 = rand_mt()
            gs = []
            for k in tr:
                m = m0 if cal_same_mt else rand_mt()
                v = (cstar if with_gain else 1) * (G[k] @ m); v = v + noise * np.linalg.norm(v) / np.sqrt(v.size) * rng.normal(size=v.size)
                gs.append(v / np.linalg.norm(v))
            c = fit_gains([G[k] for k in tr], gs, ns)
            vt = (cstar if with_gain else 1) * (G[j] @ rand_mt()); vt /= np.linalg.norm(vt)
            out.append((f(basis(G[j]), vt), f(basis(c[:, None] * G[j]), vt)))
        o = np.array(out); return np.median(o, 0), o.min(0)
    print(sid)
    for name, a in [("+ control: true gains, diverse MTs", (False, True)), ("- control: no gains, diverse MTs", (False, False)),
                    ("risk: true gains, calibration all one MT", (True, True)), ("risk: no gains, calibration all one MT", (True, False)),
                    ("true gains, diverse MTs, 30% noise", (False, True, 0.3))]:
        med, mn = run(*a)
        print(f"  {name:45s} f without/with learned gains: median {med[0]:.2f} -> {med[1]:.2f}  (min {mn[0]:.2f} -> {mn[1]:.2f})")
