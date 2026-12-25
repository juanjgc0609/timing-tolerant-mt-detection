import sys, numpy as np
import importlib.util
sys.path.insert(0, __import__('os').path.dirname(__file__)); from d1lib import *
from scipy.stats import chi2
q = lambda d: chi2.ppf(0.999, d)
for sid in SETS:
    man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA)
    S = list(src); n = len(S)
    G = {k: [OP[k](src[s][0][0], STA, model) for s in S] for k in ("ray", "ray_fs")}
    g = [src[s][0][1] for s in S]
    res = {}
    def add(k, fval, d): res.setdefault(k, []).append((fval, fval * q(6) / q(d)))
    for j in range(n):
        tr = [k for k in range(n) if k != j]
        for kind in ("ray", "ray_fs"):
            add(f"{kind}", f(basis(G[kind][j]), g[j]), 6)
            c = fit_gains([G[kind][k] for k in tr], [g[k] for k in tr], ns)
            Gc = c[:, None] * G[kind][j]
            add(f"{kind}+gains", f(basis(Gc), g[j]), 6)
            c3 = fit_gains([G[kind][k] for k in tr], [g[k] for k in tr], ns, per_comp=True)
            add(f"{kind}+gains3", f(basis(c3[:, None] * G[kind][j]), g[j]), 6)
        A = np.array([g[k] for k in tr]).T
        U = np.linalg.svd(A, full_matrices=False)[0]
        for kk in (1, 2, 3, 6):
            if kk <= len(tr): add(f"empirical k={kk}", f(U[:, :kk], g[j]), kk)
        c = fit_gains([G["ray_fs"][k] for k in tr], [g[k] for k in tr], ns)
        Gc = c[:, None] * G["ray_fs"][j]
        for kk in (1, 2):
            B = basis(np.hstack([Gc, U[:, :kk]])); add(f"ray_fs+gains ∪ emp k={kk}", f(B, g[j]), B.shape[1])
        # nearest neighbour as single template (EGF of nearest event)
        X = np.array([src[S[k]][0][0] for k in tr]); dn = np.linalg.norm(X - src[S[j]][0][0], axis=1)
        t = g[tr[int(np.argmin(dn))]]; add("nearest EGF (k=1)", float((t @ g[j]) ** 2), 1)
    print(sid, f"n={n} events, leave-one-event-out; columns: median f, median f·q6/qd (noise-threshold-adjusted proxy), min f")
    for k, v in res.items():
        v = np.array(v); print(f"  {k:28s} {np.median(v[:,0]):.2f}  {np.median(v[:,1]):.2f}  min {v[:,0].min():.2f}")
