import sys, json, glob, numpy as np, importlib.util
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from d1lib import *
spec = importlib.util.spec_from_file_location('n1', N1_PATH); n1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(n1)
sid = "ss_ridgecrest_2019_egf_v1"
man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA)
V = {}
for s, L in src.items():
    for x, g, d, e in L:
        if np.count_nonzero(g) < np.count_nonzero(L[0][1]): continue
        lab = d["meta"]["label"]
        sig = np.load(f"{W}/{sid}/sig_{lab}.npz"); sig = sig[sig.files[0]].astype(float)
        R = n1.matched(n1.pre16(sig))
        arr = np.array(d["arr_t_obs"][e], dtype=float)
        # isolate: zero other events? noise-free sig contains other targets; read at this event only
        v = n1.read_at_best(R, arr, d["t0"]).reshape(-1)
        V[s] = (x, v / np.linalg.norm(v)); break
S = list(V); n = len(S)
print("sources with v:", n)
for kind in ("straight", "ray", "ray_fs"):
    Gs = [OP[kind](V[s][0], STA, model) for s in S]; vs = [V[s][1] for s in S]
    base = [f(basis(G), v) for G, v in zip(Gs, vs)]
    loo = []; loo3 = []
    for j in range(n):
        tr = [k for k in range(n) if k != j]
        c = fit_gains([Gs[k] for k in tr], [vs[k] for k in tr], ns); loo.append(f(basis(c[:, None] * Gs[j]), vs[j]))
        c = fit_gains([Gs[k] for k in tr], [vs[k] for k in tr], ns, per_comp=True); loo3.append(f(basis(c[:, None] * Gs[j]), vs[j]))
    print(f"  {kind:8s} operating-band read v (noise-free, true arrivals): median f {np.median(base):.2f} | LOO gains {np.median(loo):.2f} | LOO per comp {np.median(loo3):.2f}")
