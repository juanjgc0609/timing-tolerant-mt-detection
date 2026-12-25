import sys, numpy as np
import importlib.util
sys.path.insert(0, __import__('os').path.dirname(__file__)); from d1lib import *
for sid in SETS:
    man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA)
    S = list(src); X = np.array([src[s][0][0] for s in S])
    D = np.linalg.norm(X[:, None] - X[None], axis=-1); np.fill_diagonal(D, np.inf)
    print(sid, "nearest-neighbour distance km:", np.round(D.min(1), 1), "epicentral dists to stations km (median):", np.round(np.median(np.hypot(*(STA[:, :2][None]-X[:, None, :2]).transpose(2,0,1)),1),1))
    for kind in ("straight", "ray", "ray_fs"):
        rows = []
        Gall = []; gall = []
        for s in S:
            x, g = src[s][0][:2]; G = OP[kind](x, STA, model); Gall.append(G); gall.append(g)
            base = f(basis(G), g)
            # (a) free P/S ratio per event
            best = max(f(basis(np.vstack([G[:3*ns], a * G[3*ns:]])), g) for a in np.geomspace(0.05, 20, 81))
            # (c) free signs oracle (alternating, 20 restarts)
            bs = sign_oracle(G, g, ns)
            # (b) per-station-phase gain oracle (any sign) per event: = per-arrival scalar times MT-pred
            ga = gain_oracle([G], [g], ns)[0]
            rows.append((base, best, bs, ga))
        r = np.array(rows)
        # LOO station-phase gains from the other events
        loo = []; loo3 = []
        for j in range(len(S)):
            tr = [k for k in range(len(S)) if k != j]
            c = fit_gains([Gall[k] for k in tr], [gall[k] for k in tr], ns, per_comp=False)
            loo.append(f(basis(c[:, None] * Gall[j]), gall[j]))
            c3 = fit_gains([Gall[k] for k in tr], [gall[k] for k in tr], ns, per_comp=True)
            loo3.append(f(basis(c3[:, None] * Gall[j]), gall[j]))
        print(f"  {kind:8s} median f: G {np.median(r[:,0]):.2f} | +P/S ratio(oracle) {np.median(r[:,1]):.2f} | signs(oracle) {np.median(r[:,2]):.2f}"
              f" | station-phase gains: oracle-per-event {np.median(r[:,3]):.2f}, LOO {np.median(loo):.2f}, LOO per comp {np.median(loo3):.2f}")
