import sys, numpy as np, importlib.util, warnings; warnings.filterwarnings("ignore")
from d1lib import load, SETS, W, RD, N1_PATH
import ttmt.gcal as GC
from ttmt.radiation import basis
from ttmt.synth.media import first_arrival
spec = importlib.util.spec_from_file_location('n1', N1_PATH); n1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(n1)
for sid, weighted in ((SETS[0], False), (SETS[1], True)):
    man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA); S = list(src); n = len(S)
    if weighted:
        nz = np.load(f"{W}/{sid}/noise_02100.0.npz"); nz = nz[nz.files[0]].astype(float)
        w = np.tile(np.repeat(1 / n1.station_sd(n1.matched(n1.pre16(nz))), 3), 2)
    else: w = np.ones(6 * ns)
    X = [src[s][0][0] for s in S]; vs = [w * src[s][0][1] for s in S]; vs = [v / np.linalg.norm(v) for v in vs]
    D = [np.linalg.norm(STA - x, axis=1) for x in X]
    def TT(x):
        Xh = np.hypot(STA[:, 0] - x[0], STA[:, 1] - x[1]); z = max(float(x[2]), .5)
        return np.stack([first_arrival(model, z, Xh, "P")[0], first_arrival(model, z, Xh, "S")[0]])
    T = [TT(x) for x in X]
    G = {k: [w[:, None] * GC.base(k, x, STA, model) for x in X] for k in ("straight", "ray", "ray_fs")}
    res = {}
    for j in range(n):
        tr = [k for k in range(n) if k != j]
        def put(k, Gj): Q = basis(Gj); res.setdefault(k, []).append((GC.frac(Q, vs[j]), GC.top_station_share(Q, ns)))
        for k in G: put(k, G[k][j])
        Gf = G["ray_fs"]
        for lam in (0.0, 0.1, 0.3, 1.0):
            c = GC.fit_gains([Gf[k] for k in tr], [vs[k] for k in tr], ns, ridge=lam); put(f"C2 gains ridge {lam}", c[:, None] * Gf[j])
        p = GC.fit_attenuation([Gf[k] for k in tr], [vs[k] for k in tr], [D[k] for k in tr], [T[k] for k in tr])
        A = [GC.attenuation_rows(D[k], T[k], p)[:, None] * Gf[k] for k in range(n)]
        put("C3 attenuation", A[j])
        c = GC.fit_gains([A[k] for k in tr], [vs[k] for k in tr], ns, ridge=0.1); put("C4 att+gains ridge 0.1", c[:, None] * A[j])
    print(sid, "(weighted)" if weighted else "(unweighted: no Hi-net noise in the cloud)", "LOO median f | median top-station share")
    for k, v in res.items(): v = np.array(v); print(f"  {k:24s} {np.median(v[:,0]):.2f} | {np.median(v[:,1]):.2f}")
