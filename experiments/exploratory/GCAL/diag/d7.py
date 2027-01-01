import sys, numpy as np, importlib.util, itertools
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from d1lib import *
from ttmt.synth.media import first_arrival
spec = importlib.util.spec_from_file_location('n1', N1_PATH); n1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(n1)
sid = SETS[1]; man, STA, src = load(sid); model = RD.pred_model(man["dataset"]); ns = len(STA); S = list(src)
nz = np.load(f"{W}/{sid}/noise_02100.0.npz"); nz = nz[nz.files[0]].astype(float)
sd = n1.station_sd(n1.matched(n1.pre16(nz)))
w = np.tile(np.repeat(1 / sd, 3), 2)
print("relative station sd:", np.round(sd / np.median(sd), 2))
X = [src[s][0][0] for s in S]; gs = [w * src[s][0][1] for s in S]; gs = [g / np.linalg.norm(g) for g in gs]
def TT(x):
    Xh = np.hypot(STA[:, 0] - x[0], STA[:, 1] - x[1]); z = max(float(x[2]), .5)
    return np.stack([first_arrival(model, z, Xh, "P")[0], first_arrival(model, z, Xh, "S")[0]])
D = [np.linalg.norm(STA - x, axis=1) for x in X]; T = [TT(x) for x in X]
G0 = {k: [OP[k](x, STA, model) for x in X] for k in ("ray", "ray_fs")}
def att(j, a, bp, bs, r):
    fac = np.concatenate([D[j] ** (-a) * np.exp(-bp * T[j][0]), r * D[j] ** (-a) * np.exp(-bs * T[j][1])])
    return np.repeat(fac, 3)
grid = list(itertools.product([1, 1.5, 2, 2.5, 3], [0, .2, .4, .8, 1.6], [0, .2, .4, .8, 1.6], [1, 2, 4, 8, 16]))
n = len(S)
for kind in ("ray", "ray_fs"):
    Gw = [w[:, None] * G for G in G0[kind]]
    base = [f(basis(G), g) for G, g in zip(Gw, gs)]
    gl, al, ats = [], [], []
    for j in range(n):
        tr = [k for k in range(n) if k != j]
        c = fit_gains([Gw[k] for k in tr], [gs[k] for k in tr], ns); gl.append(f(basis(c[:, None] * Gw[j]), gs[j]))
        sc = [np.mean([f(basis(att(k, *p)[:, None] * Gw[k]), gs[k]) for k in tr]) for p in grid]
        p = grid[int(np.argmax(sc))]; ats.append(p); al.append(f(basis(att(j, *p)[:, None] * Gw[j]), gs[j]))
    print(f"{kind:7s} WEIGHTED g: G {np.median(base):.2f} | LOO station-phase gains {np.median(gl):.2f} | LOO attenuation law (4 global params) {np.median(al):.2f}  params chosen {sorted(set(ats))[:4]}")
c = fit_gains([w[:, None] * G for G in G0['ray_fs']], gs, ns)[::3].reshape(2, ns); print("weighted gains (all events) P", np.round(c[0], 2), "S", np.round(c[1], 2))
