"""p1_cal_card §17: known-truth audit of ttmt.gcal.fit_gains / fit_attenuation on the real geometry of the 550
events (2 Hz, TOW2 S out), with synthetic read vectors. Run from experiments/exploratory/GCAL with both TTMT_*_ROOT:
    python diag/fit_gains_audit.py <work dir>"""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
from ttmt import gcal as GC
E, names, STA, model = P.load(a[0])
ns = len(names)
P.NAMES[:] = names; P.EXCL[:] = [("TOW2", "S")]
rc = P.rows_for(E, 2.0, STA, model)
Gs = [r["w"][:, None] * GC.base("ray_fs", r["x"], STA, model) for r in rc]
D = [np.linalg.norm(STA - r["x"], axis=1) for r in rc]; T = [r["tt"] for r in rc]
vreal = [r["v"] / max(np.linalg.norm(r["v"]), 1e-300) for r in rc]
excl = GC.excluded_rows(names, P.EXCL)
live = np.ones(6 * ns, bool); live[excl] = False
rng = np.random.default_rng(20261233)
c_true = np.repeat(rng.uniform(0.5, 1.5, 2 * ns), 3); c_true[excl] = 0.0
c_true[live] /= np.sqrt(np.mean(c_true[live] ** 2))
p3 = (1.0, 0.2, 0.2, 2.0)
# real mean captured fraction with the fitted law (target for the noise level)
f_real = np.mean([GC.frac(GC.basis(G), v) for G, v in zip(Gs, vreal)])

def synth(sig_noise, flip=None):
    out = []
    for k, (G, d, t) in enumerate(zip(Gs, D, T)):
        A = GC.attenuation_rows(d, t, p3) * c_true
        s = A * (G @ rng.normal(size=6))
        if flip is not None and k % 2 == 0:
            s[flip] *= -1.0
        s /= max(np.linalg.norm(s), 1e-300)
        nz = rng.normal(size=s.size) * sig_noise * (G.any(1))           # noise only on rows with data
        v = s + nz
        out.append(v / np.linalg.norm(v))
    return out

def gains(vs, p, iters=200, start=None):
    A = [GC.attenuation_rows(d, t, p)[:, None] * G for G, d, t in zip(Gs, D, T)]
    if start is None:
        return GC.fit_gains(A, vs, ns, ridge=P.G.RIDGE, iters=iters)
    c0 = GC.fit_gains.__defaults__
    return GC.fit_gains(A, vs, ns, ridge=P.G.RIDGE, iters=iters)

res = {"f_real_mean": float(f_real)}
# noise level matching the real captured fraction (coarse search)
best = None
for sn in (0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2):
    vs = synth(sn)
    f = np.mean([GC.frac(GC.basis(GC.attenuation_rows(d, t, p3)[:, None] * c_true[:, None] * G), v)
                 for G, d, t, v in zip(Gs, D, T, vs)])
    if best is None or abs(f - f_real) < abs(best[1] - f_real):
        best = (sn, f, vs)
sn, f_syn, vs = best
res["noise"] = {"sigma": sn, "f_synth_mean": float(f_syn)}

def report(c, tag):
    rel = np.abs(c[live] - c_true[live]) / c_true[live]
    return {"median_rel_err": float(np.median(rel)), "max_rel_err": float(rel.max()), "min_gain": float(c[live].min())}

c200 = gains(vs, p3, 200); c2000 = gains(vs, p3, 2000)
res["1_recovery_p3_known"] = {"iters200": report(c200, "200"), "iters2000": report(c2000, "2000"),
                              "converged_200_vs_2000": float(np.max(np.abs(c200 - c2000)))}
p_fit = GC.fit_attenuation(Gs, vs, D, T)
c_fit = gains(vs, p_fit, 200)
res["3_law_fitted"] = {"p3_fit": list(p_fit), "p3_true": list(p3), **report(c_fit, "fit"),
                       "S_over_P_mean_gain_fit": float(c_fit[live][len(c_fit) // 2 - 0:].mean() if False else
                                                     c_fit[3 * ns:][live[3 * ns:]].mean() / c_fit[:3 * ns].mean())}
# 2. starts: fit_gains always starts at ones; emulate other starts by warm restarts on perturbed data copies
res["2_start"] = "fit_gains starts at ones only (no start argument); covered by the 200 vs 2000 comparison"
# 4. polarity flip of one S row (station index 0 S) in half the events
flip_rows = [3 * ns + 0 * 3 + c for c in range(3)]
vf = synth(sn, flip=flip_rows)
cf = gains(vf, p3, 200)
res["4_polarity_flip_S_of_" + names[0]] = {"gain_flipped_row": float(cf[flip_rows[0]]), "true": float(c_true[flip_rows[0]])}
# real data: per-row sign agreement of the per-event fit with the fitted law (fraction of events with <v,u> > 0)
p_real = GC.fit_attenuation(Gs, vreal, D, T)
A = [GC.attenuation_rows(d, t, p_real)[:, None] * G for G, d, t in zip(Gs, D, T)]
def agreement(vlist, Alist):
    pos = np.zeros(2 * ns); cnt = np.zeros(2 * ns)
    for G, v in zip(Alist, vlist):
        m = np.linalg.lstsq(G, v, rcond=None)[0]; u = G @ m
        num = (v * u).reshape(2 * ns, 3).sum(1); den = (u * u).reshape(2 * ns, 3).sum(1)
        ok = den > 1e-12
        pos += (num > 0) & ok; cnt += ok
    return pos / np.maximum(cnt, 1)
As = [GC.attenuation_rows(d, t, p3)[:, None] * G for G, d, t in zip(Gs, D, T)]
ag_syn = agreement(vs, As)
res["4_synthetic_sign_agreement_baseline"] = {f"{ph}_{s_}": round(float(ag_syn[b * ns + i]), 3)
                                              for b, ph in enumerate("PS") for i, s_ in enumerate(names)}
pos = np.zeros(2 * ns); cnt = np.zeros(2 * ns)
for G, v in zip(A, vreal):
    m = np.linalg.lstsq(G, v, rcond=None)[0]; u = G @ m
    num = (v * u).reshape(2 * ns, 3).sum(1); den = (u * u).reshape(2 * ns, 3).sum(1)
    ok = den > 1e-12
    pos += (num > 0) & ok; cnt += ok
res["4_real_sign_agreement"] = {f"{ph}_{s}": round(float(pos[b * ns + i] / max(cnt[b * ns + i], 1)), 3)
                                for b, ph in enumerate("PS") for i, s in enumerate(names)}
print(json.dumps(res, indent=1))
json.dump(res, open("diag/fit_gains_audit.json", "w"), indent=1)

# 5. §17.3: zeros on the real unpicked pattern with weights kept (defect) vs the same rows masked (fix)
miss = []
for r in rc:
    m = np.zeros(6 * ns, bool)
    for i in range(ns):
        for b in range(2):
            if not np.isfinite(r["arr"][i, b]):
                m[3 * ns * b + 3 * i: 3 * ns * b + 3 * i + 3] = True
    miss.append(m)
vz = [np.where(m, 0.0, v) for v, m in zip(vs, miss)]
vz = [v / max(np.linalg.norm(v), 1e-300) for v in vz]
cz = gains(vz, p3, 200)
Gm = [np.where(m[:, None], 0.0, G) for G, m in zip(Gs, miss)]
Am = [GC.attenuation_rows(d, t, p3)[:, None] * G for G, d, t in zip(Gm, D, T)]
cm = GC.fit_gains(Am, vz, ns, ridge=P.G.RIDGE)
unp = np.mean(miss, axis=0)
often = live & (unp > 0.4)
res["5_unpicked_zeros"] = {"rows_unpicked_over_40pct": int(often.sum()),
                           "defect_zeros_weighted": {**report(cz, "z"), "median_gain_ratio_often": float(np.median(cz[often] / c_true[often]))},
                           "fix_masked": {**report(cm, "m"), "median_gain_ratio_often": float(np.median(cm[often] / c_true[often]))}}
print(json.dumps(res["5_unpicked_zeros"]))
json.dump(res, open("diag/fit_gains_audit.json", "w"), indent=1)
