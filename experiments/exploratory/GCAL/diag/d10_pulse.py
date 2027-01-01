"""Card section 17 (declared before running; tune only): C4t and the 1-D ray with a Ricker matched filter of fc Hz
instead of 2 Hz, leave-one-source-out as select2. Run from experiments/exploratory/GCAL with TTMT_WORK_ROOT set."""
import os, json, sys, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.argv = ["x"]; sys.path.insert(0, ".")
import run as G
from ttmt.kernel import Kernel
from ttmt.radiation import basis
N = G.n1(); R1 = G.ray1d()
FCS = tuple(float(x) for x in os.environ.get("D10_FCS", "2.0,2.5,3.0,3.5,4.0").split(","))   # 17.3: D10_FCS
import os
SETS = os.environ.get("D10_SETS", ",".join(G.SETS)).split(",")   # cloud: Ridgecrest only (no Hi-net waveforms)
rows = []
for fc in FCS:
    K = Kernel(fc=fc)
    N.matched = lambda d16, K=K: K.matched(d16)[0]               # the only change (card section 17)
    for sid in SETS:
        rd, STA, model, _no, mfn, keep, sd, Vn, w = G._setup(sid)
        o_n = np.arange(Vn.shape[1], dtype=float)
        cal = G._tune_cal(rd, STA, model, sd, w)
        fits = {}
        for lab in rd.labels:
            sig, _ = rd.arrays(lab); tr = rd.truth(lab); snr = np.nanmedian(tr.snr, axis=1)
            Vs = N.peak_vectors((N.matched(N.pre16(sig)) + mfn * keep) / sd[:, None, None])
            for e in range(len(tr.t)):
                if not (tr.target[e] and np.isfinite(snr[e]) and snr[e] >= G.SNR_MIN):
                    continue
                src = tr.meta["targets"][e]["source"]
                if src not in fits:
                    fits[src] = (cal.fit(exclude=src), cal.terms(exclude=src))
                F, T = fits[src]; x = tr.xyz[e]; tt = G._tt(model, x, STA); ops = cal.ops(x, F)
                o_t = np.array([(tr.t[e] - tr.t0) * 16.0]); ttd = tt + T.T
                m = G._margins({"ray": ops["ray"]}, Vs, o_t, tt, Vn, o_n)
                m.update({"ray_t": G._margins({"k": ops["ray"]}, Vs, o_t, ttd, Vn, o_n)["k"],
                          "C4t": G._margins({"k": ops["C4"]}, Vs, o_t, ttd, Vn, o_n)["k"]})
                qn = float(np.quantile(R1._smt(Vn, o_n, ttd, basis(ops["C4"]), True), G.QNOISE))
                rows.append(dict(fc=fc, set_id=sid, label=lab, event=int(e), qn_C4t=qn, **m))
        print(f"fc {fc}: {sid} {sum(1 for r in rows if r['fc'] == fc and r['set_id'] == sid)} targets", flush=True)
# readout: per set and fc, C4t(fc) / C4t(2 Hz) and ray(fc) / ray(2 Hz), bootstrap over realisations (labels)
rng_seed = G.SEED_BOOT
out = {}
for sid in SETS:
    ref = {(r["label"], r["event"]): r for r in rows if r["set_id"] == sid and r["fc"] == 2.0}
    for fc in FCS[1:]:
        pr = []
        for r in rows:
            if r["set_id"] == sid and r["fc"] == fc:
                b = ref[(r["label"], r["event"])]
                pr.append(dict(label=r["label"], C4t=r["C4t"], ray=r["ray"], ray_t=r["ray_t"], best=max(r["ray"], r["ray_t"]),
                               C4t2=b["C4t"], ray2=b["ray"], qn=r["qn_C4t"], qn2=b["qn_C4t"]))
        s = G._boot(pr, ("C4t", "ray"), "label", rng_seed, base={"C4t": "C4t2", "ray": "ray2"})
        vb = G._boot(pr, ("C4t",), "label", rng_seed, base={"C4t": ("ray", "ray_t")})["C4t"]
        qr = float(np.median([p["qn"] for p in pr]) / np.median([p["qn2"] for p in pr]) - 1)
        out[f"{sid}|{fc}"] = {"C4t_vs_C4t2Hz": s["C4t"], "ray_vs_ray2Hz": s["ray"], "C4t_vs_best_ray_same_fc": vb,
                              "noise_q999_change": qr, "n": len(pr)}
        print(f"{sid} fc {fc}: n {len(pr)}; C4t vs C4t@2Hz {s['C4t']['gain']:+.1%} [{s['C4t']['ci95'][0]:+.1%}, "
              f"{s['C4t']['ci95'][1]:+.1%}]; ray vs ray@2Hz {s['ray']['gain']:+.1%}; C4t vs best ray same fc "
              f"{vb['gain']:+.1%}; noise q999 of C4t {qr:+.1%}")
json.dump({"rows": rows, "summary": out}, open(os.environ.get("D10_OUT", "diag/d10_pulse.json"), "w"), indent=1)
