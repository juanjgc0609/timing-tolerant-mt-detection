"""p1_cal_card §17.16 (used data, descriptive; declared before running): arm D's own score on the 550 Ridgecrest
confirm_ext events with the registered network lags (N) vs per-station lag tables estimated on the other half
(T-med, T-mode), plus the positive (waveforms delayed 0.30 s) and negative (shuffled T-med offsets) controls.
Arm D's code is untouched; only the instance's (ns, 2) lag array is overridden. Run from experiments/exploratory/GCAL:
    python diag/armd_lag_table.py <work dir> [--n N] [--out diag/armd_lag_table.json]"""
import hashlib, json, sys, time, warnings
from dataclasses import replace
args = sys.argv[1:]; sys.argv = sys.argv[:1]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
from ttmt.p1.arm_d import ArmD, ArmDConfig, KERNEL
work = args[0]
NMAX = int(args[args.index("--n") + 1]) if "--n" in args else None
OUT = args[args.index("--out") + 1] if "--out" in args else "diag/armd_lag_table.json"
V4X = "diag/s176/V4x.cal.json"
src = open("diag/lag_picker_ridgecrest.py").read()
ns_ = dict(globals())
exec(src[src.index("import obspy, torch"):src.index("E, names, STA, model = P.load(a[0])")], ns_)
E, names, STA, model = P.load(work)
pn, obspy = ns_["pn"], ns_["obspy"]
if NMAX:
    E = E[:NMAX]
ns_.update(E=E, names=names, STA=STA, model=model, DROP=set())
analyst = [e["arr"].copy() for e in E]
segs = [e["seg"].copy() for e in E]
exec(src[src.index("off = [[], []]"):src.index("rng = np.random.default_rng(20261231)")], ns_)   # e["arr"] := PhaseNet
est = open("diag/lag_r1_ridgecrest.py").read()
exec(est[est.index("rows = []"):est.index("def lag_of")], ns_)                                   # 2 Hz reading - pick
rows = ns_["rows"]
half = np.array([int.from_bytes(hashlib.sha256(f"{e['id']}|lag16-split".encode()).digest()[:8], "little") / 2**64 < 0.5
                 for e in E])
NET = np.array([0.125, 0.19]); EXCL = {("TOW2", 1)}
nsx = len(names)


def mode(d):
    g = np.arange(d.min() - 0.1, d.max() + 0.1, 0.01)
    k = np.exp(-0.5 * ((g[:, None] - d[None]) / 0.03) ** 2).sum(1)
    return float(g[np.argmax(k)])


def table(h, how):
    T = np.tile(NET, (nsx, 1))
    for k in range(nsx):
        for b in range(2):
            if (names[k], b) in EXCL:
                continue
            d = np.array([r[(k, b)][0] for i, r in enumerate(rows) if half[i] == h and (k, b) in r])
            if d.size >= 20:
                T[k, b] = np.median(d) if how == "med" else mode(d)
    return T


cfg = replace(ArmDConfig(), operator="gcal_c4t", gcal_file=V4X, lag_ps=(0.125, 0.19))
arm = ArmD(STA, model, cfg=cfg)
dt = KERNEL.dt


def prob_for(raw, t0):
    n = raw.shape[-1]; pr = np.zeros((nsx, n, 2))
    for k in range(nsx):
        if not np.any(raw[k]):
            continue
        st = obspy.Stream([obspy.Trace(raw[k, c].astype(np.float32), header=dict(network="CI", station="X",
                           channel="HH" + ch, sampling_rate=100.0, starttime=obspy.UTCDateTime(t0))) for c, ch in enumerate("ENZ")])
        ann = pn.annotate(st)
        for b, ph in enumerate("PS"):
            tr = ann.select(channel=f"PhaseNet_{ph}")
            if tr:
                tr = tr[0]; j = int(round((tr.stats.starttime.timestamp - t0) * 100))
                m = min(n - max(j, 0), len(tr.data) - max(-j, 0))
                if m > 0:
                    pr[k, max(j, 0):max(j, 0) + m, b] = tr.data[max(-j, 0):max(-j, 0) + m]
    return pr


def score(i, T, delay=0.0):
    e = E[i]; te = e["te"]; j0 = int(round((te - 5.0 - e["a0"]) * 100)); j1 = j0 + 4000
    raw = segs[i][:, :, j0:j1]
    pr = PR[i]
    if delay:
        d = int(round(delay * 100)); raw = np.concatenate([np.zeros_like(raw[..., :d]), raw[..., :-d]], -1)
    arm.lag[:] = T / dt
    det = arm.run(raw, te - 5.0, pr, 0.01, te - 5.0, t1=te + 1.0)
    best = 0.0
    for t, x, s in zip(det.t, det.xyz, det.s):
        if abs(t - te) <= 0.5 and np.linalg.norm(x - e["x"]) <= 6.0:
            best = max(best, float(s))
    return best


t_start = time.time()
PR = {}
for i, e in enumerate(E):
    j0 = int(round((e["te"] - 5.0 - e["a0"]) * 100))
    PR[i] = prob_for(segs[i][:, :, j0:j0 + 4000], e["te"] - 5.0)
print(f"picker probabilities: {time.time() - t_start:.0f} s for {len(E)} events", flush=True)
Tab = {h: {"med": table(1 - h, "med"), "mode": table(1 - h, "mode")} for h in (0, 1)}   # scored half h, estimated on 1-h
rng = np.random.default_rng(20270106)
res = {"tables": {f"score_half{h}": {k: v.tolist() for k, v in Tab[h].items()} for h in (0, 1)}, "events": []}
t1 = time.time()
for i in range(len(E)):
    h = int(half[i]); off = Tab[h]["med"] - NET; perm = rng.permutation(nsx)
    r = {"id": E[i]["id"], "half": h,
         "N": score(i, np.tile(NET, (nsx, 1))), "Tmed": score(i, Tab[h]["med"]), "Tmode": score(i, Tab[h]["mode"]),
         "neg_shuffled": score(i, np.tile(NET, (nsx, 1)) + off[perm]),
         "pos_N_delayed": score(i, np.tile(NET, (nsx, 1)), delay=0.30),
         "pos_N030_delayed": score(i, np.tile(NET, (nsx, 1)) + 0.30, delay=0.30),
         "has_SLA_JRC2_CCC": bool(any(np.isfinite(E[i]["arr"][names.index(s)]).any() for s in ("SLA", "JRC2", "CCC")))}
    res["events"].append(r)
    if i < 6 or i % 50 == 0:
        print(i, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()},
              f"{(time.time() - t1) / (i + 1):.1f} s/event", flush=True)


def ratio(a, b, sub=None):
    ev = [r for r in res["events"] if (sub is None or r["has_SLA_JRC2_CCC"]) and r[b] > 0 and r[a] > 0]
    lr = np.log([r[a] / r[b] for r in ev])
    if lr.size < 5:
        return {"n": int(lr.size)}
    bs = np.random.default_rng(20270105)
    med = [np.median(bs.choice(lr, lr.size)) for _ in range(2000)]
    return {"n": int(lr.size), "median_ratio": float(np.exp(np.median(lr))),
            "ci95": np.exp(np.quantile(med, [0.025, 0.975])).tolist(),
            "became_0": sum(r[b] > 0 and r[a] == 0 for r in res["events"]),
            "left_0": sum(r[b] == 0 and r[a] > 0 for r in res["events"])}


hit = lambda k: float(np.mean([r[k] > 0 for r in res["events"]]))
S = {"Tmed_vs_N": ratio("Tmed", "N"), "Tmode_vs_N": ratio("Tmode", "N"),
     "Tmed_vs_N_SLA_JRC2_CCC": ratio("Tmed", "N", 1), "Tmode_vs_N_SLA_JRC2_CCC": ratio("Tmode", "N", 1),
     "neg_shuffled_vs_N": ratio("neg_shuffled", "N"), "pos_vs_N_delayed": ratio("pos_N030_delayed", "pos_N_delayed"),
     "hit_share": {k: hit(k) for k in ("N", "Tmed", "Tmode", "neg_shuffled", "pos_N_delayed", "pos_N030_delayed")}}
pos_ok = S["pos_vs_N_delayed"].get("ci95", [0])[0] > 1
neg_ok = S["neg_shuffled_vs_N"].get("ci95", [0, 9])[1] <= 1.05
rec = any(S[k].get("ci95", [0])[0] > 1.05 and S["hit_share"][k.split("_")[0]] >= S["hit_share"]["N"]
          for k in ("Tmed_vs_N", "Tmode_vs_N"))
nor = all(S[k].get("ci95", [0, 0])[0] <= 1 for k in ("Tmed_vs_N", "Tmode_vs_N"))
S["controls_pass"] = bool(pos_ok and neg_ok)
S["reading"] = ("controls fail: no reading" if not (pos_ok and neg_ok) else
                "a per-station table recovers arm D score" if rec else "no recovery" if nor else "between (neither rule)")
res["summary"] = S
print(json.dumps(S, indent=1))
json.dump(res, open(OUT, "w"), indent=1)
