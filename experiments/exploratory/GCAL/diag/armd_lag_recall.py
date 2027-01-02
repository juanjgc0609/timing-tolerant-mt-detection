"""p1_cal_card §17.18 (built on §17.16 (used data, descriptive; declared before running): arm D's own score on the 550 Ridgecrest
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
STAGE = args[args.index("--stage") + 1] if "--stage" in args else "A"
NPROC = int(args[args.index("--nproc") + 1]) if "--nproc" in args else 1
ONLY = [int(x) for x in args[args.index("--only") + 1].split(",")] if "--only" in args else None
PARTS = "diag/armd_lag_recall_parts.jsonl"
V4X = "diag/s176/V4x.cal.json"
src = open("diag/lag_picker_ridgecrest.py").read()
ns_ = dict(globals())
exec(src[src.index("import obspy, torch"):src.index("E, names, STA, model = P.load(a[0])")], ns_)
E, names, STA, model = P.load(work)
pn, obspy = ns_["pn"], ns_["obspy"]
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



# engine cache: the whitened operators depend on the record's noise covariance only, not on the lag (diagnostic-side
# memo; arm D's code is not changed)
_orig_engine = arm.engine
_cache = {}


def _engine(L, W=None):
    key = None if L is None else hash(np.asarray(L).tobytes())
    if key not in _cache:
        _cache.clear(); _cache[key] = _orig_engine(L)
    return _cache[key]


arm.engine = _engine
def read(i, T, delay=0.0):
    """one arm D run, core [te-5, te+1) as in §17.16: 'hit' = largest gate score within 0.5 s and 6 km of the
    catalogue origin (-inf if none); 'false' = the gate scores of every other atom in the core (one hit per event,
    the rest false, as the P1 hit rule labels them). The first cost run also read 4 pre-origin cores: PhaseNet
    gives no picks there and arm D made no atom in any of them (3 events), so event-free noise adds nothing."""
    e = E[i]; te = e["te"]; t0 = te - 5.0
    j0 = int(round((t0 - e["a0"]) * 100)); raw = segs[i][:, :, j0:j0 + 4000].copy()
    dead = [k for k in range(nsx) if not np.any(raw[k])]
    if dead:                                                          # as §17.16: seeded noise, same for all readings
        lev = np.median([raw[k].std() for k in range(nsx) if k not in dead])
        g = np.random.default_rng(int(e["id"]) % 2**32)
        for k in dead:
            raw[k] = g.normal(0.0, lev, raw[k].shape)
    if delay:
        d = int(round(delay * 100)); raw = np.concatenate([np.zeros_like(raw[..., :d]), raw[..., :-d]], -1)
    arm.lag[:] = T / dt
    det = arm.run(raw, t0, PRR[i], 0.01, t0, t1=te + 1.0)
    near = [(float(s), j) for j, (t, x, s) in enumerate(zip(det.t, det.xyz, det.s))
            if abs(t - te) <= 0.5 and np.linalg.norm(x - e["x"]) <= 6.0]
    jb = max(near)[1] if near else -1
    return {"hit": max(near)[0] if near else float("-inf"),
            "false": [float(s) for j, s in enumerate(det.s) if j != jb], "dead": [names[k] for k in dead]}


def perm_table(h):
    """negative 2: lag values of the estimating half with station labels permuted within phase (seed 20270108)."""
    r = np.random.default_rng(20270108); T = np.tile(NET, (nsx, 1))
    for b in range(2):
        keys = [k for k in range(nsx) if (names[k], b) not in EXCL]
        vals = [(k, rows[i][(k, b)][0]) for i in range(len(rows)) if half[i] == h for k in keys if (k, b) in rows[i]]
        lab = r.permutation([k for k, _ in vals])
        for k in keys:
            d = np.array([v for (kk, v), l in zip(vals, lab) if l == k])
            if d.size >= 20:
                T[k, b] = np.median(d)
    return T


Tab = {h: {"med": table(1 - h, "med"), "mode": table(1 - h, "mode"), "perm": perm_table(1 - h)} for h in (0, 1)}

USED = ({"38638839", "38638943", "38639031"} | {json.loads(l)["id"] for l in open("diag/armd_lag_table_parts.jsonl")}
        | {json.loads(l)["id"] for l in open("diag/armd_lag_recall_costrun.jsonl")})     # cost run: seen, kept out
FRESH = [i for i, e in enumerate(E) if str(e["id"]) not in USED]          # not yet read by arm D
CTRL_R = FRESH[:20] if not NMAX else FRESH[:1]
PRR = {}


def _job(i):
    global PRR
    e = E[i]; j0 = int(round((e["te"] - 5.0 - e["a0"]) * 100))
    PRR = {i: prob_for(segs[i][:, :, j0:j0 + 4000], e["te"] - 5.0)}
    h = int(half[i]); N = np.tile(NET, (nsx, 1))
    r = {"id": str(e["id"]), "i": int(i), "half": h, "N": read(i, N), "Tmed": read(i, Tab[h]["med"])}
    if i in CTRL_R:
        r.update(neg_perm=read(i, Tab[h]["perm"]), pos_N_delayed=read(i, N, 0.30), pos_N030_delayed=read(i, N + 0.30, 0.30))
    return r


def job(i):
    try:
        return _job(i)
    except Exception as ex:
        return {"id": str(E[i]["id"]), "i": int(i), "error": repr(ex)}


if __name__ == "__main__":
    import multiprocessing as mp, os
    done = {json.loads(l)["i"] for l in open(PARTS)} if os.path.exists(PARTS) else set()
    todo = [i for i in (FRESH if not NMAX else FRESH[:NMAX]) if i not in done]
    print(f"{len(FRESH)} fresh events; {len(todo)} to read", flush=True)
    t1 = time.time()
    pool = mp.get_context("fork").Pool(NPROC) if NPROC > 1 else None
    with (pool or open(os.devnull)):
        for n, r in enumerate(pool.imap_unordered(job, todo) if pool else map(job, todo)):
            with open(PARTS, "a") as f:
                f.write(json.dumps(r) + "\n")
            print(n, r["id"], "ERROR " + r["error"] if "error" in r else "", f"{(time.time() - t1) / (n + 1):.0f} s/event wall", flush=True)
