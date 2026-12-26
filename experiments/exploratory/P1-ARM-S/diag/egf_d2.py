"""D2 (egf_card.md, "D2, declared design"): one against two with neighbour templates. Synthetic control first;
real scenes only if it passes. Development, `cal` sources of 2019-07-28.

    python diag/egf_d2.py W > diag/egf_d2_out.txt
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import egf_smoke as ES  # noqa: E402
from cal_realmismatch import prep  # noqa: E402
from ttmt import datasets as DS  # noqa: E402
from ttmt.synth.media import first_arrival  # noqa: E402
from ttmt.synth.realdata import pred_model  # noqa: E402

DT = 1.0 / 16
W = Path(sys.argv[1])
M = pred_model("ridgecrest_2019")
CODES = ES.RI.STATIONS[:8]
CENTRE = DS.RIDGECREST.frame()
STA, _ = DS.RIDGECREST.stations(CODES, CENTRE)


def xyz(e):
    return np.r_[DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), CENTRE), float(e["depth_km"])]


def tp(x):
    X = np.hypot(STA[:, 0] - x[0], STA[:, 1] - x[1])
    return first_arrival(M, max(float(x[2]), 0.5), X, "P")[0]


def front(raw):
    return prep(raw)                                         # (ns, 3, n16)


def neighbour(e, pool, exclude):
    x = xyz(e)
    best, d = None, 3.0
    for f in pool:
        if f["scsn_id"] in exclude:
            continue
        dd = float(np.linalg.norm(xyz(f) - x))
        if dd <= d:
            best, d = f, dd
    return best


def template16(f):
    """the neighbour's front-end window (ns, 3, m16) and the record time (s after its cut start) of its predicted P."""
    w = ES.egf(W, f, CODES)
    return front(w), ES.PRE + tp(xyz(f))


def placed(T16, tp_tpl, tp_src, shift, n16):
    """template shifted so that its predicted P (per station) falls at tp_src + shift samples."""
    out = np.zeros((T16.shape[0], 3, n16))
    for i in range(T16.shape[0]):
        k0 = int(round((tp_src[i] - tp_tpl[i]) / DT)) + shift
        a, b = max(k0, 0), min(k0 + T16.shape[-1], n16)
        if b > a:
            out[i, :, a:b] = T16[i, :, a - k0:b - k0]
    return out


def rss_station(y, cols):
    """per component least squares on the columns (list of (3, n) placed templates)."""
    r = 0.0
    for c in range(3):
        B = np.stack([col[c] for col in cols], 1)
        co, *_ = np.linalg.lstsq(B, y[c], rcond=None)
        r += float(np.sum((y[c] - B @ co) ** 2))
    return r


def fit(Y, hyp):
    """hyp: [(T16, tp_tpl (ns,), tp_src (ns,))]; per station, shifts +-2 samples searched by coordinate descent."""
    n16 = Y.shape[-1]
    tot = 0.0
    for i in range(Y.shape[0]):
        P = {(j, s): placed(T, tt, ts, s, n16)[i] for j, (T, tt, ts) in enumerate(hyp) for s in range(-2, 3)}
        sh = [0] * len(hyp)
        for _ in range(2):
            for j in range(len(hyp)):
                best = min(range(-2, 3), key=lambda s: rss_station(Y[i], [P[(m, s if m == j else sh[m])] for m in range(len(hyp))]))
                sh[j] = best
        tot += rss_station(Y[i], [P[(m, sh[m])] for m in range(len(hyp))])
    return tot


def scaled(d16):
    sd = d16[:, :, : int(50 / DT)].std(axis=(1, 2))
    return d16 / sd[:, None, None], sd


def main():
    src = ES.sources()
    targets, rest = src[:ES.NT], src[ES.NT:]
    pairs = [(rest[(2 * k) % len(rest)], targets[k], ES.DTAUS[k % 4]) for k in range(ES.NPAIR)]
    rng2 = np.random.default_rng(ES.SEED)
    orig = ES.all_day_origins()
    quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + ES.DAY.timestamp()
             if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
    quiet = [q for q in quiet if all(ES.RI.load_station(W, ES.DAY, s, q, q + ES.LEN) is not None for s in CODES)]
    rng2.shuffle(quiet)
    n = int(ES.LEN * ES.FS)
    scenes = [("C1", [(e, ES.T_ORIG)], quiet[2 * k]) for k, e in enumerate(targets)]
    scenes += [(f"pair{dt:.2f}", [(e1, ES.T_ORIG), (e2, ES.T_ORIG + dt)], quiet[40 + k]) for k, (e1, e2, dt) in enumerate(pairs)]
    pool = src
    prepared = []
    for kind, parts, q0 in scenes:
        ids = {e["scsn_id"] for e, _ in parts}
        tpls = []
        for e, t in parts:
            f = neighbour(e, pool, ids)
            if f is None:
                break
            T16, ttpl = template16(f)
            tpls.append((T16, ttpl, t + tp(xyz(e))))
        if len(tpls) < len(parts):
            print(f"{kind}: no neighbour within 3 km, left out", flush=True)
            continue
        prepared.append((kind, parts, q0, tpls))

    def run(mode):
        res = []
        for kind, parts, q0, tpls in prepared:
            noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in CODES])
            noise -= noise.mean(-1, keepdims=True)
            N16 = front(noise)
            n16 = N16.shape[-1]
            if mode == "syn":                     # each source's own template: the model is exact
                raw16 = N16 + sum(placed(T, tt, ts, 0, n16) for T, tt, ts in tpls)
            else:
                raw16 = front(noise + sum(ES.place(ES.egf(W, e, CODES), n, t - ES.PRE) for e, t in parts))
            Y, sd = scaled(raw16)
            T_s = [(T / sd[:, None, None], tt, ts) for T, tt, ts in tpls]
            h2 = [T_s[0], (T_s[0][0], T_s[0][1], T_s[0][2] + 0.375)] if kind == "C1" else T_s
            r1, r2 = fit(Y, [h2[0]]), fit(Y, h2)
            res.append((kind, (r1 - r2) / float(np.sum(Y ** 2))))
            print(f"{mode} {kind}: gain fraction {res[-1][1]:.4f}", flush=True)
        c1 = [g for k, g in res if k == "C1"]
        pr = [g for k, g in res if k != "C1"]
        p95 = float(np.percentile(c1, 95))
        print(f"{mode}: C1 n {len(c1)} max {max(c1):.4f} p95 {p95:.4f}; pairs n {len(pr)} min {min(pr):.4f};"
              f" pairs above max C1 {sum(g > max(c1) for g in pr)}, above p95 {sum(g > p95 for g in pr)}", flush=True)
        return c1, pr, p95

    c1, pr, _ = run("syn")
    ok = min(pr) > max(c1)
    print("synthetic control:", "PASS" if ok else "FAIL: real scenes not read", flush=True)
    if not ok:
        return
    c1, pr, p95 = run("real")
    k = sum(g > p95 for g in pr)
    print(f"rule: {k}/{len(pr)} pairs above the C1 p95 ->",
          "separates" if k == len(pr) else ("near (owner decides)" if k >= 6 else "fails"))


if __name__ == "__main__":
    main()
