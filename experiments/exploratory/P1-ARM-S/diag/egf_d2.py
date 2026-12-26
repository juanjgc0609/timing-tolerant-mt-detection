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


def tp(x, ph="P"):
    X = np.hypot(STA[:, 0] - x[0], STA[:, 1] - x[1])
    return first_arrival(M, max(float(x[2]), 0.5), X, ph)[0]


def front(raw):
    return prep(raw)                                         # (ns, 3, n16)


def neighbours(e, pool, exclude, k=2):
    """up to k nearest other events within 3 km (by hypocentral distance), excluding the ids in exclude."""
    x = xyz(e)
    c = sorted((float(np.linalg.norm(xyz(f) - x)), f["scsn_id"], f) for f in pool if f["scsn_id"] not in exclude)
    return [f for d, _i, f in c if d <= 3.0][:k]


def cal_all():
    """every `cal` D-3 event (all 14 days): the declared template pool."""
    import csv
    return [r for r in csv.DictReader(open(ES.ROOT / "data/manifests/d3_ridgecrest_2019/isolated_events.tsv"), delimiter="\t")
            if r["split"] == "v3" and ES.u_arm(r["scsn_id"]) < 0.5]


def egf_any(f):
    """EGF window of any `cal` event, from its own day's files (fetched on demand, 33 files per day)."""
    from datetime import datetime, timezone
    t = float(f["origin_utc_epoch"])
    d = datetime.fromtimestamp(t, timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
    raw = W / "raw"
    for s_ in CODES:
        for ch in ("HHE", "HHN", "HHZ"):
            k = ES.RI.day_key(d, s_, ch)
            p = raw / Path(k).name
            if not p.exists():
                try:
                    p.write_bytes(ES.RI._get(f"{ES.RI.BUCKET}/{k}"))
                except Exception as ex:
                    print("missing", k, ex, flush=True)
    x = []
    for s_ in CODES:
        a = ES.RI.load_station(W, d, s_, t - ES.PRE, t + ES.POST)
        if a is None:
            return None
        x.append(a - a.mean(-1, keepdims=True))
    from ttmt.synth.inject import _taper
    w = np.array(x)
    return w * _taper(w.shape[-1], ES.FS, ES.TAPER)[None, None]


def template16(f):
    """the neighbour's front-end window (ns, 3, m16), cut into a P part and an S part at 0.3 s before its predicted
    S; returns [(part, predicted time of that phase in the window (ns,))] for P and S."""
    w = egf_any(f)
    if w is None:
        return None
    T = front(w)
    tP, tS = ES.PRE + tp(xyz(f), "P"), ES.PRE + tp(xyz(f), "S")
    P, S = T.copy(), T.copy()
    for i in range(T.shape[0]):
        k = int(round((tS[i] - 0.3) / DT))
        P[i, :, k:] = 0.0
        S[i, :, :k] = 0.0
    return [(P, tP), (S, tS)]


def placed1(T16, t_tpl, t_src, shift, n16, i):
    """station i of a template part shifted so that its phase time falls at t_src + shift samples."""
    out = np.zeros((3, n16))
    k0 = int(round((t_src[i] - t_tpl[i]) / DT)) + shift
    a, b = max(k0, 0), min(k0 + T16.shape[-1], n16)
    if b > a:
        out[:, a:b] = T16[i, :, a - k0:b - k0]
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
    """hyp: list of parts [(T16 part, t_tpl (ns,), t_src (ns,))] (two per source, P and S); per station each part's
    shift (+-2 samples) searched by coordinate descent, per-component amplitudes by least squares."""
    n16 = Y.shape[-1]
    tot = 0.0
    for i in range(Y.shape[0]):
        P = {(j, s): placed1(T, tt, ts, s, n16, i) for j, (T, tt, ts) in enumerate(hyp) for s in range(-2, 3)}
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
    pool = cal_all()
    prepared, left_out = [], []
    for kind, parts, q0 in scenes:
        ids = {e["scsn_id"] for e, _ in parts}
        srcs = []                                   # per hypothesis source: [P part, S part] with source times
        for e, t in parts:
            need = 2 if kind == "C1" else 1
            got = []
            for f in neighbours(e, pool, ids, 50):          # nearest usable: complete data at the 8 stations
                tf = template16(f)
                if tf is not None:
                    got.append((f, tf))
                if len(got) == need:
                    break
            if len(got) < need:
                break
            nb = [f for f, _tf in got]
            for m, (f, tf) in enumerate(got):
                tt = 0.375 if m == 1 else 0.0
                srcs.append([(T, tph, t + tt + tp(xyz(e), ph)) for (T, tph), ph in zip(tf, "PS")])
            ids |= {f["scsn_id"] for f in nb}
        if len(srcs) < 2 or (kind != "C1" and len(srcs) < len(parts)):
            print(f"{kind}: not enough neighbours within 3 km, left out", flush=True)
            left_out.append(kind)
            continue
        prepared.append((kind, parts, q0, srcs))

    def run(mode):
        res = []
        for kind, parts, q0, tpls in prepared:  # tpls: per source [P part, S part]
            noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in CODES])
            noise -= noise.mean(-1, keepdims=True)
            N16 = front(noise)
            n16 = N16.shape[-1]
            if mode == "syn":                     # signal = the H2 sources' templates for pairs, the first only for C1,
                use = tpls if kind != "C1" else tpls[:1]          # scaled per station to the real EGF's energy
                reals = [front(ES.egf(W, e, CODES)) for e, _t in parts]
                sig = np.zeros_like(N16)
                for m, src in enumerate(use):
                    er = np.sum(reals[m] ** 2, axis=(1, 2))
                    for i in range(N16.shape[0]):
                        x = sum(placed1(T, tt, ts, 0, n16, i) for T, tt, ts in src)
                        et = float(np.sum(sum(T[i] ** 2 for T, _a, _b in src)))
                        sig[i] += x * np.sqrt(er[i] / max(et, 1e-30))
                raw16 = N16 + sig
            else:
                raw16 = front(noise + sum(ES.place(ES.egf(W, e, CODES), n, t - ES.PRE) for e, t in parts))
            Y, sd = scaled(raw16)
            T_s = [[(T / sd[:, None, None], tt, ts) for T, tt, ts in src] for src in tpls]
            r1, r2 = min(fit(Y, T_s[0]), fit(Y, T_s[1])), fit(Y, T_s[0] + T_s[1])
            res.append((kind, (r1 - r2) / float(np.sum(Y ** 2))))
            print(f"{mode} {kind}: gain fraction {res[-1][1]:.4f}", flush=True)
        c1 = [g for k, g in res if k == "C1"]
        pr = [g for k, g in res if k != "C1"]
        p95 = float(np.percentile(c1, 95))
        print(f"{mode}: C1 n {len(c1)} max {max(c1):.4f} p95 {p95:.4f}; pairs n {len(pr)} min {min(pr):.4f};"
              f" pairs above max C1 {sum(g > max(c1) for g in pr)}, above p95 {sum(g > p95 for g in pr)}", flush=True)
        return c1, pr, p95

    print(f"scenes left out for lack of neighbours: {len(left_out)} ({', '.join(left_out) or 'none'})", flush=True)
    if sum(k == "C1" for k, *_ in prepared) < 15:
        print("fewer than 15 usable nulls: no reading")
        return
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
