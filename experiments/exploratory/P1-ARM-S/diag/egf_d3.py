"""D3 (egf_card.md, "D3, neighbour subspace"): one against two with rank-r subspaces of K neighbour templates.

    python diag/egf_d3.py W dev  > diag/egf_d3_out.txt        (controls per variant, then development read)
    python diag/egf_d3.py W conf V > diag/egf_d3_conf_out.txt (confirmation of the selected variant V, once)
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import egf_smoke as ES  # noqa: E402

import egf_d2 as D  # noqa: E402
import egf_d2b as B  # noqa: E402

ES.DAY = datetime(2019, 7, 29, tzinfo=timezone.utc)     # after the imports (egf_d2b sets its own day on import)

W = D.W
DT = D.DT
VARIANTS = {"V0": (1, 1, 3.0), "V1": (5, 1, 3.0), "V2": (5, 3, 3.0), "V3": (10, 3, 3.0), "V4": (10, 5, 3.0), "V5": (10, 3, 5.0)}
WIN = {"P": (-0.5, 3.0), "S": (-0.5, 6.0)}
STRATA = B.STRATA


def neighbours(e, pool, exclude, n, R):
    x = D.xyz(e)
    c = sorted((float(np.linalg.norm(D.xyz(f) - x)), f["scsn_id"], f) for f in pool if f["scsn_id"] not in exclude)
    out = []
    for d, _i, f in c:
        if d > R or len(out) >= n:
            break
        w = D.egf_any(f)
        if w is not None:
            out.append((f, D.front(w)))
    return out


def cut(T16, x, ph, t_rel=None):
    """(ns, 3, m) window of a front-end template of a source at x around its predicted phase time (per station).
    The P window ends 0.3 s before the predicted S, as D2b's template16 (review addendum 21: with S - P < 3.5 s the
    fixed P window held the S wave). t_rel: time of the template's origin in the record (default ES.PRE)."""
    t0 = ES.PRE if t_rel is None else t_rel
    a, b = WIN[ph]
    m = int(round((b - a) / DT))
    tph, tS = t0 + D.tp(x, ph), t0 + D.tp(x, "S")
    out = np.zeros((T16.shape[0], 3, m))
    for i in range(T16.shape[0]):
        k0 = int(round((tph[i] + a) / DT))
        end = k0 + m if ph == "S" else min(k0 + m, int(round((tS[i] - 0.3) / DT)))
        lo, hi = max(k0, 0), min(end, T16.shape[-1])
        if hi > lo:
            out[i, :, lo - k0:hi - k0] = T16[i, :, lo:hi]
    return out


def check_cut():
    """the window test (review addendum 21): energy only at and after S - 0.3 s gives an empty P window, and a pulse
    0.1 s after P is inside it; printed at the start of every run."""
    x = np.array([0.0, 0.0, 8.0])
    tP, tS = ES.PRE + D.tp(x, "P"), ES.PRE + D.tp(x, "S")
    n = int(round((ES.PRE + 40) / DT))
    late, early = np.zeros((len(D.CODES), 3, n)), np.zeros((len(D.CODES), 3, n))
    for i in range(len(D.CODES)):
        late[i, :, int(round((tS[i] - 0.3) / DT)):] = 1.0
        early[i, 2, int(round((tP[i] + 0.1) / DT))] = 1.0
    ok = not cut(late, x, "P").any() and cut(early, x, "P").sum() == len(D.CODES) and cut(late, x, "S").any()
    print(f"window check (P ends at S - 0.3 s): {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        raise SystemExit("window check failed")


def basis(temps, ph, r):
    """temps [(f, T16)] -> per station a (r, 3, m) basis of the aligned, normalised phase windows."""
    W_ = [cut(T, D.xyz(f), ph) for f, T in temps]
    ns, _, m = W_[0].shape
    out = []
    for i in range(ns):
        ref = W_[0][i]
        X = []
        for w in W_:
            best = max(range(-3, 4), key=lambda s: float(np.sum(ref * np.roll(w[i], s, axis=-1))))
            v = np.roll(w[i], best, axis=-1).ravel()
            nv = np.linalg.norm(v)
            if nv > 0:
                X.append(v / nv)
        U, _s, Vt = np.linalg.svd(np.array(X), full_matrices=False)
        out.append(Vt[:r].reshape(-1, 3, m))
    return out


OUTSIDE = {}


def outside_fraction(tf, Bp, Bs):
    """energy fraction of a template's P and S windows outside the rank-r basis (all stations)."""
    f, T = tf
    num = den = 0.0
    for ph, Bl in (("P", Bp), ("S", Bs)):
        w = cut(T, D.xyz(f), ph)
        for i in range(w.shape[0]):
            v = w[i].ravel()
            Q = Bl[i].reshape(Bl[i].shape[0], -1)
            best = min(float(np.sum((np.roll(w[i], s, -1).ravel() - Q.T @ (Q @ np.roll(w[i], s, -1).ravel())) ** 2))
                       for s in range(-3, 4))
            num += best
            den += float(v @ v)
    return num / max(den, 1e-30)


def source_model(Bp, Bs, e, t):
    """[(basis per station, phase window offset a, predicted phase times)] for P and S of source e at origin t."""
    x = D.xyz(e)
    return [(Bp, WIN["P"][0], t + D.tp(x, "P")), (Bs, WIN["S"][0], t + D.tp(x, "S"))]


def cols(part, i, shift, n16):
    Bl, a, tph = part
    Bi = Bl[i]
    k0 = int(round((tph[i] + a) / DT)) + shift
    m = Bi.shape[-1]
    lo, hi = max(k0, 0), min(k0 + m, n16)
    out = []
    for j in range(Bi.shape[0]):
        for c in range(3):
            v = np.zeros((3, n16))
            if hi > lo:
                v[c, lo:hi] = Bi[j, c, lo - k0:hi - k0]
            out.append(v)
    return out


def rss(y, C):
    if not C:
        return float(np.sum(y ** 2))
    A = np.stack([c.ravel() for c in C], 1)
    co, *_ = np.linalg.lstsq(A, y.ravel(), rcond=None)
    return float(np.sum((y.ravel() - A @ co) ** 2))


def fit(Y, parts):
    n16 = Y.shape[-1]
    tot = 0.0
    for i in range(Y.shape[0]):
        P = {(j, s): cols(p, i, s, n16) for j, p in enumerate(parts) for s in range(-2, 3)}
        sh = [0] * len(parts)
        for _ in range(2):
            for j in range(len(parts)):
                sh[j] = min(range(-2, 3), key=lambda s: rss(Y[i], sum((P[(m, s if m == j else sh[m])] for m in range(len(parts))), [])))
        tot += rss(Y[i], sum((P[(m, sh[m])] for m in range(len(parts))), []))
    return tot


def prepare(scenes, pool, K, r, R):
    out, left = [], 0
    for kind, info, parts, q0 in scenes:
        ids = {e["scsn_id"] for e, _ in parts}
        models, signals, held = [], [], []
        ok = True
        for k, (e, t) in enumerate(parts):
            nb = neighbours(e, pool, ids, 2 * K + 1 if kind == "C1" else K + 1, R)
            if len(nb) < (2 * K if kind == "C1" else K):
                ok = False
                break
            first = nb[:K]
            Bp, Bs = basis(first, "P", r), basis(first, "S", r)
            models.append(source_model(Bp, Bs, e, t))
            signals.append((first[0][0], first[0][1], e, t))
            hk = 2 * K if kind == "C1" else K         # held-out signal: the neighbour ranked just past those used
            held.append((nb[hk][0], nb[hk][1], e, t) if len(nb) > hk else None)   # none: excluded and counted
            for (tag, tf) in (("plus", first[0]), ("held", nb[hk] if len(nb) > hk else None)):
                if tf is not None:
                    OUTSIDE.setdefault(tag, []).append(outside_fraction(tf, Bp, Bs))
            if kind == "C1":
                sec = nb[K:2 * K]
                Bp2, Bs2 = basis(sec, "P", r), basis(sec, "S", r)
                models.append([(Bp2, WIN["P"][0], t + 0.375 + D.tp(D.xyz(e), "P")),
                               (Bs2, WIN["S"][0], t + 0.375 + D.tp(D.xyz(e), "S"))])
            ids |= {f["scsn_id"] for f, _T in nb}
        if not ok:
            left += 1
            continue
        out.append((kind, info, parts, q0, models, signals, held))
    return out, left


def synth_signal(N16, parts, sigs):
    """templates placed at the scene's sources PART BY PART (the P and S windows of the template, each at the
    source's own predicted phase time, as D2b's placed1 does; placing the whole template on P mis-times S when
    template and source differ in S-P: defect of the first version, audit 26 Dec), scaled per station to the
    whole-window energy of the real EGF they stand for (as D2b)."""
    sig = np.zeros_like(N16)
    n16 = N16.shape[-1]
    for (f, T, e, t) in sigs:
        real = D.front(ES.egf(W, e, D.CODES))
        er = np.sum(real ** 2, axis=(1, 2))
        xs = np.zeros_like(N16)
        for ph in ("P", "S"):
            a = WIN[ph][0]
            w = cut(T, D.xyz(f), ph)
            tph = t + D.tp(D.xyz(e), ph)
            m = w.shape[-1]
            for i in range(N16.shape[0]):
                k0 = int(round((tph[i] + a) / DT))
                lo, hi = max(k0, 0), min(k0 + m, n16)
                if hi > lo:
                    xs[i, :, lo:hi] += w[i, :, lo - k0:hi - k0]
        for i in range(N16.shape[0]):
            sig[i] += xs[i] * np.sqrt(er[i] / max(float(np.sum(xs[i] ** 2)), 1e-30))
    return sig


def evaluate(prepared, mode):
    n = int(ES.LEN * ES.FS)
    res = []
    for kind, info, parts, q0, models, signals, held in prepared:
        noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in D.CODES])
        noise -= noise.mean(-1, keepdims=True)
        N16 = D.front(noise)
        if mode == "real":
            raw16 = D.front(noise + sum(ES.place(ES.egf(W, e, D.CODES), n, t - ES.PRE) for e, t in parts))
        else:
            use = signals if mode == "syn" else held
            if any(u is None for u in use[:1 if kind == "C1" else len(use)]):
                continue
            raw16 = N16 + synth_signal(N16, parts, use[:1] if kind == "C1" else use)
        Y, sd = D.scaled(raw16)
        M = [[(Bi_scaled(p[0], sd), p[1], p[2]) for p in m] for m in models]
        G = min(fit(Y, M[0]), fit(Y, M[1])) - fit(Y, M[0] + M[1])
        res.append((kind, info, G, float(np.sum(Y ** 2))))
    return res


def Bi_scaled(Bl, sd):
    return Bl          # bases are normalised shapes: the noise scaling enters through Y only


def read(res, tag):
    nl = [(g, en) for k, _i, g, en in res if k == "C1"]
    med = float(np.median([en for _g, en in nl]))
    lo = [g for g, en in nl if en <= med]; hi = [g for g, en in nl if en > med]
    if min(len(lo), len(hi)) < 15:
        print(f"{tag}: fewer than 15 usable nulls in an SNR stratum ({len(lo)}, {len(hi)}): no reading", flush=True)
        return None
    thr = (float(np.percentile(lo, 95)), float(np.percentile(hi, 95)))
    det = {}
    for k, info, g, en in res:
        if k == "pair":
            det.setdefault(info[0], []).append(g > thr[1 if en > med else 0])
    print(f"{tag}: thresholds {thr[0]:.1f} / {thr[1]:.1f}; " + ", ".join(
        f"[{a}, {min(b, 1)}]: {sum(det.get((a, b), []))}/{len(det.get((a, b), []))}" for a, b in STRATA), flush=True)
    return det


NEAR = "near" in sys.argv          # D2b/D3/D4 redo with co-located pairs (review of 26 Dec, rule 39)


def scenes_for_day(seed):
    """the D2b construction (sources, quiet windows, pairs by stratum, 40 nulls) for ES.DAY with the given seed."""
    B.fetch_day()
    src = [e for e in ES.sources() if ES.egf(W, e, D.CODES) is not None]
    orig = B.day_catalogue()
    quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + ES.DAY.timestamp()
             if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
    quiet = [q for q in quiet if all(ES.RI.load_station(W, ES.DAY, s, q, q + ES.LEN) is not None for s in D.CODES)]
    print(f"day {ES.DAY.date()}: usable cal sources {len(src)}; quiet complete windows {len(quiet)}", flush=True)
    if len(src) < 40 or len(quiet) < 72:
        return None
    rng = np.random.default_rng(seed)
    rng.shuffle(quiet)
    En = {e["scsn_id"]: B.sig_energy(e) for e in src}
    pairs, use, dt_i = {s: [] for s in STRATA}, {}, 0
    for it in range(40000 if NEAR else 20000):
        a, b = rng.choice(len(src), 2, replace=False)
        e1, e2 = src[a], src[b]
        if NEAR:                       # first 20000 draws: <= 3 km; then <= 5 km for strata still short
            sep = float(np.linalg.norm(D.xyz(e1) - D.xyz(e2)))
            if sep > (3.0 if it < 20000 else 5.0):
                continue
        if En[e1["scsn_id"]] < En[e2["scsn_id"]]:
            e1, e2 = e2, e1
        if use.get(e1["scsn_id"], 0) >= 2 or use.get(e2["scsn_id"], 0) >= 2 or En[e1["scsn_id"]] <= 0:
            continue
        r = En[e2["scsn_id"]] / En[e1["scsn_id"]]
        st = next(s for s in STRATA if s[0] <= r < s[1])
        if len(pairs[st]) >= 8:
            continue
        pairs[st].append((e1, e2, ES.DTAUS[dt_i % 4], r)); dt_i += 1
        use[e1["scsn_id"]] = use.get(e1["scsn_id"], 0) + 1
        use[e2["scsn_id"]] = use.get(e2["scsn_id"], 0) + 1
        if all(len(v) >= 8 for v in pairs.values()):
            break
    if NEAR:
        for st, v in pairs.items():
            sp = [float(np.linalg.norm(D.xyz(a_) - D.xyz(b_))) for a_, b_, _d, _r in v]
            print(f"near pairs [{st[0]}, {min(st[1], 1)}]: n {len(v)}, separation max {max(sp) if sp else float('nan'):.1f} km, "
                  f"> 3 km {sum(x > 3 for x in sp)}", flush=True)
    nulls = [src[i] for i in rng.choice(len(src), min(40, len(src)), replace=False)]
    qi = iter(quiet)
    sc = [("C1", None, [(e, ES.T_ORIG)], next(qi)) for e in nulls]
    for st, v in pairs.items():
        for e1, e2, dt, r in v:
            sc.append(("pair", (st, r), [(e1, ES.T_ORIG), (e2, ES.T_ORIG + dt)], next(qi)))
    return sc


def main():
    check_cut()
    stage = sys.argv[2]
    pool = D.cal_all()
    if stage == "dev":
        sc = scenes_for_day(B.SEED)               # D2b's development scenes (07-29, seed 20270101)
        passed = {}
        skip = set(filter(None, __import__("os").environ.get("D3_SKIP", "").split(",")))   # resume after a cut:
        for v, (K, r, R) in VARIANTS.items():                                                # variants already read
            if v in skip:
                print(f"{v}: skipped (already read before the cut of 26 Dec; see the card)", flush=True)
                continue
            OUTSIDE.clear()
            prep, left = prepare(sc, pool, K, r, R)
            nh = sum(1 for p in prep for u in (p[6][:1] if p[0] == "C1" else p[6]) if u is None)
            print(f"{v} (K {K}, r {r}, R {R} km): scenes left out {left}; held-out signals missing {nh}", flush=True)
            for tag, xs in OUTSIDE.items():
                xs = np.array(xs)
                print(f"{v} {tag} template energy outside the basis: median {np.median(xs):.3f}, "
                      f"below 1 % {int((xs < 0.01).sum())}/{xs.size}", flush=True)
            det = read(evaluate(prep, "syn"), f"{v} control (+)")
            if det is None:
                continue
            ok = all(det.get(STRATA[0], [False])) and B.frac(det.get(STRATA[1], [])) >= 0.75
            print(f"{v} control: {'PASS' if ok else 'FAIL'}", flush=True)
            read(evaluate(prep, "held"), f"{v} held-out neighbour (reported, not a gate)")
            if ok:
                d = read(evaluate(prep, "real"), f"{v} real development")
                if d is not None:
                    passed[v] = B.frac(d.get(STRATA[0], []))
        if not passed:
            print("no variant passed its control: nothing to select")
            return
        best = sorted(passed, key=lambda v: (-passed[v], VARIANTS[v][1], VARIANTS[v][0]))[0]
        print(f"selected for confirmation: {best} (development fraction in [0.3, 1] {passed[best]:.2f})")
    else:
        v = sys.argv[3]
        K, r, R = VARIANTS[v]
        sc = None
        for d in (30, 27, 25):
            ES.DAY = datetime(2019, 7, d, tzinfo=timezone.utc)
            sc = scenes_for_day(20270102)
            if sc is not None:
                break
        if sc is None:
            print("no confirmation day meets the minimums: stop")
            return
        prep, left = prepare(sc, pool, K, r, R)
        print(f"confirmation {v}: scenes left out {left}", flush=True)
        det = read(evaluate(prep, "syn"), f"{v} control (+)")
        if det is None or not (all(det.get(STRATA[0], [False])) and B.frac(det.get(STRATA[1], [])) >= 0.75):
            print("control fails on the confirmation day: real scenes not read")
            return
        det = read(evaluate(prep, "real"), f"{v} confirmation")
        if det is None:
            return
        f = B.frac(det.get(STRATA[0], []))
        print(f"rule: {f:.2f} detected in [0.3, 1] ->", "separates" if f >= 0.75 else ("near (owner decides)" if f >= 0.5 else "fails"))


if __name__ == "__main__":
    main()
