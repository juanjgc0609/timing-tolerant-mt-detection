"""D2b (egf_card.md, "D2b, declared design"): noise-unit gain, energy-ratio strata, SNR-stratified nulls, day
2019-07-26. Synthetic control first; real scenes only if it passes.

    python diag/egf_d2b.py W > diag/egf_d2b_out.txt
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import egf_smoke as ES  # noqa: E402

ES.DAY = datetime(2019, 7, 26, tzinfo=timezone.utc)
import egf_d2 as D  # noqa: E402

W = D.W
SEED = 20270101
DAYS = [datetime(2019, 7, d, tzinfo=timezone.utc) for d in (29, 30, 27, 25)]
STRATA = ((0.3, 1.01), (0.1, 0.3), (0.03, 0.1), (0.0, 0.03))


def fetch_day():
    for s in D.CODES:
        for ch in ("HHE", "HHN", "HHZ"):
            k = ES.RI.day_key(ES.DAY, s, ch)
            p = W / "raw" / Path(k).name
            if not p.exists():
                try:
                    p.write_bytes(ES.RI._get(f"{ES.RI.BUCKET}/{k}"))
                except Exception as ex:
                    print("missing", k, ex, flush=True)


def day_catalogue():
    """every SCSN origin of the day (all phase files, any distance): review addendum 9 item A."""
    from concurrent.futures import ThreadPoolExecutor
    ph = W / "phases"; ph.mkdir(exist_ok=True)
    d = ES.DAY
    keys = ES.RI._list(f"event_phases/{d.year}/{d.year}_{d.timetuple().tm_yday:03d}/")

    def get(k):
        p = ph / Path(k).name
        if not p.exists():
            p.write_bytes(ES.RI._get(f"{ES.RI.BUCKET}/{k}"))
        return p
    with ThreadPoolExecutor(8) as ex:
        paths = list(ex.map(get, keys))
    cat = [e for e in (ES.RI.parse_phase(p.read_bytes().decode(errors="replace")) for p in paths) if e]
    print(f"SCSN origins that day (all phase files): {len(cat)}", flush=True)
    return [e["t"] for e in cat] + ES.all_day_origins()


def sig_energy(e):
    """signal energy of an EGF (review addendum 10 C): per station, front end from predicted P - 0.5 s to predicted
    S + 3 s, minus samples x noise variance of the window before predicted P - 0.5 s; clipped at 0; summed."""
    T = D.front(ES.egf(W, e, D.CODES))
    x = D.xyz(e)
    tP, tS = ES.PRE + D.tp(x, "P"), ES.PRE + D.tp(x, "S")
    tot = 0.0
    for i in range(T.shape[0]):
        a, b = int((tP[i] - 0.5) / D.DT), int((tS[i] + 3.0) / D.DT)
        pre = T[i, :, :max(a, 2)]
        tot += max(float(np.sum(T[i, :, a:b] ** 2)) - (b - a) * 3 * float(np.mean(pre ** 2)), 0.0)
    return tot


def frac(v):
    return sum(v) / len(v) if v else float("nan")


def main():
    chosen = None
    for day in DAYS:                                     # review addenda 12-13: first day with >= 40 and >= 72
        ES.DAY = day
        fetch_day()
        src = [e for e in ES.sources() if ES.egf(W, e, D.CODES) is not None]
        orig = day_catalogue()
        quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + ES.DAY.timestamp()
                 if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
        quiet = [q for q in quiet if all(ES.RI.load_station(W, ES.DAY, s, q, q + ES.LEN) is not None for s in D.CODES)]
        print(f"day {day.date()}: usable cal sources {len(src)}; quiet complete windows {len(quiet)}", flush=True)
        if len(src) >= 40 and len(quiet) >= 72:
            chosen = (src, quiet)
            break
    if chosen is None:
        print("no day meets >= 40 sources and >= 72 quiet windows: stop (thresholds not relaxed)")
        return
    src, quiet = chosen
    rng = np.random.default_rng(SEED)
    rng.shuffle(quiet)
    En = {e["scsn_id"]: sig_energy(e) for e in src}
    # pairs by energy-ratio stratum
    pairs, use, dt_i, zero = {s: [] for s in STRATA}, {}, 0, 0
    near = "near" in sys.argv                  # co-located redo (review addendum 19): <= 3 km, then <= 5 km
    for it in range(40000 if near else 20000):
        a, b = rng.choice(len(src), 2, replace=False)
        e1, e2 = src[a], src[b]
        if near and float(np.linalg.norm(D.xyz(e1) - D.xyz(e2))) > (3.0 if it < 20000 else 5.0):
            continue
        if En[e1["scsn_id"]] < En[e2["scsn_id"]]:
            e1, e2 = e2, e1
        if use.get(e1["scsn_id"], 0) >= 2 or use.get(e2["scsn_id"], 0) >= 2:
            continue
        if En[e1["scsn_id"]] <= 0.0:              # both signal energies 0 (e1 is the larger): skipped, counted
            zero += 1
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
    print(f"draws skipped with both signal energies 0: {zero}", flush=True)
    print("pairs per stratum: " + ", ".join(f"[{a}, {b}): {len(v)}" for (a, b), v in pairs.items()), flush=True)
    nulls = [src[i] for i in rng.choice(len(src), min(40, len(src)), replace=False)]
    qi = iter(quiet)
    pool = D.cal_all()
    n = int(ES.LEN * ES.FS)

    def prepare(parts, kind):
        ids = {e["scsn_id"] for e, _ in parts}
        srcs = []
        for e, t in parts:
            need = 2 if kind == "C1" else 1
            got = []
            for f in D.neighbours(e, pool, ids, 50):
                tf = D.template16(f)
                if tf is not None:
                    got.append((f, tf))
                if len(got) == need:
                    break
            if len(got) < need:
                return None
            for m, (f, tf) in enumerate(got):
                srcs.append([(T, tph, t + (0.375 if m == 1 else 0.0) + D.tp(D.xyz(e), ph)) for (T, tph), ph in zip(tf, "PS")])
            ids |= {f["scsn_id"] for f, _tf in got}
        return srcs

    scenes, left = [], 0
    for e in nulls:
        s = prepare([(e, ES.T_ORIG)], "C1")
        if s is None:
            left += 1; continue
        scenes.append(("C1", None, [(e, ES.T_ORIG)], next(qi), s))
    for st, v in pairs.items():
        for e1, e2, dt, r in v:
            parts = [(e1, ES.T_ORIG), (e2, ES.T_ORIG + dt)]
            s = prepare(parts, "pair")
            if s is None:
                left += 1; continue
            scenes.append(("pair", (st, r), parts, next(qi), s))
    print(f"scenes left out for lack of neighbours: {left}; nulls usable {sum(k == 'C1' for k, *_ in scenes)}", flush=True)

    def run(mode):
        res = []
        for kind, info, parts, q0, tpls in scenes:
            noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in D.CODES])
            noise -= noise.mean(-1, keepdims=True)
            N16 = D.front(noise)
            n16 = N16.shape[-1]
            if mode == "syn":
                use_ = tpls if kind != "C1" else tpls[:1]
                reals = [D.front(ES.egf(W, e, D.CODES)) for e, _t in parts]
                sig = np.zeros_like(N16)
                for m, src_ in enumerate(use_):
                    er = np.sum(reals[m] ** 2, axis=(1, 2))
                    for i in range(N16.shape[0]):
                        x = sum(D.placed1(T, tt, ts, 0, n16, i) for T, tt, ts in src_)
                        et = float(np.sum(sum(T[i] ** 2 for T, _a, _b in src_)))
                        sig[i] += x * np.sqrt(er[i] / max(et, 1e-30))
                raw16 = N16 + sig
            else:
                raw16 = D.front(noise + sum(ES.place(ES.egf(W, e, D.CODES), n, t - ES.PRE) for e, t in parts))
            Y, sd = D.scaled(raw16)
            T_s = [[(T / sd[:, None, None], tt, ts) for T, tt, ts in s_] for s_ in tpls]
            G = min(D.fit(Y, T_s[0]), D.fit(Y, T_s[1])) - D.fit(Y, T_s[0] + T_s[1])
            res.append((kind, info, G, float(np.sum(Y ** 2))))
            print(f"{mode} {kind} {'' if info is None else f'ratio {info[1]:.4f}'}: G {G:.1f}, energy {res[-1][3]:.4g}", flush=True)
        nl = [(g, en) for k, _i, g, en in res if k == "C1"]
        med = float(np.median([en for _g, en in nl]))
        lo = [g for g, en in nl if en <= med]; hi = [g for g, en in nl if en > med]
        thr = (float(np.percentile(lo, 95)), float(np.percentile(hi, 95)))
        if min(len(lo), len(hi)) < 15:
            print(f"{mode}: fewer than 15 usable nulls in an SNR stratum ({len(lo)}, {len(hi)}): no reading")
            return None
        print(f"{mode}: null energy median {med:.4g}; thresholds (p95) low-SNR {thr[0]:.1f} (n {len(lo)}),"
              f" high-SNR {thr[1]:.1f} (n {len(hi)})", flush=True)
        det = {}
        for k, info, g, en in res:
            if k != "pair":
                continue
            det.setdefault(info[0], []).append(g > thr[1 if en > med else 0])
        for st in STRATA:
            d = det.get(st, [])
            print(f"{mode}: ratio stratum [{st[0]}, {st[1] if st[1] <= 1 else 1}]: detected {sum(d)}/{len(d)}", flush=True)
        return det

    det = run("syn")
    if det is None:
        return
    a, b = det.get(STRATA[0], []), det.get(STRATA[1], [])
    if len(a) < 4 or len(b) < 4:
        print("fewer than 4 pairs in [0.3, 1] or [0.1, 0.3): no reading")
        return
    ok = all(a) and frac(b) >= 0.75
    mins = [st for st in STRATA if len(det.get(st, [])) >= 4 and frac(det[st]) >= 0.75]
    print(f"minimum detectable energy ratio with exact templates: {min(s[0] for s in mins) if mins else 'none'}"
          f" (smallest stratum lower edge with >= 75 % detected)")
    print("synthetic control:", "PASS" if ok else "FAIL: real scenes not read", flush=True)
    if not ok:
        return
    det = run("real")
    if det is None:
        return
    f = frac(det.get(STRATA[0], []))
    print(f"rule: {f:.2f} detected in [0.3, 1] ->", "separates" if f >= 0.75 else ("near (owner decides)" if f >= 0.5 else "fails"))


if __name__ == "__main__":
    main()
