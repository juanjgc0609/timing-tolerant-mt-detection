"""p1_cal_card.md §1-§2 (declared before running): the GCAL C4t calibration file for P1's arm D, built on the 550
GCAL confirmation events of Ridgecrest (not P1 targets), with a split-half check, and the onset-to-peak lag of the
4.5 Hz matched filter (with the 2 Hz positive control). Reads only the day files of those events (sha256-checked
by confirm_ext); no tune waveform, no P1 record. Run from experiments/exploratory/GCAL with both TTMT_*_ROOT:
    python p1_cal.py --work <confirm_ext work dir> [--out p1_calibration_ridgecrest.json]"""
import argparse, hashlib, importlib.util, json, sys, warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
sys.argv, _args = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import run as G                                                           # noqa: E402
from ttmt import gcal as GC                                               # noqa: E402
from ttmt import datasets as DS                                           # noqa: E402
from ttmt.kernel import Kernel, LEGACY                                    # noqa: E402
from ttmt.radiation import basis                                          # noqa: E402

FC, FC_RAY = 4.5, 4.0
SPLIT = "p1cal-v1"
LAG_WIN = (-0.5, 1.0)
LAG_CTRL = (0.21, 0.30)
GAIN_BOUNDS, DELAY_MAX = (0.2, 5.0), 1.0
NAMES = []
MASK = [False]                # p1_cal_card §17.3; False = registered behaviour
EXEMPT_CAP = 1.5              # p1_cal_card §17.8: an exempt delay must still be below this (s)
EXEMPT = []                   # p1_cal_card §17.7: (station, phase) whose delay is not bounded (owner-approved change)
ITERS = [200]                 # p1_cal_card §17.5; 200 = registered
RIDGE = [None]                # p1_cal_card §17.4; None = registered run.RIDGE
EXCL = []                     # (station, phase) left out (p1_cal_card §16, owner 2026-12-26: TOW2 S); [] = registered


def half(sid):
    u = int.from_bytes(hashlib.sha256(f"{sid}|{SPLIT}".encode()).digest()[:8], "little") / 2 ** 64
    return "A" if u < 0.5 else "B"


def load(work, ids=None):
    """ids: scsn ids to load (default: the 550 confirm_ext rows)."""
    for f, h in G.D3_SHA.items():
        if hashlib.sha256((G.D3 / f).read_bytes()).hexdigest() != h:
            sys.exit(f"{f}: sha256 differs: stop")
    if ids is None:
        ids = [r["scsn_id"] for r in json.load(open("confirm_ext.json"))["rows"]]
    ev = {e["scsn_id"]: e for e in G._tsv(G.D3 / "isolated_events.tsv")}
    pk = {}
    for p in G._tsv(G.D3 / "isolated_picks.tsv"):
        pk.setdefault(p["scsn_id"], {})[(p["station"], p["phase"])] = float(p["travel_time_s"])
    man = json.load(open(G.ROOT / "data/manifests/synth" / f"{G.RC_SET}.json"))
    names, STA = list(man["stations"]), np.asarray(man["xyz"], float)
    from ttmt.synth import realdata as RD
    model = RD.pred_model(man["dataset"])
    src = set(man["source_meta"]["ids"])
    t0e = __import__("obspy").UTCDateTime(DS.RIDGECREST.t0_utc).timestamp
    if {G.source_key("ridgecrest_2019", float(ev[i]["origin_utc_epoch"]) - t0e) for i in ids} & src:
        sys.exit("a tune EGF source (P1 target) among the calibration events: stop")
    centre = DS.RIDGECREST.frame()
    _s, sens = DS.RIDGECREST.stations(names, centre)
    spec = importlib.util.spec_from_file_location("ri", G.ROOT / "tools/data/ridgecrest_isolated.py")
    RI = importlib.util.module_from_spec(spec); spec.loader.exec_module(RI)
    out = []
    for i in ids:
        e = ev[i]; te = float(e["origin_utc_epoch"]); a0 = te - G.WIN[0]
        d = datetime.fromtimestamp(te, timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
        seg = np.zeros((len(names), 3, int(round((G.WIN[0] + G.WIN[1]) * 100)))); have = np.zeros(len(names), bool)
        for k, s in enumerate(names):
            xs = RI.load_station(Path(work), d, s, a0, te + G.WIN[1])
            if xs is not None:
                seg[k] = xs / sens[k][:, None]; have[k] = True
        X, Y = DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre)
        arr = np.full((len(names), 2), np.nan)
        for k, s in enumerate(names):
            for b, ph in enumerate("PS"):
                if have[k] and (s, ph) in pk.get(i, {}):
                    arr[k, b] = te + pk[i][(s, ph)]
        out.append(dict(id=i, te=te, a0=a0, x=np.array([float(X), float(Y), float(e["depth_km"])]), seg=seg,
                        have=have, arr=arr))
    return out, names, STA, model


def front(seg, fc, have):
    """matched output divided by each station's sd from its own pre-origin noise [t-28, t-3] s; a station without
    data (have False) gets sd inf, so its read rows and its operator rows are 0 (never a huge weight)."""
    N = G.n1()
    K = LEGACY if fc == 2.0 else Kernel(fc=fc)
    R = K.matched(N.pre16(seg))[0]
    pre = R[:, :, 32:int(29 * 16) - 32]                                  # [t-28, t-3] s (2 s filter edges dropped)
    sd = np.where(have, N.station_sd(pre), np.inf)
    if np.any(have & ~(sd > 0)):
        sys.exit("a station with data has zero pre-origin noise: stop")
    return np.where(have[:, None, None], R / np.where(have, sd, 1.0)[:, None, None], 0.0), sd


def _bounded(dl):
    """delays checked against DELAY_MAX: every row except the §17.7 exemptions (default none)."""
    dl = np.array(dl, float)
    for st, ph in EXEMPT:
        k = (NAMES.index(st), "PS".index(ph))
        if abs(dl[k]) < EXEMPT_CAP:                   # within the cap: not bounded by DELAY_MAX; above it: fails
            dl[k] = 0.0
    return dl


def rows_for(E, fc, STA, model):
    N = G.n1(); out = []
    for e in E:
        R, sd = front(e["seg"], fc, e["have"])
        w = G.ray1d()._weights(sd)                                        # 0 on stations without data
        wp = w[w > 0]
        if wp.size and wp.max() > 1e3 * np.median(wp):                    # control: no runaway weight
            sys.exit(f"{e['id']}: a weight above 1e3 x the median: stop")
        tt = G._tt(model, e["x"], STA)
        v = N.read_at_best(R, e["arr"], e["a0"]).reshape(-1)
        d = e["arr"] - (e["te"] + tt.T)
        if MASK[0]:                                                       # §17.3: unpicked = missing, not zero
            miss = [(NAMES[i], "PS"[b]) for i in range(len(NAMES)) for b in range(2) if not np.isfinite(e["arr"][i, b])]
            if miss:
                rows = GC.excluded_rows(NAMES, miss)
                w = w.copy(); w[rows] = 0.0; v = v.copy(); v[rows] = 0.0
        if EXCL:                                                          # §16: rows out of fit, read and delays
            rows = GC.excluded_rows(NAMES, EXCL)
            w = w.copy(); w[rows] = 0.0; v = v.copy(); v[rows] = 0.0
            d = d.copy()
            for st, ph in EXCL:
                d[NAMES.index(st), "PS".index(ph)] = np.nan
        out.append(dict(e, R=R, w=w, tt=tt, v=v, d=d))
    return out


def fit(rows, ns, STA, model):
    Gs = [r["w"][:, None] * GC.base("ray_fs", r["x"], STA, model) for r in rows]
    vs = [r["v"] / max(np.linalg.norm(r["v"]), 1e-300) for r in rows]
    D = [np.linalg.norm(STA - r["x"], axis=1) for r in rows]
    T = [r["tt"] for r in rows]
    p3 = GC.fit_attenuation(Gs, vs, D, T)
    A = [GC.attenuation_rows(d, t, p3)[:, None] * g for g, d, t in zip(Gs, D, T)]
    lam = RIDGE[0] if RIDGE[0] is not None else G.RIDGE
    it = ITERS[0]
    c4 = GC.fit_gains(A, vs, ns, ridge=lam, iters=it)
    c4b = GC.fit_gains(A, vs, ns, ridge=lam, iters=it + 1)
    if EXCL:
        c4, c4b = c4.copy(), c4b.copy()
        c4[GC.excluded_rows(NAMES, EXCL)] = 0.0; c4b[GC.excluded_rows(NAMES, EXCL)] = 0.0
    with np.errstate(all="ignore"):
        dl = np.nan_to_num(np.nanmedian(np.stack([r["d"] for r in rows]), axis=0))
    return {"c4": c4, "p3": p3, "delays": dl, "converged": bool(np.max(np.abs(c4 - c4b)) < 1e-8)}


def f_at(R, arr_like_t, a0, Gw):
    N = G.n1()
    v = N.read_at_best(R, arr_like_t, a0).reshape(-1)
    return GC.frac(basis(Gw), v)


def split_check(rc, rr, ns, STA, model):
    res = {}
    for h_fit, h_eval in (("A", "B"), ("B", "A")):
        F = fit([r for r in rc if half(r["id"]) == h_fit], ns, STA, model)
        Fr = fit([r for r in rr if half(r["id"]) == h_fit], ns, STA, model)       # ray's delays, 4 Hz read
        rows = []
        for r, q in zip(rc, rr):
            if half(r["id"]) != h_eval:
                continue
            a = GC.attenuation_rows(np.linalg.norm(STA - r["x"], axis=1), r["tt"], F["p3"])
            Gc = r["w"][:, None] * ((F["c4"] * a)[:, None] * GC.base("ray_fs", r["x"], STA, model))
            Gr = q["w"][:, None] * GC.base("ray", q["x"], STA, model)
            pred = r["te"] + r["tt"].T
            rows.append({"id": r["id"], "cand": f_at(r["R"], pred + F["delays"], r["a0"], Gc),
                         "ray": f_at(q["R"], pred, q["a0"], Gr),
                         "ray_d": f_at(q["R"], pred + Fr["delays"], q["a0"], Gr)})
        res[f"fit{h_fit}_eval{h_eval}"] = dict(G._boot(rows, ("cand",), "id", G.SEED_BOOT,
                                                       base={"cand": ("ray", "ray_d")})["cand"], n=len(rows))
    return res


def lag(E, fc):
    """median onset-to-peak lag (s) of the 3-component norm of the matched output, analyst picks with peak >= 3 sd."""
    out = []
    for e in E:
        R, _sd = front(e["seg"], fc, e["have"])
        Eg = np.sqrt((R * R).sum(1))
        for k in range(len(e["have"])):
            for b in range(2):
                t = e["arr"][k, b]
                if not np.isfinite(t):
                    continue
                j0 = int(np.floor((t + LAG_WIN[0] - e["a0"]) * 16)); j1 = int(np.ceil((t + LAG_WIN[1] - e["a0"]) * 16))
                if j0 < 0 or j1 > Eg.shape[-1]:
                    continue
                j = j0 + int(np.argmax(Eg[k, j0:j1]))
                if Eg[k, j] >= 3.0:
                    out.append(e["a0"] + j / 16.0 - t)
    out = np.asarray(out)
    return {"lag_s": float(np.median(out)), "iqr": np.quantile(out, [0.25, 0.75]).tolist(), "n": int(out.size)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--work", required=True)
    ap.add_argument("--out", default="p1_calibration_ridgecrest.json"); ap.add_argument("--report", default="p1_cal.json")
    ap.add_argument("--fc", type=float, default=FC, help="candidate matched filter (owner 2026-12-26: 2.0)")
    ap.add_argument("--mask-unpicked", action="store_true", help="§17.3: unpicked station/phase out of the fit")
    ap.add_argument("--exempt-delay", action="append", default=[], help="§17.7: STATION:PHASE delay not bounded")
    ap.add_argument("--iters", type=int, default=200, help="§17.5: ALS iterations (registered 200)")
    ap.add_argument("--ridge", type=float, default=None, help="§17.4: gain ridge towards 1 (default registered 0.1)")
    ap.add_argument("--exclude", action="append", default=[], help="STATION:PHASE left out (§16), repeatable")
    ap.add_argument("--lag-by-network", action="store_true",
                    help="§16: the lag control is the per-network lag confirmed in §12.5 (owner 2026-12-26), not LAG_CTRL")
    a = ap.parse_args(_args)
    FC = a.fc
    EXCL[:] = [tuple(x.split(":")) for x in a.exclude]
    MASK[0] = a.mask_unpicked; RIDGE[0] = a.ridge; ITERS[0] = a.iters
    EXEMPT[:] = [tuple(x.split(":")) for x in a.exempt_delay]
    E, names, STA, model = load(a.work)
    NAMES[:] = names
    if EXCL:
        GC.excluded_rows(names, EXCL)                                     # stops on an unknown name
        print(f"excluded (station, phase): {EXCL}")
    ns = len(names)
    miss = int(sum((~e["have"]).sum() for e in E)); nmiss = int(sum((~e["have"]).any() for e in E))
    print(f"stations without data: {miss} station-events in {nmiss} events (rows set to 0 in v and G)")
    print(f"calibration events: {len(E)} (GCAL confirmation, Ridgecrest gcal half); halves "
          f"A {sum(half(e['id']) == 'A' for e in E)}, B {sum(half(e['id']) == 'B' for e in E)}")
    L2, L45 = lag(E, 2.0), lag(E, FC)
    ctrl_ok = LAG_CTRL[0] <= L2["lag_s"] <= LAG_CTRL[1]
    if a.lag_by_network:
        ctrl_ok = True
        print("lag control: the per-network lag confirmed in p1_cal_card §12.5 (owner 2026-12-26) replaces LAG_CTRL")
    print(f"lag control 2 Hz: {L2['lag_s']:.3f} s IQR {L2['iqr']} n {L2['n']} ({'passes' if ctrl_ok else 'FAILS'})")
    print(f"lag 4.5 Hz: {L45['lag_s']:.3f} s IQR {L45['iqr']} n {L45['n']}" + ("" if ctrl_ok else " (NOT reported: control fails)"))
    rc, rr = rows_for(E, FC, STA, model), rows_for(E, FC_RAY, STA, model)
    F = fit(rc, ns, STA, model)
    sc = split_check(rc, rr, ns, STA, model)
    keep = np.ones(6 * ns, bool)
    if EXCL:
        keep[GC.excluded_rows(names, EXCL)] = False
    g = F["c4"][keep].reshape(-1, 3)[:, 0]
    sane = bool(GAIN_BOUNDS[0] <= g.min() and g.max() <= GAIN_BOUNDS[1] and np.all(np.abs(np.nan_to_num(_bounded(F["delays"]))) < DELAY_MAX)
                and F["converged"])
    split_ok = all(v["ci95"][0] > 0 for v in sc.values())
    for k, v in sc.items():
        print(f"split {k}: C4t vs best 1-D ray {v['gain']:+.1%} [95 % {v['ci95'][0]:+.1%}, {v['ci95'][1]:+.1%}] n {v['n']}")
    k = int(np.argmax(np.abs(np.nan_to_num(_bounded(F["delays"])))))
    print(f"largest |delay|: {NAMES[k // 2] if NAMES else k // 2} {'PS'[k % 2]}")
    print(f"gains [{g.min():.2f}, {g.max():.2f}], |delay| max {np.abs(F['delays']).max():.2f} s, converged "
          f"{F['converged']}, p3 {F['p3']}")
    ok = sane and split_ok and ctrl_ok
    print(f"calibration file: {'PASSES' if ok else 'FAILS'} (split {split_ok}, sanity {sane}, lag control {ctrl_ok})")
    rep = {"lag_2hz": L2, "lag_45hz": L45, "lag_control_passes": ctrl_ok, "split": sc, "sanity": sane,
           "passes": ok, "n_events": len(E), "missing_station_events": miss, "events_with_missing": nmiss}
    if ok:
        cal = {"c4": F["c4"].tolist(), "p3": list(F["p3"]), "delays": F["delays"].tolist(), "matched_fc": FC,
               "stations": names, "not_p1_targets": True, "excluded": [list(x) for x in EXCL],
               "delay_exempt": [list(x) for x in EXEMPT],
               "calibration_events": {"source": "GCAL confirmation (card §18), D-3 gcal half", "dataset": "ridgecrest_2019",
                                      "scsn_id": [e["id"] for e in E]}}
        if FC != 2.0:                  # §17.11 review: a network median, not a confirmed lag; arm D refuses it
            cal["lag_s"] = round(L45["lag_s"], 4)
            cal["lag_confirmed"] = False
        Path(a.out).write_text(json.dumps(cal, indent=1))
        rep["file_sha256"] = hashlib.sha256(Path(a.out).read_bytes()).hexdigest()
        print(f"wrote {a.out} sha256 {rep['file_sha256']}")
    json.dump(rep, open(a.report, "w"), indent=1, default=float)
