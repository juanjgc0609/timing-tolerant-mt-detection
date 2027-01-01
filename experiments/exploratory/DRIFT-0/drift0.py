"""DRIFT-0: regla en /mnt/project-files/adaptacion/DRIFT-0-regla.md (sha256 023d89ff...)."""
import csv, itertools, json, math, sys
import numpy as np
R = sys.argv[1]  # repo root
M = R + "/data/manifests/d3_ridgecrest_2019/"
ev = {r["scsn_id"]: r for r in csv.DictReader(open(M + "isolated_events.tsv"), delimiter="\t")}
st = {r["code"]: (float(r["lat"]), float(r["lon"])) for r in csv.DictReader(open(R + "/experiments/exploratory/CR04-PREVALENCE/ridgecrest_qtm/sta_atlas.csv"))}
picks = list(csv.DictReader(open(M + "isolated_picks.tsv"), delimiter="\t"))
T0 = 1564617600.0  # 2019-08-01 00:00 UTC
def doy(t): return int((t - 1546300800.0) // 86400) + 1
rows = []
for p in picks:
    e = ev[p["scsn_id"]]; la, lo = st[p["station"]]
    t = float(e["origin_utc_epoch"]); el, eo, z = float(e["lat"]), float(e["lon"]), float(e["depth_km"])
    dx = (lo - eo) * 111.19 * math.cos(math.radians(0.5 * (la + el))); dy = (la - el) * 111.19
    rows.append((p["station"], p["phase"], float(p["travel_time_s"]), math.sqrt(dx*dx + dy*dy + z*z), math.atan2(dx, dy), doy(t), t >= T0))
def cells(rows):
    out = {}
    for s, ph, tt, d, az, dd, late in rows: out.setdefault((s, ph), []).append((tt, d, az, dd, late))
    return out
def geom(a):
    d = a[:, 1]; return np.column_stack([np.ones(len(a)), d, d*d, np.sin(a[:, 2]), np.cos(a[:, 2])])
def fit(y, G, ind):
    Q, _ = np.linalg.qr(G); ry = y - Q @ (Q.T @ y); ri = ind - Q @ (Q.T @ ind)
    return float(ri @ ry / (ri @ ri))
DAYS = list(range(206, 220))
def analyse(rows, label="week", B=2000, seed=20270101):
    rng = np.random.default_rng(seed); res = {}
    for key, L in sorted(cells(rows).items()):
        a = np.array(L, float)
        lab = a[:, 4] if label == "week" else (a[:, 3] % 2 == 0).astype(float)
        if min((lab == 1).sum(), (lab == 0).sum()) < 50: res[key] = None; continue
        G = np.column_stack([geom(a), lab]); beta, *_ = np.linalg.lstsq(G, a[:, 0], rcond=None)
        keep = np.abs(a[:, 0] - G @ beta) <= 1.0; a, lab = a[keep], lab[keep]
        y, Gg, dday = a[:, 0], geom(a), a[:, 3].astype(int)
        dobs = fit(y, Gg, lab)
        # exact permutation of the period label among days (7 of 14)
        if label == "week": grp1 = [d for d in DAYS if d >= 213]
        else: grp1 = [d for d in DAYS if d % 2 == 0]
        k = len(grp1); cnt = 0; n = 0
        Q, _ = np.linalg.qr(Gg); ry = y - Q @ (Q.T @ y)
        for comb in itertools.combinations(DAYS, k):
            ind = np.isin(dday, comb).astype(float); ri = ind - Q @ (Q.T @ ind)
            den = ri @ ri
            if den < 1e-9: continue
            n += 1; cnt += abs(ri @ ry / den) >= abs(dobs) - 1e-12
        p = cnt / n
        g1 = [d for d in DAYS if d in grp1]; g0 = [d for d in DAYS if d not in grp1]
        bs = []
        byday = {d: np.where(dday == d)[0] for d in DAYS}
        for _ in range(B):
            sel = np.concatenate([byday[d] for d in rng.choice(g0, len(g0))] + [byday[d] for d in rng.choice(g1, len(g1))])
            try: bs.append(fit(y[sel], Gg[sel], lab[sel]))
            except Exception: pass
        lo_, hi_ = np.percentile(bs, [2.5, 97.5])
        res[key] = dict(n=int(len(y)), n_out=int((~keep).sum()), delta=dobs, lo=float(lo_), hi=float(hi_), p=p,
                        rmse=float(np.sqrt(np.mean((ry - 0) ** 2))))
    ks = [k for k, v in res.items() if v]; ps = sorted(ks, key=lambda k: res[k]["p"]); m = len(ks); run = 0.0
    for i, k in enumerate(ps):
        run = max(run, min(1.0, (m - i) * res[k]["p"])); res[k]["p_holm"] = run
        res[k]["flag"] = bool(run < 0.05 and abs(res[k]["delta"]) >= 0.05)
    return res
def show(title, res):
    print(f"\n== {title}")
    print("cell       n  out   delta_s   95%CI(days)          p_perm  p_holm  flag")
    for k, v in sorted(res.items()):
        if not v: print(f"{k[0]:5s}{k[1]}  insuficiente"); continue
        print(f"{k[0]:5s}{k[1]} {v['n']:5d} {v['n_out']:4d} {v['delta']:+.4f}  [{v['lo']:+.4f},{v['hi']:+.4f}]  {v['p']:.4f}  {v['p_holm']:.4f}  {'SI' if v['flag'] else '-'}")
    print("celdas marcadas:", sum(1 for v in res.values() if v and v['flag']), "de", sum(1 for v in res.values() if v))
    return res
out = {}
out["Q1"] = show("Q1 semana 2 vs semana 1", analyse(rows))
pos = [(s, ph, tt + (0.10 if (s == "CLC" and ph == "P" and late) else 0.05 if (s == "MPM" and ph == "P" and late) else 0.0), d, az, dd, late) for s, ph, tt, d, az, dd, late in rows]
out["pos"] = show("Control positivo (+0.10 CLC P, +0.05 MPM P en semana 2)", analyse(pos))
out["neg"] = show("Control negativo (dia par vs impar)", analyse(rows, label="parity"))
# Q2 descriptive
E = np.array([[float(e["origin_utc_epoch"]), float(e["mag"]), float(e["snr_med"]), float(e["n_sta"]), float(e["depth_km"]),
               math.hypot((float(e["lon"]) + 117.64063) * 111.19 * math.cos(math.radians(35.8)), (float(e["lat"]) - 35.80308) * 111.19)] for e in ev.values()])
dd = np.array([doy(t) for t in E[:, 0]]); rng = np.random.default_rng(20270101)
print("\n== Q2 P(X) por periodo (mediana semana1, semana2, cociente 2/1, IC95 bootstrap por dias)")
names = ["eventos/dia", "magnitud", "snr_med", "n_sta", "prof_km", "dist_centro_km"]
def stat(idx_days, j):
    sel = np.concatenate([np.where(dd == d)[0] for d in idx_days])
    return len(sel) / len(idx_days) if j == -1 else float(np.median(E[sel, j]))
g0 = list(range(206, 213)); g1 = list(range(213, 220))
for j, nm in zip([-1, 1, 2, 3, 4, 5], names):
    a0, a1 = stat(g0, j), stat(g1, j)
    bs = [stat(list(rng.choice(g1, 7)), j) / stat(list(rng.choice(g0, 7)), j) for _ in range(2000)]
    print(f"{nm:15s} {a0:8.3f} {a1:8.3f}  {a1/a0:6.3f} [{np.percentile(bs,2.5):.3f},{np.percentile(bs,97.5):.3f}]")
print("eventos por dia:", {int(d): int((dd == d).sum()) for d in DAYS})
print("\n== Q3 fraccion de eventos con pick P por estacion y dia (206..219)")
P = {}
for p in picks:
    if p["phase"] == "P": P.setdefault(p["station"], set()).add(p["scsn_id"])
for s in sorted(st):
    if s not in P: continue
    fr = [np.mean([eid in P[s] for eid, e in ev.items() if doy(float(e['origin_utc_epoch'])) == d]) for d in DAYS]
    print(f"{s:5s}", " ".join(f"{x:.2f}" for x in fr))
json.dump({k: {f"{a}_{b}": v for (a, b), v in r.items()} for k, r in out.items() if isinstance(r, dict)}, open(sys.argv[2], "w"), indent=1)
