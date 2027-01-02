"""V6 Hi-net path A + A' (owner 2027-01-01 23:13 UTC; card section "Propuesta para Hi-net"): n-dependent controls with
the reference taken from Hi-net itself (bootstrap by events), written before the extension data are read.

Positive control: for every judged cell (n >= 10) the (1 - 0.01/k) bootstrap CI of pos - real must contain 0, for d_rate
and for log sd ratio; likewise the f_an_w difference (k = 2 x judged cells + 1, Bonferroni). Validity: in the same run and
with the same n, minimum defects that the registered criterion calls unacceptable are injected into the pos arm:
  rate: in each cell, pos picks removed with probability 0.10 / rate_pos (the rate falls by the measure-1 tolerance);
  sd:   N(0, sqrt(3) x sd_pos) added to the pos residuals of each cell (the sd doubles: measure-2 limit 2);
  f:    f_an_w of the pos arm shifted by 0.10 (the measure-3 tolerance).
A cell (statistic) informs only if its defect makes the CI exclude 0; cells that do not inform are reported as
"sin validar", never as passing. The control is valid if each measure (rate, sd, f) has at least one informing cell;
otherwise it is "no válido por falta de potencia". It passes if valid and every informing statistic's CI contains 0.
1-D bias control: the real - inj difference of (analyst-referenced minus 1-D-referenced) pick rate, analyst blocks <= 5,
per phase; (1 - 0.01/2) CI by events must contain 0; it informs if a shift of BIAS_DEFECT = 0.10 makes it exclude 0.
Why 0.10 and not the registered 0.03: a bias difference between the arms moves the measure-1 gap one to one, and 0.10 is
the measure-1 tolerance, so 0.10 is the smallest bias that would by itself turn a passing generator into a failing one.
Known-truth check on Ridgecrest V6 (used data, 2027-01-01): with 0.03 neither phase informs (CI half-widths 0.034 P,
0.017 S at n 105/245 and 132/204), with 0.10 both do.
"""
import numpy as np

Z = None


def _ci(x, k):
    a = 0.01 / k
    x = np.asarray(x, float)
    return np.nanquantile(x, [a / 2, 1 - a / 2])


def _has0(c):
    return c[0] <= 0 <= c[1]


def _stats_all(V3, T, sels):
    return [V3.stats(T, "pos", s) for s in sels]


def _cells(st, jud):
    d = {c: st[0][c]["d_rate"] for c in jud}
    r = {c: (np.log(st[0][c]["ratio"]) if np.isfinite(st[0][c]["ratio"]) and st[0][c]["ratio"] > 0 else np.nan)
         for c in jud}
    return d, r, st[1]["d"]


def positive(V3, T, rng, nboot=2000):
    base, _ = V3.stats(T, "pos")
    jud = sorted(c for c, v in base.items() if v["n"] >= V3.MIN_CELL)
    k = 2 * len(jud) + 1
    m = len(T["fan"])
    sels = [rng.integers(0, m, m) for _ in range(nboot)]

    def cis(Tx):
        S = [_cells(s, jud) for s in _stats_all(V3, Tx, sels)]
        return ({c: _ci([s[0][c] for s in S], k) for c in jud}, {c: _ci([s[1][c] for s in S], k) for c in jud},
                _ci([s[2] for s in S], k))
    ci_d, ci_r, ci_f = cis(T)
    pos_i = V3.ARMS.index("pos")
    # defects (pos arm only)
    Td = {kk: v.copy() if hasattr(v, "copy") else v for kk, v in T.items()}
    Ts = {kk: v.copy() if hasattr(v, "copy") else v for kk, v in T.items()}
    Tf = {kk: v.copy() if hasattr(v, "copy") else v for kk, v in T.items()}
    for c in jud:
        p, b = "PS".index(c[0]), V3.BAND_NAMES.index(c[1])
        sel = (T["ph"] == p) & (T["band"] == b) & (T["arm"] == pos_i)
        rate = float(T["pk"][sel].mean()) if sel.any() else np.nan
        if np.isfinite(rate) and rate > 0:
            drop = sel & T["pk"] & (rng.random(len(sel)) < min(1.0, 0.10 / rate))
            Td["pk"] = Td["pk"].copy(); Td["pk"][drop] = False
        sp = base[c]["sd_a"]
        if np.isfinite(sp) and sp > 0:
            add = sel & T["pk"]
            Ts["res"] = Ts["res"].copy()
            Ts["res"][add] = Ts["res"][add] + rng.normal(0, np.sqrt(3) * sp, add.sum())
    Tf["fan"] = T["fan"].copy(); Tf["fan"][:, pos_i] = Tf["fan"][:, pos_i] + 0.10
    dd, _, _ = cis(Td); _, ds, _ = cis(Ts); _, _, df = cis(Tf)
    L, ok, inf = [], True, {"rate": [], "sd": [], "f": []}
    for c in jud:
        for nm, ci, cd, key in (("d_rate", ci_d[c], dd[c], "rate"), ("log sd ratio", ci_r[c], ds[c], "sd")):
            informs = not _has0(cd)
            if informs:
                inf[key].append(c)
                ok &= _has0(ci)
            L.append(f"  pos {c[0]} {c[1]:5} n {base[c]['n']:4d} {nm:13} CI [{ci[0]:+.3f}, {ci[1]:+.3f}] "
                     f"{'contains 0' if _has0(ci) else 'EXCLUDES 0'}; defect CI [{cd[0]:+.3f}, {cd[1]:+.3f}] -> "
                     f"{'informs' if informs else 'sin validar (defect not detected)'}")
    f_inf = not _has0(df)
    if f_inf:
        inf["f"].append("f_an_w"); ok &= _has0(ci_f)
    L.append(f"  pos f_an_w CI [{ci_f[0]:+.3f}, {ci_f[1]:+.3f}] {'contains 0' if _has0(ci_f) else 'EXCLUDES 0'}; "
             f"defect CI [{df[0]:+.3f}, {df[1]:+.3f}] -> {'informs' if f_inf else 'sin validar'}")
    valid = all(inf.values())
    L.append(f"  informing cells: rate {inf['rate']}, sd {inf['sd']}, f {inf['f']}; k {k} (Bonferroni)")
    if not valid:
        L.append("  positive control: NO VÁLIDO POR FALTA DE POTENCIA (a measure has no informing cell)")
        return False, L, valid
    return ok, L, valid


BIAS_DEFECT = 0.10


def bias(vals, rng, nboot=2000):
    """vals: {phase: {"real": [(event, v)], "inj": [(event, v)]}}; returns ok (None if not valid), lines."""
    L, ok, valid = [], True, True
    for ph, dd in vals.items():
        ev = sorted({e for arm in dd.values() for e, _ in arm})
        if not ev or not dd["real"] or not dd["inj"]:
            L.append(f"  bias {ph}: no blocks"); valid = False; continue
        idx = {e: i for i, e in enumerate(ev)}
        R = [(idx[e], v) for e, v in dd["real"]]; J = [(idx[e], v) for e, v in dd["inj"]]

        def diff(cnt):
            wr = np.array([cnt[i] for i, _ in R], float); wj = np.array([cnt[i] for i, _ in J], float)
            vr = np.array([v for _, v in R], float); vj = np.array([v for _, v in J], float)
            if wr.sum() == 0 or wj.sum() == 0:
                return np.nan
            return (wr @ vr) / wr.sum() - (wj @ vj) / wj.sum()
        m = len(ev)
        S = [diff(np.bincount(rng.integers(0, m, m), minlength=m)) for _ in range(nboot)]
        ci = _ci(S, 2); cd = ci + BIAS_DEFECT
        informs = not _has0(cd)
        L.append(f"  bias {ph}: difference {diff(np.ones(m)):+.3f} CI [{ci[0]:+.3f}, {ci[1]:+.3f}] "
                 f"{'contains 0' if _has0(ci) else 'EXCLUDES 0'}; shifted by {BIAS_DEFECT:.2f} -> {'informs' if informs else 'sin validar'}")
        if informs:
            ok &= _has0(ci)
        else:
            valid = False
    if not valid:
        L.append("  1-D bias control: NO VÁLIDO POR FALTA DE POTENCIA")
        return None, L
    return ok, L
