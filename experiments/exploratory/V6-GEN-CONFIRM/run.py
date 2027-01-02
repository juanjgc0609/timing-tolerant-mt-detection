"""V6-GEN-CONFIRM (card.md, reviewed 9bcf657; owner 2026-12-27 03:32 UTC "Sí, Ridgecrest y Hi-net"): one run per
region of the generator confirmation with ALL stations and record SNR. Fixed before any byte of the new data is read.

Machinery = V4-GEN-FIX/run.py (arms, donor rule, PhaseNet, pick) + V5-COVERAGE/allblocks.py (every station with data,
reference = analyst pick else 1-D arrival, record SNR in both arms), with:
  - seed 20261233, donor uses <= 10 (as the V4 confirmation);
  - generator scaled on record SNR (inject snr_def="record"; pair_scale="amplitude" declared, no pairs here);
  - Hi-net: targets and donors = the v3 half of the 93 isolated (gcal half never loaded); a target is never its own
    donor (also enforced for Ridgecrest).

    python experiments/exploratory/V6-GEN-CONFIRM/run.py count  --net ridgecrest --work W --donors /home/user/v3work
    python experiments/exploratory/V6-GEN-CONFIRM/run.py picks  --net ridgecrest --work W --donors /home/user/v3work
    python experiments/exploratory/V6-GEN-CONFIRM/run.py picks  --net ridgecrest --work W --donors ... --ref model --limit 600
    python experiments/exploratory/V6-GEN-CONFIRM/run.py report --net ridgecrest --work W
  Hi-net (laptop): --net hinet --work C:/Users/juanj/ttmt/v3_hinet (donors = the same folder).
"""
import argparse
import sys
import functools
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


AB = _load("v5allblocks", ROOT / "experiments/exploratory/V5-COVERAGE/allblocks.py")
CF, R, V3 = AB.CF, AB.R, AB.V3
R.SEED = 20261233
R.MAX_USES = 10
SUBS = CF.SUB
BANDS = ("<=5", "5-15", ">15")
TOL1, TOL3, SD = 0.10, 0.10, (0.5, 2.0)


def setup(a):
    """patches common to every stage; returns (work folder holding the targets' isolated.json, donors folder)."""
    from ttmt.synth import inject as INJ
    def record(f, npos):
        @functools.wraps(f)
        def g(*args, **kw):
            if len(args) < npos:                     # snr_def not given positionally: record SNR
                kw.setdefault("snr_def", "record")
            return f(*args, **kw)
        return g
    if not getattr(INJ.solve_scale, "_v6", False):
        INJ.solve_scale = record(INJ.solve_scale, 10)
        INJ.label_snr = record(INJ.label_snr, 8)
        INJ.solve_scale._v6 = INJ.label_snr._v6 = True
    base_choose = R.choose_donor

    def choose(e, donors, *k):
        return base_choose(e, [d for d in donors if d["id"] != e["id"]], *k)      # never its own donor
    R.choose_donor = choose
    W = Path(a.work)
    if a.net == "ridgecrest":
        assert a.donors, "--donors is required for Ridgecrest"
        return W, Path(a.donors)
    import hinet_isolated_fetch as HF                                    # on sys.path through V3
    iso = json.load(open(W / "isolated.json"))
    keep = [e for e in iso["isolated"] if HF.split(e["id"]) == "v3"]
    assert all(e.get("split", "v3") == "v3" for e in keep)
    W6 = W / "v6"
    W6.mkdir(exist_ok=True)
    json.dump(dict(iso, isolated=keep), open(W6 / "isolated.json", "w"))
    R.v3_half = lambda: {e["id"] for e in keep}
    win_parent = W

    class HinetW(V3.Hinet):
        def __init__(self, _w):
            super().__init__(win_parent, iso)
    V3.Ridgecrest = HinetW
    return W6, W6


def stage_count(a):
    """record-SNR blocks per phase and sub-band of the targets with a donor, all stations with data (no PhaseNet,
    no noise draw, no waveform): the n of the power section, written before any pick."""
    W, WD = setup(a)
    iso, iso_d = json.load(open(W / "isolated.json")), json.load(open(WD / "isolated.json"))
    half = R.v3_half()
    donors = [d for d in iso_d["isolated"] if d["id"] in half]
    lat0, lon0 = iso["centre"]
    kx = 111.19 * np.cos(np.radians(lat0))
    uses, cnt, no = {}, {}, 0
    for e in sorted(iso["isolated"], key=lambda e: e["t"]):
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        dn, _ = R.choose_donor(e, donors, uses, idx, kx, lat0, lon0)
        if dn is None:
            no += 1
            continue
        uses[dn["id"]] = uses.get(dn["id"], 0) + 1
        for i in idx:
            for band in BANDS:
                for lo, hi in SUBS[band]:
                    if lo < e["snr"][i] <= hi:
                        cnt[(band, lo)] = cnt.get((band, lo), 0) + 1
    n = len(iso["isolated"])
    print(f"{a.net}: targets {n}; without donor {no} ({no / max(n, 1):.3f}); station blocks per phase with donor "
          f"(record SNR of the P window; the S cell has the same stations):")
    for k in sorted(cnt):
        print(f"  {k[0]:>5} from {k[1]:g}: {cnt[k]}")
    le5 = sum(v for k, v in cnt.items() if k[0] == "<=5")
    print(f"  <=5 total {le5}" + ("  (below 150: judged anyway, power reported; card)" if le5 < 150 else ""))


def stage_picks(a):
    W, WD = setup(a)
    a.donors = str(WD)
    a.work = str(W)
    out = W / "v4_picks_ridgecrest.json"
    assert not out.exists(), "would overwrite"
    rec, state = AB.patch(W, a.ref, WD)
    # measure 3 stays registered: f_an_w with the analyst arrivals only (target's for real/pos, donor's for inj/neg);
    # fan_w is called once per arm, in V3.ARMS order, after both arrivals() calls of the event
    base_fan, calls = V3.fan_w, {"k": 0}

    def fan(n1, x, ta, arr_abs, xyz, STA):
        arm = V3.ARMS[calls["k"] % len(V3.ARMS)]
        calls["k"] += 1
        flag = state["arr"][-1 if arm in ("inj", "neg") else -2][2]
        return base_fan(n1, x, ta, np.where(flag, arr_abs, np.nan), xyz, STA)
    V3.fan_w = fan
    R.stage_picks(a)
    tag = "" if a.ref == "analyst" else "_refmodel"
    out.rename(W / f"v6_picks_{a.net}{tag}.json")
    json.dump(dict(rec=rec, model_res=state.get("model_res", {})), open(W / f"v6_snr_{a.net}{tag}.json", "w"))


def table(d, rec, only_analyst):
    """block table in confirm.common_table's layout, record SNR of both arms from the allblocks record."""
    eid = {e["id"]: k for k, e in enumerate(d["events"])}
    B = {}
    for r in d["rows"]:
        if r["arm"] in ("real", "inj") and r["id"] in rec:
            B.setdefault((r["id"], r["sta"], r["ph"]), {})[r["arm"]] = r
    ev, ph, sta, sr, si, pr, pi, rr, ri = [], [], [], [], [], [], [], [], []
    for (i_, s, p), v in B.items():
        if "real" not in v or "inj" not in v:
            continue
        e = rec[i_]; k = e["codes"].index(s); j = "PS".index(p)
        if only_analyst and not (e["an_real"][k][j] and e["an_inj"][k][j]):
            continue
        ev.append(eid[i_]); ph.append(p); sta.append(s)
        sr.append(e["snr_real"][k]); si.append(e["snr_inj"][k])
        pr.append(v["real"]["picked"]); pi.append(v["inj"]["picked"])
        rr.append(np.nan if v["real"]["res"] is None else v["real"]["res"])
        ri.append(np.nan if v["inj"]["res"] is None else v["inj"]["res"])
    A = np.array
    return dict(ev=A(ev, int), ph=A(ph), sta=A(sta), snr_r=A(sr, float), snr_i=A(si, float), pk_r=A(pr, bool),
                pk_i=A(pi, bool), res_r=A(rr, float), res_i=A(ri, float))


def stage_report(a):
    W = Path(a.work) if a.net == "ridgecrest" else Path(a.work) / "v6"
    d = json.load(open(W / f"v6_picks_{a.net}.json"))
    S_ = json.load(open(W / f"v6_snr_{a.net}.json"))
    rec, mres = S_["rec"], S_["model_res"]
    events = d["events"]
    L = [f"V6-GEN-CONFIRM {a.net}: {len(events)} targets with donor, {len(d['skipped'])} left out; seed {d['seed']}"]
    # controls as registered (V4 run.py): on the analyst-referenced blocks of each arm (real/pos: the target's
    # analyst picks; inj/neg: the donor's). On the 1-D-referenced blocks the residual sd is that of noise picks in
    # every arm, so the negative control could not fail there by construction of the measure, not of the generator.
    def analyst(r):
        e = rec.get(r["id"])
        if e is None:
            return False
        k = e["codes"].index(r["sta"]); j = "PS".index(r["ph"])
        return bool((e["an_inj"] if r["arm"] in ("inj", "neg") else e["an_real"])[k][j])
    T = V3.table([r for r in d["rows"] if analyst(r)], events)
    st_pos, f_pos = V3.stats(T, "pos")
    st_neg, _ = V3.stats(T, "neg")
    jud = [v for v in st_pos.values() if v["n"] >= V3.MIN_CELL]
    pos_ok = (all(abs(v["d_rate"]) <= 0.02 for v in jud)
              and all(0.9 <= v["ratio"] <= 1.1 for v in jud if np.isfinite(v["ratio"])) and abs(f_pos["d"]) <= 0.02)
    negP = [v for k, v in st_neg.items() if k[0] == "P" and v["n"] >= V3.MIN_CELL]
    neg_ok = bool(negP) and all(not (0.5 <= v["ratio"] <= 2.0) for v in negP)
    medP = float(np.median(np.abs(mres.get("P", [np.nan]))))
    outS = float(np.mean(np.abs(np.array(mres.get("S", [np.nan]))) > 1.5))
    arr_ok = medP <= 0.5
    L.append(f"positive control {'PASSES' if pos_ok else 'FAILS'}; negative control {'PASSES' if neg_ok else 'FAILS'}; "
             f"1-D model median |res| P {medP:.3f} s ({'ok' if arr_ok else 'FAILS'}), S outside 1.5 s {outS:.3f}"
             + ("  (> 0.10: card asks a reading with S half window 2.5 s)" if outS > 0.10 else ""))
    # bias of the 1-D reference (card): analyst-referenced minus 1-D-referenced rate, analyst blocks <= 5, per arm
    fb = W / f"v6_picks_{a.net}_refmodel.json"
    bias_ok = None
    bvals = {}
    if fb.exists():
        db = {(r["id"], r["sta"], r["ph"], r["arm"]): r["picked"] for r in json.load(open(fb))["rows"]}
        diffs = []
        for ph in "PS":
            dd = {"real": [], "inj": []}
            for r in d["rows"]:
                if r["ph"] != ph or r["arm"] not in dd or r["id"] not in rec:
                    continue
                e = rec[r["id"]]; k = e["codes"].index(r["sta"]); j = "PS".index(ph)
                snr = e["snr_inj"][k] if r["arm"] == "inj" else e["snr_real"][k]
                if e["an_real"][k][j] and e["an_inj"][k][j] and snr <= 5 and (r["id"], r["sta"], ph, r["arm"]) in db:
                    dd[r["arm"]].append(int(r["picked"]) - int(db[(r["id"], r["sta"], ph, r["arm"])]))
                    bvals.setdefault(ph, {"real": [], "inj": []})[r["arm"]].append(
                        (r["id"], int(r["picked"]) - int(db[(r["id"], r["sta"], ph, r["arm"])])))
            df = np.mean(dd["real"] or [np.nan]) - np.mean(dd["inj"] or [np.nan])
            diffs.append(df)
            L.append(f"1-D reference bias {ph}: real {np.mean(dd['real'] or [np.nan]):+.3f} (n {len(dd['real'])}), "
                     f"inj {np.mean(dd['inj'] or [np.nan]):+.3f} (n {len(dd['inj'])}), difference {df:+.3f}")
        bias_ok = all(np.isfinite(x) and abs(x) <= 0.03 for x in diffs)
    else:
        L.append("1-D reference bias: refmodel run missing (card requires it)")
    if getattr(a, "controls", "registered") == "internal":
        # Hi-net path A + A' (card, 2027-01-01): n-dependent controls with the reference from Hi-net itself; they
        # replace the fixed positive and 1-D bias controls; negative control and 1-D arrival check unchanged
        sys.path.insert(0, str(Path(__file__).resolve().parent)); import controls_internal as CI
        rng_c = np.random.default_rng(20261235)
        pos_ok, lp, _ = CI.positive(V3, T, rng_c)
        L.append("internal controls (Hi-net, path A + A'):"); L.extend(lp)
        if fb.exists():
            # the 1-D bias control stays the registered |difference| <= 0.03 (review of 73fcc66, rules 14 and 36);
            # the internal CI below is descriptive only and decides nothing
            _, lb = CI.bias(bvals, rng_c)
            L.append("  (descriptive, decides nothing) internal CI of the 1-D bias difference:"); L.extend(lb)
        L.append(f"internal positive control {'PASSES' if pos_ok else 'FAILS or NOT VALID'}; "
                 f"1-D bias control (registered, 0.03) {'PASSES' if bias_ok else ('FAILS' if bias_ok is False else 'missing')}")
    G = R.groups(events)
    rng = np.random.default_rng(V3.SEED_BOOT)
    sels = [np.concatenate([G[i] for i in rng.integers(0, len(G), len(G))]) for _ in range(200 if a.quick else V3.NBOOT)]
    draws = [np.bincount(s_, minlength=len(events)) for s_ in sels]
    ones = np.ones(len(events), int)
    KA, KC = table(d, rec, False), table(d, rec, True)
    L.append(f"blocks: all stations {len(KA['ev'])}, analyst-picked in both arms {len(KC['ev'])}; donor groups {len(G)}")

    def cells(K, label, keep_sd):
        L.append(f"\n[{label}] phase band n_real rate_real rate_inj_rw gap [95% CI] | sd ratio [95% CI]")
        m1, m2 = {}, {}
        for ph in "PS":
            for band in BANDS:
                n, rr, rw, g, sdr = CF.cell_stats(K, ph, band, ones)
                bs = np.array([CF.cell_stats(K, ph, band, w)[3:] for w in draws], float)
                cg = np.nanquantile(bs[:, 0], [.025, .975]); cr = np.nanquantile(bs[:, 1], [.025, .975])
                judged = n >= V3.MIN_CELL
                warn = "" if not judged or (cg[0] >= -TOL1 and cg[1] <= TOL1) else "  (CI reaches beyond +-0.10)"
                L.append(f"  {ph} {band:5} {n:6d} {rr:.3f} {rw:.3f} {g:+.3f} [{cg[0]:+.3f}, {cg[1]:+.3f}] | "
                         f"{sdr:.2f} [{cr[0]:.2f}, {cr[1]:.2f}]" + ("" if judged else "  (n < 10: not judged)") + warn
                         + ("" if not judged or n >= 150 else f"  (n < 150: power at gap -0.05 = {CF.power(ph, rr, n):.2f})"))
                if judged:
                    m1[(ph, band)] = abs(g) / TOL1
                    m2[(ph, band)] = max(SD[0] / sdr, sdr / SD[1]) if np.isfinite(sdr) and sdr > 0 else np.inf
        return m1, m2
    m1, m2a = cells(KA, "measure 1: ALL stations, record SNR, reweighted to the real sub-band mix", False)
    _, m2 = cells(KC, "measures 2 (sd ratio, registered) on common analyst blocks; its gap column is descriptive", True)
    st_inj, f_inj = V3.stats(T, "inj")
    ff = np.array([V3.stats(T, "inj", s_)[1]["d"] for s_ in sels])
    m3 = abs(f_inj["d"]) / TOL3
    L.append(f"\nmeasure 3 f_an_w (analyst arrivals, registered): real {f_inj['med_b']:.3f}, inj {f_inj['med_a']:.3f}, "
             f"diff {f_inj['d']:+.3f} [{np.nanquantile(ff, .025):+.3f}, {np.nanquantile(ff, .975):+.3f}]")
    w1, w2, w2a = max(m1.values()), max(m2.values()), max(m2a.values())
    L.append(f"measure 1 worst {w1:.2f} x tol at {max(m1, key=m1.get)}; measure 2 worst {w2:.2f} x tol at "
             f"{max(m2, key=m2.get)} (all-station descriptive {w2a:.2f}); measure 3 {m3:.2f} x tol")
    worst = [w1, w2, m3]
    over = [x for x in worst if x > 1]
    zone = "Pasa" if not over else ("Cerca" if len(over) == 1 and over[0] < 1.5 else "Falla")
    # card, "Si fallan solo las medidas 2 o 3": measure 1 in, 2 out on analyst blocks but in on all stations -> Cerca
    # (possible selection, hypothesis); out on both -> Falla. Measure 3 has no all-station version (it needs analyst
    # arrivals): it keeps the registered rule. (The owner's answer on this rule is pending; card.)
    if w1 <= 1 and w2 > 1 and m3 <= 1:
        if w2a <= 1:
            zone = "Cerca (measure 2 out only on analyst blocks; possible selection, hypothesis)"
        # else: the registered rule above stands (card, clarification of 2026-12-27 ~04:00 UTC)
    n_all = len(events) + len(d["skipped"])
    f_ev = sum(s_["reason"] == "no donor" for s_ in d["skipped"]) / max(n_all, 1)
    L.append(f"targets without donor {f_ev:.3f}")
    # the card requires the 1-D bias run: in the internal mode (Hi-net path A) a missing refmodel run makes the zone not
    # valid (review of 3632ff1); the registered mode keeps its original line
    ok = pos_ok and neg_ok and arr_ok and (bias_ok is True if getattr(a, "controls", "registered") == "internal"
                                           else bias_ok is not False)
    L.append(f"zone ({a.net}): {zone}" + ("" if ok else "  -- CONTROLS NOT ALL PASSING: measures sealed, owner decides"))
    txt = "\n".join(L)
    if not ok:
        (W / f"v6_report_{a.net}_sealed.txt").write_text(txt + "\n")
        txt = "\n".join(L[:4] + ["controls fail: measures sealed until the owner decides"])
    print(txt)
    (W / f"v6_report_{a.net}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["count", "picks", "report"])
    ap.add_argument("--net", choices=["ridgecrest", "hinet"], required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--donors", default=None, help="Ridgecrest: folder of the D-3 donors (v3 half); Hi-net: unused")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--ref", choices=["analyst", "model"], default="analyst")
    ap.add_argument("--controls", choices=["registered", "internal"], default="registered",
                    help="internal: Hi-net path A + A' (card 2027-01-01), n-dependent controls from Hi-net itself")
    ap.add_argument("--quick", action="store_true", help="fewer bootstrap draws (harness check only)")
    a = ap.parse_args()
    {"count": stage_count, "picks": stage_picks, "report": stage_report}[a.stage](a)
