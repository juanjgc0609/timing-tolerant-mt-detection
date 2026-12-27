"""V5-COVERAGE: H1 (fidelity) against H2 (analyst selection), card section "Prueba H1 frente a H2". Diagnostic on the
confirmation data already read (Ridgecrest 2019-08-22..09-04): the confirmation's injection rerun exactly (confirm.py
settings, seed 20261231, PhaseNet), but every station with data is evaluated: reference arrival = analyst pick, else
the 1-D model (media.first_arrival, P and S), in both arms; SNR = record definition card_snr(x, x) in both arms.

    python experiments/exploratory/V5-COVERAGE/allblocks.py picks  --work /home/user/v5work
    python experiments/exploratory/V5-COVERAGE/allblocks.py report --work /home/user/v5work \
        > experiments/exploratory/V5-COVERAGE/out/allblocks_confirm.txt
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v4confirm", HERE.parent / "V4-GEN-FIX" / "confirm.py")
CF = importlib.util.module_from_spec(spec); spec.loader.exec_module(CF)
R, V3 = CF.R, CF.V3
SUB = ((0, 2), (2, 3), (3, 4), (4, 5))


def patch(W, ref="analyst", donors=Path("/home/user/v3work")):
    """donors: folder of the donors' isolated.json (default: the cloud folder V5 used; V6 passes its own)."""
    from ttmt.synth import realdata as RD
    from ttmt.synth.media import first_arrival
    from ttmt.synth.inject import card_snr
    iso = json.load(open(W / "isolated.json"))
    lat0, lon0 = iso["centre"]
    sta = iso["stations"]
    M = RD.pred_model("ridgecrest_2019")
    kx = 111.19 * np.cos(np.radians(lat0))
    src, state = {}, {"arr": []}
    for f in (W / "isolated.json", Path(donors) / "isolated.json"):
        for e in json.load(open(f))["isolated"]:
            src[e["id"]] = e
    base_arr = R.arrivals

    def arrivals(ev, codes):
        a = base_arr(ev, codes)
        flag = np.isfinite(a)
        an = a.copy()
        e = src.get(ev["id"], ev)
        for i, s in enumerate(codes):
            la, lo = sta[s][0], sta[s][1]
            X = np.hypot((lo - e["lon"]) * kx, (la - e["lat"]) * 111.19)
            for j, ph in enumerate("PS"):
                pred = float(first_arrival(M, max(e["dep"], 0.5), np.array([X]), ph)[0][0])
                if ref == "model" or not np.isfinite(a[i, j]):
                    a[i, j] = pred
                else:
                    state.setdefault("model_res", {"P": [], "S": []})[ph].append(pred - an[i, j])
        state["arr"].append((ev["id"], a.copy(), flag))
        return a

    base_probs = V3.phasenet_probs
    rec = {}

    def probs(model, xs, ts, codes):
        (eid, arr_e, fl_e), (did, arr_d, fl_d) = state["arr"][-2], state["arr"][-1]
        out = {}
        for k, arm_arr in ((0, arr_e), (1, arr_d)):
            t_start = ts[k]; to = t_start - V3.PN[0]
            out[k] = card_snr(xs[k], xs[k], V3.FS, to + arm_arr[:, 0], t_start)
        rec[eid] = dict(codes=list(codes), snr_real=[float(v) for v in out[0]], snr_inj=[float(v) for v in out[1]],
                        an_real=fl_e.tolist(), an_inj=fl_d.tolist())
        return base_probs(model, xs, ts, codes)

    R.arrivals = arrivals
    V3.phasenet_probs = probs
    return rec, state


def stage_picks(a):
    W = Path(a.work)
    a.donors = "/home/user/v3work"
    out = W / "v4_picks_ridgecrest.json"
    assert not out.exists(), "would overwrite"
    rec, state = patch(W, a.ref)
    R.stage_picks(a)
    tag = "" if a.ref == "analyst" else "_ref" + a.ref
    out.rename(W / f"allblocks_picks{tag}.json")
    json.dump(dict(rec=rec, model_res=state.get("model_res", {})), open(W / f"allblocks_snr{tag}.json", "w"))


def stage_report(a):
    W = Path(a.work)
    d = json.load(open(W / "allblocks_picks.json")); S_ = json.load(open(W / "allblocks_snr.json"))
    rec, mres = S_["rec"], S_["model_res"]
    blk = {}
    for r in d["rows"]:
        e = rec.get(r["id"])
        if e is None or r["arm"] not in ("real", "inj", "pos"):
            continue
        i = e["codes"].index(r["sta"]); j = "PS".index(r["ph"])
        arm = r["arm"]
        snr = e["snr_inj"][i] if arm == "inj" else e["snr_real"][i]
        an = e["an_inj"][i][j] if arm == "inj" else e["an_real"][i][j]
        blk.setdefault((r["id"], r["sta"], r["ph"]), {})[arm] = (snr, bool(r["picked"]), an, r["res"])
    print(f"allblocks: {len(d['events'])} events, {len(blk)} (event, station, phase) blocks")
    # control of the arrival model (card): residual of the 1-D prediction where the analyst picked
    for ph in "PS":
        x = np.abs(np.array(mres.get(ph, [])))
        print(f"1-D model vs analyst, {ph}: n {len(x)}, median |res| {np.median(x):.3f} s, p90 {np.quantile(x, .9):.3f} s"
              + ("  (P > 0.5 s: predicted part not interpretable)" if ph == "P" and np.median(x) > 0.5 else ""))
    HALF = {"P": 1.0, "S": 1.5}
    for ph in "PS":
        x = np.abs(np.array(mres.get(ph, [])))
        print(f"tolerance check {ph}: half window {HALF[ph]} s; analyst blocks with |1-D - analyst| > half window: "
              f"{np.mean(x > HALF[ph]):.3f}" + ("  (> 0.10 in S: card asks a reading with S half window 2.5 s)"
                                            if ph == "S" and np.mean(x > HALF[ph]) > 0.10 else ""))
    fb = W / "allblocks_picks_refmodel.json"
    if fb.exists():
        db = {(r["id"], r["sta"], r["ph"], r["arm"]): bool(r["picked"]) for r in json.load(open(fb))["rows"]}
        print("\nbias check (analyst-picked blocks in both arms, SNR <= 5 record, events in both runs): "
              "rate with analyst ref - rate with 1-D ref")
        for ph in "PS":
            dd = {}
            for k, v in blk.items():
                if k[2] != ph or "real" not in v or "inj" not in v or not (v["real"][2] and v["inj"][2]):
                    continue
                for arm in ("real", "inj"):
                    if v[arm][0] <= 5 and (k[0], k[1], ph, arm) in db:
                        dd.setdefault(arm, []).append(v[arm][1] - db[(k[0], k[1], ph, arm)])
            r_, i_ = np.mean(dd.get("real", [np.nan])), np.mean(dd.get("inj", [np.nan]))
            print(f"  {ph}: real {r_:+.3f} (n {len(dd.get('real', []))}), inj {i_:+.3f} (n {len(dd.get('inj', []))}), "
                  f"difference {r_ - i_:+.3f} -> {'symmetric' if abs(r_ - i_) <= 0.03 else 'ASYMMETRIC: predicted blocks not interpretable'}")
    for subset, keep in (("analyst-picked in both arms (as the confirmation)", lambda v: v["real"][2] and v["inj"][2]),
                         ("ALL stations with data", lambda v: True)):
        print(f"\n[{subset}]")
        for ph in "PS":
            B = [v for k, v in blk.items() if k[2] == ph and "real" in v and "inj" in v and keep(v)]
            mix, rr, ri, rp = [], [], [], []
            for lo, hi in SUB:
                r_ = [v["real"][1] for v in B if lo < v["real"][0] <= hi]
                i_ = [v["inj"][1] for v in B if lo < v["inj"][0] <= hi]
                p_ = [v["pos"][1] for v in B if "pos" in v and lo < v["real"][0] <= hi]
                mix.append(len(r_)); rr.append(np.mean(r_) if r_ else np.nan); ri.append(np.mean(i_) if i_ else np.nan)
                rp.append(np.mean(p_) if p_ else np.nan)
                print(f"  {ph} {lo}-{hi}: real n {len(r_):5d} rate {rr[-1]:.3f} | inj n {len(i_):5d} rate {ri[-1]:.3f}"
                      f" | pos rate {rp[-1]:.3f}")
            mix = np.array(mix, float); rr, ri, rp = map(np.array, (rr, ri, rp))
            ok = (mix > 0) & np.isfinite(ri)
            g = float(np.sum(mix[ok] * (ri[ok] - rr[ok])) / mix[ok].sum())
            gp = float(np.nansum(mix * (rp - rr)) / mix.sum())
            print(f"  {ph} <=5 reweighted to the real record-SNR mix: real {np.sum(mix * rr) / mix.sum():.3f}, "
                  f"gap inj-real {g:+.3f}; positive control pos-real {gp:+.3f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["picks", "report"])
    ap.add_argument("--work", required=True); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--ref", choices=["analyst", "model"], default="analyst",
                    help="model: 1-D reference at every station (bias check on analyst-picked blocks)")
    a = ap.parse_args()
    {"picks": stage_picks, "report": stage_report}[a.stage](a)
