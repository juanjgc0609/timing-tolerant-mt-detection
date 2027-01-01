"""LIMITS runner, part E1 (a), (b), (e) and the controls (card: experiments/exploratory/LIMITS/card.md).

Status: written before any run. The real mode REFUSES to run until the pieces of rule 21 are merged: the GCAL
gcal-half Hi-net sample and its loud-stretch mask (#93), and P1's arm-D configuration for (c). The card reads the 80
windows once, with every part present. Until then only the fake end-to-end check runs:

    python experiments/exploratory/LIMITS/run.py fake --work <any empty folder>

Inputs of the real mode (laptop; no cloud default paths):
    --work   folder of tools/data/hinet_isolated_fetch.py (isolated.json, win/win_<t0>.npz: (7, 3, n) at 100 Hz)
    --sample text file with the 80 event ids of the gcal-half sample (one per line, written by #93's sample code)

Per event: every station and component with data; band-pass (primary 2-8 Hz, sensitivity 0.5-6 Hz); window
[P - 0.5 s, S + 2 s] per station (JMA picks, else the JMA2001 1-D first arrival); AR(8) whitening fitted on that
day's noise windows; lambda_hat; (a) the Gaussian oracle at alpha_1 = 30 L / 3600 and at 8.3e-9, certified with the
raw-energy bounds (O1) here; the O4 magnitude-scaling bound of amendment 1 needs its calibration events and is added
with the real mode; (b) the realisable
detector with the empirical threshold of the same window pattern slid over that day's noise windows; (e) tails.
Whitening is scale-invariant, so counts and nm/s give the same numbers.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
from ttmt import limits as L                              # noqa: E402
from ttmt.synth import realdata as RD                     # noqa: E402
from ttmt.synth.media import first_arrival                # noqa: E402

FS = 100.0
STATIONS = ["ATKH", "INWH", "NAZH", "ONIH", "THTH", "TSTH", "YNZH"]
WIN0 = -60.0                                              # event windows start 60 s before origin
BANDS = {"primary": (2.0, 8.0), "sensitivity": (0.5, 6.0)}
BUDGET, ALPHA_SEARCH = 30.0, 30.0 / (3600 * 100 * 1e4)
PRE, POST = 0.5, 2.0


def station_windows(e, sta_xyz, centre):
    """per-station [P - PRE, S + POST] in seconds after the origin (picks first, else JMA2001)."""
    M = RD.pred_model("hinet_2012")
    lat0, _ = centre
    out = {}
    for s in STATIONS:
        la, lo, _ = sta_xyz[s]
        X = np.hypot((lo - e["lon"]) * 111.19 * np.cos(np.radians(lat0)), (la - e["lat"]) * 111.19)
        pk = e.get("picks", {}).get(s, {})
        tp = pk.get("P", float(first_arrival(M, max(e["dep"], 0.5), np.array([X]), "P")[0][0]))
        ts = pk.get("S", float(first_arrival(M, max(e["dep"], 0.5), np.array([X]), "S")[0][0]))
        out[s] = (tp - PRE, ts + POST)
    return out


def day_key(pool, t):
    ks = [k for k in pool if int(k) <= t < int(k) + 86400]
    return ks[0] if ks else None


def filtered(x, band):
    out = np.full(x.shape, np.nan)
    ok = np.isfinite(x).all(-1)
    out[ok] = RD.bandpass(x[ok], FS, band)
    return out


def event_row(e, W, C, band, mask=None):
    """E1 (a), (b), (e) for one event. mask(x_noise) -> boolean keep array (the loud-stretch mask), or None."""
    x = filtered(np.load(W / "win" / f"win_{int(round(e['t'] + WIN0))}.npz")["data"], band)
    key = day_key(C["noise_pool"], e["t"])
    noise = [filtered(np.load(W / "win" / f"win_{int(round(q))}.npz")["data"], band) for q in C["noise_pool"][key]]
    if mask is not None:
        noise = [np.where(mask(nz), nz, np.nan) for nz in noise]
    win = station_windows(e, C["stations"], C["centre"])
    t_lo = min(a for a, _ in win.values())
    span = max(b for _, b in win.values()) - t_lo
    alpha1 = L.alpha_single(BUDGET, span)
    e_ev, n_ev, kurts, tail4s, noise_energy = 0.0, 0, [], [], None
    for i, s in enumerate(STATIONS):
        for j in range(3):
            if not np.isfinite(x[i, j]).all():
                continue
            segs = [nz[i, j] for nz in noise if np.isfinite(nz[i, j]).sum() > 2000]
            if len(segs) < 2:
                continue
            a, sd = L.fit_ar(segs)
            w = np.r_[np.full(L.AR_ORDER, np.nan), L.whiten(x[i, j], a, sd)]
            i0, i1 = (int(round((v - WIN0) * FS)) for v in win[s])
            en, n = L.window_energy(w, i0, i1)
            e_ev += en; n_ev += n
            wn = [np.r_[np.full(L.AR_ORDER, np.nan), L.whiten(np.nan_to_num(sg), a, sd)] for sg in segs]
            k, t4 = L.tails(np.concatenate([v[L.AR_ORDER:][np.isfinite(sg[L.AR_ORDER:])] for v, sg in zip(wn, segs)]))
            kurts.append(k); tail4s.append(t4)
            # the same window slid over the noise windows: offsets relative to the pattern's start t_lo
            rel0, rel1 = int(round((win[s][0] - t_lo) * FS)), int(round((win[s][1] - t_lo) * FS))
            width = int(round(span * FS))
            slides = [(v, off) for v in wn for off in range(L.AR_ORDER, len(v) - width, width)]
            st = np.array([L.window_energy(v, off + rel0, off + rel1)[0] for v, off in slides])
            noise_energy = st if noise_energy is None else noise_energy[:len(st)] + st[:len(noise_energy)]
    lam = L.lambda_hat(e_ev, n_ev)
    try:
        thr = L.empirical_threshold(noise_energy, alpha1)
        det_b = bool(e_ev > thr)
    except (ValueError, TypeError):
        thr, det_b = None, None                       # "threshold not estimable" (card)
    return dict(id=e["id"], n=n_ev, lam_hat=lam, span_s=span, alpha1=alpha1,
                pd_a=L.oracle_pd(lam, alpha1), cert_a_o1=L.certify(lam, L.energy_sd(lam, n_ev), alpha1),
                pd_a_search=L.oracle_pd(lam, ALPHA_SEARCH), det_b=det_b, thr_b=thr,
                n_noise_windows=0 if noise_energy is None else len(noise_energy),
                kurt_med=float(np.median(kurts)) if kurts else None,
                tail4_med=float(np.median(tail4s)) if tail4s else None)


def make_fake(W, n_ev=6, n_noise=30, seed=7):
    """fake isolated.json + windows: AR noise in counts, events 0-2 carry a strong pulse, 3-5 nothing."""
    rng = np.random.default_rng(seed)
    (W / "win").mkdir(parents=True, exist_ok=True)
    d0 = 1346598000
    sta = {s: (35.0 + 0.05 * k, 139.0 + 0.05 * (k % 3), 0.0) for k, s in enumerate(STATIONS)}

    def ar(n):
        e = rng.standard_normal(n); x = np.zeros(n)
        for t in range(2, n):
            x[t] = 1.2 * x[t - 1] - 0.5 * x[t - 2] + e[t]
        return 1e3 * x

    pool = [d0 + 600 + 200 * k for k in range(n_noise)]
    for q in pool:
        np.savez_compressed(W / "win" / f"win_{q}.npz", data=np.array([[ar(15000) for _ in range(3)]
                                                                       for _ in STATIONS]), t0=q)
    evs = []
    for k in range(n_ev):
        t = d0 + 20000 + 300 * k
        e = dict(id=f"fake:{k}", t=float(t), lat=35.1, lon=139.05, dep=8.0, mag=1.0, picks={})
        data = np.array([[ar(15000) for _ in range(3)] for _ in STATIONS])
        if k < 3:
            win = station_windows(e, sta, (35.15, 139.05))
            for i, s in enumerate(STATIONS):
                i0 = int(round((win[s][0] + PRE - WIN0) * FS))
                data[i, :, i0:i0 + 200] += 2e4 * np.sin(2 * np.pi * 5 * np.arange(200) / FS) * np.hanning(200)
        np.savez_compressed(W / "win" / f"win_{int(round(t + WIN0))}.npz", data=data, t0=t + WIN0)
        evs.append(e)
    json.dump(dict(centre=[35.15, 139.05], stations=sta, noise_pool={str(d0): pool}, isolated=evs),
              open(W / "isolated.json", "w"))
    return [e["id"] for e in evs]


def run(W, ids, band):
    C = json.load(open(W / "isolated.json"))
    by = {e["id"]: e for e in C["isolated"]}
    missing = [i for i in ids if i not in by]
    if missing:
        sys.exit(f"{len(missing)} sample ids not in isolated.json, e.g. {missing[:3]}")
    return [event_row(by[i], W, C, BANDS[band]) for i in ids]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["fake", "real"])
    ap.add_argument("--work", required=True)
    ap.add_argument("--sample")
    ap.add_argument("--band", default="primary", choices=list(BANDS))
    a = ap.parse_args()
    W = Path(a.work)
    if a.mode == "real":
        sys.exit("real mode is locked until #93 (sample, loud-stretch mask) and P1's arm-D branch are merged "
                 "(card, rule 21): the 80 windows are read once, with every part present")
    if any(W.iterdir()) if W.exists() else False:
        sys.exit("fake mode needs an empty folder")
    ids = make_fake(W)
    rows = run(W, ids, a.band)
    for r in rows:
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}))
    ok = all(r["det_b"] and r["cert_a_o1"] == 1 for r in rows[:3]) and not any(r["cert_a_o1"] == 1 for r in rows[3:])
    print("FAKE END-TO-END", "OK" if ok else "FAILS")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
