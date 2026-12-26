"""D-3 Hi-net: isolated real events for V-3, on the laptop only (card experiments/exploratory/V3-GEN-REALISM/card.md).

NIED credentials come from the environment (HINET_USER, HINET_PASS): never in a file, a commit or the chat. Raw files
(JMA readings, win32, SAC) stay under --work on the laptop (C:/Users/juanj/ttmt/v3_hinet); none goes to the repository.
Needs HinetPy==0.9.1 and the win32 tools (catwin32, win2sac_32) that HinetPy calls.

Stages:
  arrivals  JMA arrival-time files for the window (HinetPy get_arrivaltime, span <= 7 days) + MANIFEST.tsv
  parse     JMA hypocentre + phase records -> events.json; stops after printing the first records unless --confirmed
            (the record layout below follows the JMA format description and MUST be checked by eye on the real file
            first: this has not been verified)
  select    region (30 km of the centroid of the 7 stations) + isolation (+-30 s) -> candidates.json; quiet 150 s
            noise windows (no origin within 60 s), a seeded pool per day
  waves     continuous win32 (network 0101) around every candidate [t - 60, t + 90] and every pool window -> SAC ->
            npz windows (7, 3, n) counts at 100 Hz (E, N, U), NaN rows for missing stations
  snr       SNR_med on >= 5 of 7 stations -> isolated.json (same schema as tools/data/ridgecrest_isolated.py)
Then: python experiments/exploratory/V3-GEN-REALISM/run.py picks --net hinet --work <work>  (and report).
"""
import argparse
import hashlib
import json
import os
import sys
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import numpy as np

STATIONS = ["ATKH", "INWH", "NAZH", "ONIH", "THTH", "TSTH", "YNZH"]
JST = timezone(timedelta(hours=9))
DAY0, NDAYS = datetime(2012, 9, 3, tzinfo=JST), 14
REGION_KM, ISO_S, MIN_STA, SNR_MIN = 30.0, 30.0, 5, 8.0
WIN, LEN, QUIET = (-60.0, 90.0), 150.0, 60.0
POOL_MIN = 20
FS = 100.0


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def client():
    u, p = os.environ.get("HINET_USER"), os.environ.get("HINET_PASS")
    if not u or not p:
        sys.exit("set HINET_USER and HINET_PASS in the environment (never in a file)")
    from HinetPy import Client
    return Client(u, p)


def days(n=NDAYS):
    return [DAY0 + timedelta(days=i) for i in range(n)]


def split(event_id):
    """the D-3 split declared on 26 December 2026 (tools/data/d3_split.py), on the JMA event id: first 8 bytes of
    sha256(f"{id}|d3-split-v1"), little-endian, / 2^64 < 0.5 -> 'gcal' (GCAL measures there only), else 'v3'."""
    u = int.from_bytes(hashlib.sha256(f"{event_id}|d3-split-v1".encode()).digest()[:8], "little") / 2 ** 64
    return "gcal" if u < 0.5 else "v3"


def stage_arrivals(W, a):
    c = client()
    raw = W / "jma"; raw.mkdir(parents=True, exist_ok=True)
    rows, d = [], DAY0.date()
    end = DAY0.date() + timedelta(days=a.ndays)
    while d < end:
        span = min(7, (end - d).days)
        f = raw / f"measure_{d:%Y%m%d}_{span}.txt"
        if not f.exists() or f.stat().st_size == 0:
            c.get_arrivaltime(d, span, filename=str(f))
        rows.append(f"{f.name}\t{f.stat().st_size}\t{sha(f)}")
        d += timedelta(days=span)
    (W / "jma" / "MANIFEST.tsv").write_text("file\tbytes\tsha256\n" + "\n".join(rows) + "\n")


def _f(s, scale=1.0):
    s = s.strip()
    return float(s) * scale if s and s.replace(".", "").replace("-", "").isdigit() else None


def parse_hypo(ln):
    """JMA hypocentre record (type J): cols 2-5 year, 6-7 month, 8-9 day, 10-11 hour, 12-13 minute, 14-17 second
    (x0.01), 22-24 lat deg, 25-28 lat min (x0.01), 33-36 lon deg, 37-40 lon min (x0.01), 45-49 depth (x0.01 km),
    53-54 magnitude (x0.1). Times JST. [to check on the real file]"""
    y, mo, d, h, mi = int(ln[1:5]), int(ln[5:7]), int(ln[7:9]), int(ln[9:11]), int(ln[11:13])
    sec = _f(ln[13:17], 0.01)
    t = datetime(y, mo, d, h, mi, tzinfo=JST).timestamp() + (sec or 0.0)
    lat = int(ln[21:24]) + (_f(ln[24:28], 0.01) or 0.0) / 60.0
    lon = int(ln[32:36]) + (_f(ln[36:40], 0.01) or 0.0) / 60.0
    dep = _f(ln[44:49], 0.01)
    mag = ln[52:54].strip()
    m = float(mag) / 10.0 if mag.lstrip("-").isdigit() else None
    return dict(t=t, lat=lat, lon=lon, dep=dep if dep is not None else 0.0, mag=m)


def parse_phase(ln, t_origin):
    """JMA phase record: cols 1-6 station code, 16-17 day, 18-21 phase name 1, 22-23 hour, 24-25 minute,
    26-29 second (x0.01) of phase 1, 30-33 phase name 2, 34-37 second (x0.01) of phase 2 in the same minute.
    Returns (code, {'P': travel time, 'S': travel time}). [to check on the real file]"""
    code = ln[0:6].strip()
    out = {}
    try:
        day, hh, mm = int(ln[15:17]), int(ln[21:23]), int(ln[23:25])
    except ValueError:
        return code, out
    o = datetime.fromtimestamp(t_origin, JST)
    base = datetime(o.year, o.month, day, hh, mm, tzinfo=JST).timestamp()
    for name, sec in ((ln[17:21], ln[25:29]), (ln[29:33], ln[33:37])):
        ph = name.strip().upper()
        s = _f(sec, 0.01)
        if s is None or not ph:
            continue
        k = "P" if ph.startswith(("P", "EP", "IP")) else ("S" if ph.startswith(("S", "ES", "IS")) else None)
        if k and k not in out:
            out[k] = base + s - t_origin
    return code, out


def stage_parse(W, a):
    files = sorted((W / "jma").glob("measure_*.txt"))
    ev, cur = [], None
    for f in files:
        for ln in f.read_text(errors="replace").splitlines():
            if ln.startswith("J"):
                cur = dict(parse_hypo(ln), id=f"jma:{ln[1:17]}", picks={}, raw=ln)
                ev.append(cur)
            elif cur is not None and ln.strip() and not ln.startswith(("C", "M", "E")):
                code, ph = parse_phase(ln, cur["t"])
                for s in STATIONS:
                    if code.endswith(s) and ph:
                        cur["picks"].setdefault(s, {}).update(ph)
    if not a.confirmed:
        for e in ev[:3]:
            print(json.dumps(e, default=str, indent=1))
        sys.exit("check the parsed records above against the raw file by eye, then rerun with --confirmed")
    for e in ev:
        e.pop("raw", None)
    json.dump(ev, open(W / "events.json", "w"))
    print(f"{len(ev)} events; with a pick at one of the 7 stations: {sum(bool(e['picks']) for e in ev)}")


def stage_select(W, a):
    c = client()
    st = c.get_station_list("0101")
    sta = {s.name.split(".")[-1]: (float(s.latitude), float(s.longitude), float(s.elevation)) for s in st
           if s.name.split(".")[-1] in STATIONS}
    if len(sta) != len(STATIONS):
        sys.exit(f"stations missing from the 0101 list: {set(STATIONS) - set(sta)}")
    lat0 = float(np.mean([sta[s][0] for s in STATIONS])); lon0 = float(np.mean([sta[s][1] for s in STATIONS]))
    ev = json.load(open(W / "events.json"))
    t = np.array([e["t"] for e in ev])
    cand = []
    for e in ev:
        x = (e["lon"] - lon0) * 111.19 * np.cos(np.radians(lat0)); y = (e["lat"] - lat0) * 111.19
        if np.hypot(x, y) <= REGION_KM and (np.abs(t - e["t"]) <= ISO_S).sum() == 1:
            cand.append(e)
    pool = {}
    for d in days(a.ndays):
        d0 = d.timestamp()
        starts = [d0 + k * LEN for k in range(int(86400 // LEN))]
        quiet = [q for q in starts if not ((t >= q - QUIET) & (t <= q + LEN + QUIET)).any()]
        n_c = sum(d0 <= e["t"] < d0 + 86400 for e in cand)
        rng = np.random.default_rng(int(d.strftime("%Y%m%d")))
        rng.shuffle(quiet)
        pool[str(int(d0))] = sorted(quiet[:max(POOL_MIN, 2 * n_c)])
    json.dump(dict(centre=[lat0, lon0], stations=sta, n_catalogue=len(ev), candidates=cand, noise_pool=pool,
                   rule=dict(window=[DAY0.isoformat(), a.ndays], region_km=REGION_KM, iso_s=ISO_S)),
              open(W / "candidates.json", "w"))
    print(f"catalogue {len(ev)}; candidates {len(cand)}; noise windows {sum(len(v) for v in pool.values())}")


def _window(c, W, t0, sta_list):
    """win32 -> SAC -> npz (7, 3, n) counts on [t0, t0 + LEN) (JST minute granularity of the service)."""
    import obspy
    from HinetPy import win32
    out = W / "win" / f"win_{int(round(t0))}.npz"
    if out.exists():
        return
    st = datetime.fromtimestamp(t0, JST).replace(second=0, microsecond=0)
    span = int(np.ceil((t0 + LEN - st.timestamp()) / 60.0)) + 1
    tmp = W / "tmp" / f"{int(t0)}"; tmp.mkdir(parents=True, exist_ok=True)
    data, ctable = c.get_continuous_waveform("0101", st, span, outdir=str(tmp))
    win32.extract_sac(data, ctable, outdir=str(tmp), filter_by_name=[f"N.{s}" for s in sta_list])
    n = int(LEN * FS)
    arr = np.full((len(STATIONS), 3, n), np.nan)
    for i, s in enumerate(STATIONS):
        for j, comp in enumerate(("E", "N", "U")):
            f = list(tmp.glob(f"N.{s}.{comp}.SAC"))
            if not f:
                continue
            tr = obspy.read(str(f[0]))[0]
            if tr.stats.sampling_rate != FS:
                continue
            k = int(round((t0 - tr.stats.starttime.timestamp) * FS))
            if k >= 0 and k + n <= tr.stats.npts:
                arr[i, j] = tr.data[k:k + n]
    np.savez_compressed(out, data=arr, t0=t0, codes=np.array(STATIONS))
    for f in tmp.iterdir():
        f.unlink()


def stage_waves(W, a):
    c = client()
    C = json.load(open(W / "candidates.json"))
    (W / "win").mkdir(exist_ok=True)
    jobs = [e["t"] + WIN[0] for e in C["candidates"]] + [q for v in C["noise_pool"].values() for q in v]
    for k, t0 in enumerate(jobs):
        _window(c, W, t0, STATIONS)
        print(f"{k + 1}/{len(jobs)}", flush=True)
    rows = [f"{sha(p)}  {p.name}" for p in sorted((W / "win").glob("win_*.npz"))]
    (W / "windows.sha256").write_text("\n".join(rows) + "\n")


def stage_snr(W, a):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
    from ttmt.synth import inject as INJ, realdata as RD
    from ttmt.synth.media import first_arrival
    from ttmt.atlas.cells import network_snr
    C = json.load(open(W / "candidates.json"))
    lat0, lon0 = C["centre"]
    M = RD.pred_model("hinet_2012")
    keep, rows = [], []
    for e in C["candidates"]:
        t0 = e["t"] + WIN[0]
        f = W / "win" / f"win_{int(round(t0))}.npz"
        if not f.exists():
            continue
        x = np.load(f)["data"]
        snr = np.full(len(STATIONS), np.nan)
        for i, s in enumerate(STATIONS):
            if not np.isfinite(x[i]).all():
                continue
            la, lo, _ = C["stations"][s]
            X = np.hypot((lo - e["lon"]) * 111.19 * np.cos(np.radians(lat0)), (la - e["lat"]) * 111.19)
            tp = e["picks"].get(s, {}).get("P")
            if tp is None:
                tp = float(first_arrival(M, max(e["dep"], 0.5), np.array([X]), "P")[0][0])
            snr[i] = INJ.card_snr(x[i][None], x[i][None], FS, np.array([e["t"] + tp]), t0)[0]
        nav = int(np.isfinite(snr).sum())
        med = float(network_snr(snr[None])[0]) if nav else float("nan")
        rows.append(dict(id=e["id"], n_sta=nav, snr_med=med))
        if nav >= MIN_STA and med >= SNR_MIN:
            keep.append(dict(e, snr=snr.tolist(), snr_med=med, split=split(e["id"])))
    json.dump(dict(rule=dict(C["rule"], min_sta=MIN_STA, snr_min=SNR_MIN, split="d3-split-v1"), centre=C["centre"],
                   stations=C["stations"],
                   noise_pool=C["noise_pool"], all=rows, isolated=keep), open(W / "isolated.json", "w"))
    print(f"candidates {len(rows)}; isolated with SNR_med >= {SNR_MIN} on >= {MIN_STA} stations: {len(keep)} "
          f"(gcal {sum(e['split'] == 'gcal' for e in keep)}, v3 {sum(e['split'] == 'v3' for e in keep)})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["arrivals", "parse", "select", "waves", "snr"])
    ap.add_argument("--work", default="C:/Users/juanj/ttmt/v3_hinet")
    ap.add_argument("--ndays", type=int, default=NDAYS, help="28 only for the declared one-time extension")
    ap.add_argument("--confirmed", action="store_true")
    a = ap.parse_args()
    if a.ndays not in (NDAYS, 2 * NDAYS):
        sys.exit("window is 14 days, or 28 for the declared extension (card)")
    W = Path(a.work); W.mkdir(parents=True, exist_ok=True)
    {"arrivals": stage_arrivals, "parse": stage_parse, "select": stage_select, "waves": stage_waves,
     "snr": stage_snr}[a.stage](W, a)
