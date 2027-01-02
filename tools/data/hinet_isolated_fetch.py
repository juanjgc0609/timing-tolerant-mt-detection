"""D-3 Hi-net: isolated real events for V-3, on the laptop only (card experiments/exploratory/V3-GEN-REALISM/card.md).

NIED credentials come from the environment (HINET_USER, HINET_PASS): never in a file, a commit or the chat. Raw files
(JMA readings, win32, SAC) stay under --work on the laptop (C:/Users/juanj/ttmt/v3_hinet); none goes to the repository.
Needs HinetPy==0.13.0 for the download only; the laptop has no win32tools, so win32 is read in Python
(tools/data/hinet_win32.py) and converted to nm/s with the channel table of each download (kept under work/ctable).
On Windows, HinetPy 0.13.0 reopens a NamedTemporaryFile while it is open, which fails; client() patches that.

Stages:
  arrivals  JMA arrival-time files for the window (HinetPy get_arrivaltime, span <= 7 days) + MANIFEST.tsv
  parse     JMA hypocentre + phase records -> events.json; stops after printing the first records unless --confirmed
            (layout checked on the first records of measure_20120903_7.txt; tests/test_hinet_win32.py)
  select    region (30 km of the centroid of the 7 stations) + isolation (+-30 s) -> candidates.json; quiet 150 s
            noise windows (no origin within 60 s), a seeded pool per day
  verify    one test minute (2012-09-02 03:47 JST) converted here against the reference SAC of that minute (nm/s,
            Match&Locate2 example, --ref): gain and lag per channel; waves refuses to run until it PASSES
  waves     continuous win32 (network 0101) around every candidate [t - 60, t + 90] and every pool window -> Python
            win32 reader + channel table -> npz windows (7, 3, n) in nm/s at 100 Hz (E, N, U), unit="nm/s" written
            only after the conversion, NaN rows for missing stations
  snr       SNR_med on >= 5 of 7 stations -> isolated.json (same schema as tools/data/ridgecrest_isolated.py)
Then: python experiments/exploratory/V3-GEN-REALISM/run.py picks --net hinet --work <work>  (and report).
"""
import argparse
import contextlib
import hashlib
import json
import time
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
    import functools
    import tempfile
    import types
    import HinetPy.client as HC
    from HinetPy import Client
    if os.name == "nt":      # HinetPy 0.13.0 reopens NamedTemporaryFile(...).name while open: not allowed on Windows
        try:
            ntf = functools.partial(tempfile.NamedTemporaryFile, delete=True, delete_on_close=False)   # Python >= 3.12
            ntf().close()
        except TypeError:
            ntf = functools.partial(tempfile.NamedTemporaryFile, delete=False)                        # older: left in TEMP
        HC.tempfile = types.SimpleNamespace(NamedTemporaryFile=ntf, **{k: getattr(tempfile, k) for k in ("gettempdir",)})
    HC.merge = _merge_win32  # HinetPy 0.13.0 calls catwin32 (win32tools), absent on the laptop
    return Client(u, p)


def _merge_win32(data, total_data, force_sort=False):
    """catwin32 without -s in Python: the first file whole, then every next file without its 4-byte file header.
    HinetPy passes the files sorted by name (= start time)."""
    data = list(data)
    if force_sort:
        raise ValueError("force_sort needs catwin32 -s")
    if os.path.dirname(total_data):
        os.makedirs(os.path.dirname(total_data), exist_ok=True)
    with open(total_data, "wb") as out:
        for k, f in enumerate(data):
            b = Path(f).read_bytes()
            out.write(b if k == 0 else b[4:])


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
    """JMA phase record (checked on measure_20120903_7.txt, 2026-12-26), 0-based slices: [0] '_', [1:7] station code
    (e.g. 'N.ATKH'), [7:11] station number, [13:15] day, [15:19] phase 1 name, [19:21] hour, [21:23] minute,
    [23:27] second x 0.01 of phase 1, [27:31] phase 2 name, [31:33] minute, [33:37] second x 0.01 of phase 2
    (same day and hour as phase 1; the hour rolls over when its minute is smaller). Times JST.
    Returns (code, {'P': travel time, 'S': travel time})."""
    code = ln[1:7].strip()
    out = {}
    try:
        day, hh = int(ln[13:15]), int(ln[19:21])
    except ValueError:
        return code, out
    o = datetime.fromtimestamp(t_origin, JST)
    d0 = datetime(o.year, o.month, 1, tzinfo=JST)
    if day < o.day - 15:                                   # pick in the next month
        d0 = (d0 + timedelta(days=32)).replace(day=1)
    elif day > o.day + 15:                                 # pick dated in the previous month (origin just after)
        d0 = (d0 - timedelta(days=1)).replace(day=1)
    base = (d0 + timedelta(days=day - 1, hours=hh)).timestamp()
    m1 = None
    for name, mm, sec in ((ln[15:19], ln[21:23], ln[23:27]), (ln[27:31], ln[31:33], ln[33:37])):
        ph = name.strip().upper()
        s = _f(sec, 0.01)
        if s is None or not ph or not mm.strip().isdigit():
            continue
        m = int(mm)
        if m1 is None:
            m1 = m
        t = base + 60 * m + s + (3600 if m < m1 else 0)
        k = "P" if ph.startswith(("P", "EP", "IP")) else ("S" if ph.startswith(("S", "ES", "IS")) else None)
        if k and k not in out:
            out[k] = t - t_origin
    return code, out


def stage_parse(W, a):
    files = sorted((W / "jma").glob("measure_*.txt"))
    ev, cur, n_far = [], None, 0
    for f in files:
        for ln in f.read_text(errors="replace").splitlines():
            if ln.startswith("J"):
                if not ln[21:24].strip() or not ln[32:36].strip():     # no hypocentre (JMA 'FAR FIELD'): skip it and
                    cur, n_far = None, n_far + 1                     # its phase lines (no coordinates, no region test)
                    continue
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
    print(f"J records skipped without hypocentre (FAR FIELD): {n_far}")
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


MAX_SPAN = None          # --max-span: minutes per sub-request (1 = minute by minute; NIED cuts ~50 MB zips)


@contextlib.contextmanager
def selection(c, on):
    """--select7 (owner's approval needed): the account's 0101 station selection is set to the 7 stations while the
    stage runs and put back to what it was afterwards (empty = all stations), also on an error or Ctrl-C."""
    if not on:
        yield "all"
        return
    before = list(c.get_selected_stations("0101") or [])
    try:
        c.select_stations("0101", [f"N.{s}" for s in STATIONS])     # inside try: a half-applied change is restored
        got = sorted(str(x) for x in (c.get_selected_stations("0101") or []))
        if len(got) != len(STATIONS):
            sys.exit(f"selection not applied as asked: {got}")
        yield "7:" + ",".join(STATIONS)
    finally:
        c.select_stations("0101", before if before else None)
        print(f"0101 selection restored to {'all stations' if not before else before}", flush=True)


def _download(c, W, st, span):
    """win32 files and channel table of [st, st + span min) JST, network 0101, into work/tmp; the channel table is
    kept under work/ctable by its sha256 (traceability of the conversion)."""
    tmp = W / "tmp" / f"{int(st.timestamp())}"
    tmp.mkdir(parents=True, exist_ok=True)
    st_naive = st.astimezone(JST).replace(tzinfo=None)    # HinetPy 0.13.0 compares with naive datetimes (JST)
    kw = {"max_span": MAX_SPAN} if MAX_SPAN else {}
    data, ctable = c.get_continuous_waveform("0101", st_naive, span, outdir=str(tmp), **kw)
    if data is None:                                       # HinetPy gives None after its own 3 retries
        raise RuntimeError(f"download failed for {st:%Y-%m-%d %H:%M} JST, {span} min (NIED cut the transfer?)")
    files = [data] if isinstance(data, (str, Path)) else list(data)
    keep = W / "ctable"; keep.mkdir(exist_ok=True)
    cpath = Path(ctable) if Path(ctable).is_absolute() else tmp / Path(ctable).name
    if not cpath.exists():
        cpath = Path(ctable)
    dst = keep / f"{sha(cpath)[:16]}.ch"
    if not dst.exists():
        dst.write_bytes(cpath.read_bytes())
    files = [Path(f) if Path(f).is_absolute() else (tmp / Path(f).name if (tmp / Path(f).name).exists() else Path(f))
             for f in files]
    return tmp, files, dst


def _to_array(files, ctab, t0, n, stations):
    """(len(stations), 3, n) nm/s on [t0, t0 + n / FS) from win32 files; NaN rows where a channel is absent."""
    import hinet_win32 as H
    by = {}
    for f in files:
        for ch, (ts, fs, x) in H.read_win32(f).items():
            by.setdefault(ch, []).append((ts, fs, x))
    arr = np.full((len(stations), 3, n), np.nan)
    for ch, rows in by.items():
        info = ctab.get(ch)
        if info is None:
            continue
        sta = info["station"].split(".")[-1]
        if sta not in stations or info["component"] not in ("E", "N", "U"):
            continue
        rows.sort(key=lambda r: r[0])
        if any(r[1] != FS for r in rows):
            continue
        ts = rows[0][0]
        x = np.concatenate([r[2] for r in rows])
        if any(abs(b[0] - a[0] - len(a[2]) / FS) > 1e-6 for a, b in zip(rows, rows[1:])):
            continue
        k = int(round((t0 - ts) * FS))
        if k >= 0 and k + n <= len(x):
            arr[stations.index(sta), ("E", "N", "U").index(info["component"])] = H.to_nm_s(x[k:k + n], info)
    return arr


def _window(c, W, t0, sta_list):
    """win32 -> nm/s npz (7, 3, n) on [t0, t0 + LEN) (JST minute granularity of the service)."""
    import hinet_win32 as H
    out = W / "win" / f"win_{int(round(t0))}.npz"
    if out.exists():
        return
    st = datetime.fromtimestamp(t0, JST).replace(second=0, microsecond=0)
    span = int(np.ceil((t0 + LEN - st.timestamp()) / 60.0)) + 1
    tmp, files, ct = _download(c, W, st, span)
    arr = _to_array(files, H.read_ctable(ct), t0, int(LEN * FS), STATIONS)
    np.savez_compressed(out, data=arr, t0=t0, codes=np.array(STATIONS), unit="nm/s", ctable=ct.name)
    for f in tmp.iterdir():
        f.unlink()


VERIFY_MIN = datetime(2012, 9, 2, 3, 47, tzinfo=JST)        # the minute measured on the laptop on 2026-11-23


def unit_gain(ours, ref, fs=FS, band=(3.0, 5.0), maxlag=20):
    """(lag, gain, cc) of our nm/s trace against a reference that is ALREADY zero-phase band-passed (~2-8 Hz, the
    Match&Locate2 SAC): the reference is not filtered again. Lag: best correlation of ours band-passed 2-8 Hz (butter
    4, sosfiltfilt) with the reference over +-maxlag samples (ref slice starts at maxlag + lag). Gain: least squares of
    our spectrum on the reference's over band (3-5 Hz, the erratum's band, inside both pass bands), at that lag."""
    from scipy.signal import butter, sosfiltfilt
    n = len(ours)
    y = sosfiltfilt(butter(4, [2.0, 8.0], "bandpass", fs=fs, output="sos"), ours - ours.mean())
    best = None
    for lag in range(-maxlag, maxlag + 1):
        r = np.asarray(ref[maxlag + lag:maxlag + lag + n], float)
        r = r - r.mean()
        cc = float(y @ r / np.sqrt((y @ y) * (r @ r)))
        if best is None or cc > best[1]:
            best = (lag, cc)
    lag, cc = best
    r = np.asarray(ref[maxlag + lag:maxlag + lag + n], float)
    f = np.fft.rfftfreq(n, 1 / fs)
    m = (f >= band[0]) & (f <= band[1])
    X = np.fft.rfft((ours - ours.mean()) * np.hanning(n))[m]
    R = np.fft.rfft((r - r.mean()) * np.hanning(n))[m]
    gain = float(np.real(np.sum(X * np.conj(R))) / np.sum(np.abs(R) ** 2))
    return lag, gain, cc


def stage_verify(W, a):
    """the Python conversion against the reference SAC (nm/s, already zero-phase band-passed ~2-8 Hz, times in JST)
    of the same minute, per channel with unit_gain (reference not filtered again; gain in 3-5 Hz). PASS if every
    channel present in both has |gain - 1| <= 0.02 and lag 0, and there are at least 15 channels."""
    import obspy
    import hinet_win32 as H
    if not a.ref:
        sys.exit("--ref: folder with the reference SAC of 2012-09-02 03:47 JST (Match&Locate2 example, 20120902)")
    c = client()
    with selection(c, a.select7) as sel:
        tmp, files, ct = _download(c, W, VERIFY_MIN, 1)
    n = int(60 * FS)
    ours = _to_array(files, H.read_ctable(ct), VERIFY_MIN.timestamp(), n, STATIONS)
    lines, ok_all, n_ok = [], True, 0
    for i, s in enumerate(STATIONS):
        for j, comp in enumerate(("E", "N", "U")):
            f = (sorted(Path(a.ref).glob(f"*{s}*{comp}*SAC")) + sorted(Path(a.ref).glob(f"*{s}*{comp}*sac"))
                 + sorted(Path(a.ref).glob(f"*.{s}.{comp}")))       # Match&Locate2 names: N.ATKH.E (no extension)
            if not f or not np.isfinite(ours[i, j]).all():
                lines.append(f"{s}.{comp}: missing ({'ref' if not f else 'ours'})")
                continue
            tr = obspy.read(str(f[0]))[0]
            t_ref = tr.stats.starttime.timestamp - (9 * 3600 if a.ref_jst else 0)
            k = int(round((VERIFY_MIN.timestamp() - t_ref) * tr.stats.sampling_rate))
            if tr.stats.sampling_rate != FS or k < 20 or k + n + 20 > tr.stats.npts:
                lines.append(f"{s}.{comp}: reference does not cover the minute"); ok_all = False
                continue
            lag, g, cc = unit_gain(ours[i, j], np.asarray(tr.data[k - 20:k + n + 20], float))
            good = lag == 0 and abs(g - 1) <= 0.02
            ok_all &= good; n_ok += good
            lines.append(f"{s}.{comp}: gain {g:.4f} lag {lag} cc {cc:.3f} {'ok' if good else 'BAD'}")
    verdict = "PASS" if ok_all and n_ok >= 15 else "FAIL"
    txt = "\n".join(lines + [f"selection {sel}; max_span {MAX_SPAN}",
                             f"channels ok {n_ok}; ctable {ct.name}; {verdict}"])
    print(txt)
    (W / "verify_units.txt").write_text(txt + "\n")


def keep_cand(e, a):
    """extension run (V6 path A, owner 2027-01-01): only events from day index a.from_day on, and only the declared
    half (a.split); the other half's windows are never downloaded here."""
    if e["t"] < (DAY0 + timedelta(days=a.from_day)).timestamp():
        return False
    return not a.split or split(e["id"]) == a.split


def stage_waves(W, a):
    v = W / "verify_units.txt"
    if not v.exists() or not v.read_text().rstrip().endswith("PASS"):
        sys.exit("run the verify stage first: the unit conversion must PASS on its test minute")
    want = "selection " + ("7:" + ",".join(STATIONS) if a.select7 else "all")
    if want not in v.read_text():
        sys.exit(f"verify did not run with the same station selection ({want}): rerun verify with the same flags")
    c = client()
    C = json.load(open(W / "candidates.json"))
    (W / "win").mkdir(exist_ok=True)
    t_from = (DAY0 + timedelta(days=a.from_day)).timestamp()
    jobs = ([e["t"] + WIN[0] for e in C["candidates"] if keep_cand(e, a)]
            + [q for v in C["noise_pool"].values() for q in v if q >= t_from])
    print(f"windows to fetch: {len(jobs)} (from day {a.from_day}, split {a.split or 'both'})", flush=True)
    with selection(c, a.select7):
        for k, t0 in enumerate(jobs):
            for i in range(4):                             # transient cuts: up to 4 tries, growing wait
                try:
                    _window(c, W, t0, STATIONS)
                    break
                except RuntimeError as err:
                    print(f"{err}; try {i + 1}/4", flush=True)
                    if i == 3:
                        raise
                    time.sleep(30 * (i + 1))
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
        if not keep_cand(e, a):
            continue
        t0 = e["t"] + WIN[0]
        f = W / "win" / f"win_{int(round(t0))}.npz"
        if not f.exists():
            continue
        z = np.load(f)
        if str(z.get("unit", "")) != "nm/s":
            sys.exit(f"{f.name}: no unit='nm/s' (extracted before the conversion?)")
        x = z["data"]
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
    ap.add_argument("stage", choices=["arrivals", "parse", "select", "verify", "waves", "snr"])
    ap.add_argument("--work", default="C:/Users/juanj/ttmt/v3_hinet")
    ap.add_argument("--ndays", type=int, default=NDAYS, help="28 only for the declared one-time extension")
    ap.add_argument("--confirmed", action="store_true")
    ap.add_argument("--ref", default="", help="verify: folder with the reference SAC of 2012-09-02 03:47 JST")
    ap.add_argument("--ref-utc", dest="ref_jst", action="store_false", help="reference SAC times are UTC (default JST)")
    ap.add_argument("--select7", action="store_true",
                    help="verify/waves: account 0101 selection set to the 7 stations, restored after (owner's approval)")
    ap.add_argument("--from-day", dest="from_day", type=int, default=0,
                    help="waves/snr: only events (and noise windows) from this day index on; 14 = the extension")
    ap.add_argument("--split", default="", choices=["", "v3", "gcal"], help="waves/snr: only this half (d3-split-v1)")
    ap.add_argument("--max-span", type=int, default=0, help="minutes per HinetPy sub-request (1 = minute by minute)")
    a = ap.parse_args()
    MAX_SPAN = a.max_span or None
    if a.ndays not in (NDAYS, 2 * NDAYS):
        sys.exit("window is 14 days, or 28 for the declared extension (card)")
    if a.from_day and a.ndays != 2 * NDAYS:
        sys.exit("--from-day is only for the 28-day extension")
    W = Path(a.work); W.mkdir(parents=True, exist_ok=True)
    {"arrivals": stage_arrivals, "parse": stage_parse, "select": stage_select, "waves": stage_waves,
     "verify": stage_verify, "snr": stage_snr}[a.stage](W, a)
