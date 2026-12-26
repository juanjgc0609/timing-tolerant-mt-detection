"""D-3 Ridgecrest: isolated real events for V-3 (card experiments/exploratory/V3-GEN-REALISM/card.md).

Stages (each writes into --work; raw waveforms never enter the repository):
  catalogue  SCEDC event_phases files of the window -> events.json (catalogue fields and analyst picks only)
  select     region + isolation (catalogue fields only) -> candidates.json
  fetch      day files of the 11 CI HH stations from scedc-pds, sha256 listed in fetched.sha256
  snr        SNR_med of every candidate on the registered stations -> isolated.json (SNR_med >= 8 kept)
Public bucket over HTTPS (no credentials): https://scedc-pds.s3.amazonaws.com.
"""
import argparse
import hashlib
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

BUCKET = "https://scedc-pds.s3.amazonaws.com"
STATIONS = ["CCC", "CLC", "JRC2", "LRL", "MPM", "SLA", "SRT", "TOW2", "WBM", "WCS2", "WRC2"]
DAY0, NDAYS = datetime(2019, 7, 25, tzinfo=timezone.utc), 14
REGION_KM, ISO_S, MIN_STA, SNR_MIN = 30.0, 30.0, 8, 8.0
WIN = (-60.0, 90.0)


def _get(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read()


def _list(prefix):
    keys, tok = [], None
    while True:
        q = f"{BUCKET}/?list-type=2&prefix={prefix}" + (f"&continuation-token={urllib.parse.quote(tok)}" if tok else "")
        x = _get(q).decode()
        keys += re.findall(r"<Key>([^<]+)</Key>", x)
        m = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", x)
        if not m:
            return keys
        tok = m.group(1)


def days():
    return [DAY0 + timedelta(days=i) for i in range(NDAYS)]


_HDR = re.compile(r"^\s*(\d+)\s+(\S+)\s+(\S+)\s+(\d{4}/\d{2}/\d{2},\d{2}:\d{2}:[\d.]+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)")


def parse_phase(txt):
    """SCEDC .phase file -> event dict with CI picks {station: {'P': tt, 'S': tt}} (travel times, s); None when the
    header does not have the documented layout (counted and reported by the caller)."""
    lines = txt.splitlines()
    m = _HDR.match(lines[0]) if lines else None
    if not m:
        return None
    h = m.groups()
    t = datetime.strptime(h[3], "%Y/%m/%d,%H:%M:%S.%f").replace(tzinfo=timezone.utc).timestamp()
    ev = dict(id=h[0], etype=h[1], gtype=h[2], t=t, lat=float(h[4]), lon=float(h[5]), dep=float(h[6]),
              mag=float(h[7]), picks={}, sta={})
    for ln in lines[1:]:
        p = ln.split()
        if len(p) < 11:
            continue
        net, sta, ph = p[0], p[1], p[7]
        if net != "CI" or ph not in ("P", "S"):
            continue
        ev["picks"].setdefault(sta, {})
        ev["picks"][sta].setdefault(ph, float(p[-1]))
        ev["sta"][sta] = (float(p[4]), float(p[5]), float(p[6]))
    return ev


def stage_catalogue(work):
    """phase files cached under work/phases (fetched with 8 threads), then parsed; bad headers counted."""
    from concurrent.futures import ThreadPoolExecutor
    ph = work / "phases"; ph.mkdir(exist_ok=True)

    def get(k):
        p = ph / Path(k).name
        if not p.exists():
            p.write_bytes(_get(f"{BUCKET}/{k}"))
        return p

    out, bad, lines = [], [], []
    for d in days():
        keys = _list(f"event_phases/{d.year}/{d.year}_{d.timetuple().tm_yday:03d}/")
        with ThreadPoolExecutor(8) as ex:
            paths = list(ex.map(get, keys))
        for p in paths:
            b = p.read_bytes()
            lines.append(f"{hashlib.sha256(b).hexdigest()}  {p.name}")
            e = parse_phase(b.decode(errors="replace"))
            (out if e else bad).append(e if e else p.name)
        print(d.date(), len(out), "unparsed", len(bad), flush=True)
    (work / "phases.sha256").write_text("\n".join(lines) + "\n")
    json.dump(out, open(work / "events.json", "w"))
    json.dump(bad, open(work / "events_unparsed.json", "w"))


def stage_select(work):
    from ttmt.registry import check_read
    ev = json.load(open(work / "events.json"))
    sta = {}
    for e in ev:
        for s, c in e["sta"].items():
            sta.setdefault(s, c)
    miss = [s for s in STATIONS if s not in sta]
    if miss:
        raise SystemExit(f"stations without coordinates in the picks: {miss}")
    lat0 = float(np.mean([sta[s][0] for s in STATIONS])); lon0 = float(np.mean([sta[s][1] for s in STATIONS]))
    t = np.array([e["t"] for e in ev])
    cand = []
    for i, e in enumerate(ev):
        if e["etype"] != "eq" or e["gtype"] != "l":
            continue
        x = (e["lon"] - lon0) * 111.19 * np.cos(np.radians(lat0)); y = (e["lat"] - lat0) * 111.19
        if np.hypot(x, y) > REGION_KM:
            continue
        if (np.abs(t - e["t"]) <= ISO_S).sum() > 1:
            continue
        cand.append(e)
    for s in STATIONS:                                   # sealed windows: refuse before any byte is read
        check_read("CI", sta[s][0], sta[s][1], DAY0.timestamp(), (DAY0 + timedelta(days=NDAYS)).timestamp(),
                   purpose="analysis")
    json.dump(dict(centre=[lat0, lon0], stations={s: sta[s] for s in STATIONS}, rule=dict(
        window=[DAY0.isoformat(), NDAYS], region_km=REGION_KM, iso_s=ISO_S), n_catalogue=len(ev), candidates=cand),
        open(work / "candidates.json", "w"))
    print(f"catalogue {len(ev)} events; candidates (region + isolation) {len(cand)}")


def day_key(d, s, ch):
    j = d.timetuple().tm_yday
    return f"continuous_waveforms/{d.year}/{d.year}_{j:03d}/CI{s:_<5}{ch}___{d.year}{j:03d}.ms"


def stage_fetch(work):
    raw = work / "raw"; raw.mkdir(exist_ok=True)
    lines = []
    for d in days():
        for s in STATIONS:
            for ch in ("HHE", "HHN", "HHZ"):
                k = day_key(d, s, ch)
                p = raw / Path(k).name
                if not p.exists():
                    try:
                        b = _get(f"{BUCKET}/{k}")
                    except Exception as ex:                         # missing day file: the station is absent that day
                        print("missing", k, ex); continue
                    p.write_bytes(b)
                lines.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}")
        print(d.date(), flush=True)
    (work / "fetched.sha256").write_text("\n".join(lines) + "\n")


_DAY = {}
CACHE_DAYS = 7                 # days of decoded day files held in memory (~1.1 GB per day); speed only


def _day_trace(work, d, s, ch):
    """the merged day trace (start epoch s, int data, masked or not); the last CACHE_DAYS days are cached (the V-3
    repeat reads noise from neighbouring days, so a one-day cache reloaded every file for every event)."""
    import obspy
    key = (d.timestamp(), s, ch)
    if key not in _DAY:
        days_held = list(dict.fromkeys(k[0] for k in _DAY))          # oldest first
        if d.timestamp() not in days_held and len(days_held) >= CACHE_DAYS:
            for k in [k for k in _DAY if k[0] == days_held[0]]:
                del _DAY[k]
        p = work / "raw" / Path(day_key(d, s, ch)).name
        if not p.exists():
            _DAY[key] = None
        else:
            st = obspy.read(str(p))
            ok = all(tr.stats.sampling_rate == 100.0 for tr in st)
            st.merge(method=0, fill_value=None)
            tr = st[0] if ok and len(st) == 1 else None
            _DAY[key] = None if tr is None else (tr.stats.starttime.timestamp, tr.data)
    return _DAY[key]


def load_station(work, d, s, t0, t1):
    """(3, n) E, N, Z counts at 100 Hz on [t0, t1) epoch s, or None when a component is absent or has a gap."""
    out = []
    n = int(round((t1 - t0) * 100.0))
    for ch in ("HHE", "HHN", "HHZ"):
        dt = _day_trace(work, d, s, ch)
        if dt is None:
            return None
        ts, data = dt
        i = int(round((t0 - ts) * 100.0))
        if i < 0 or i + n > len(data):
            return None
        seg = data[i:i + n]
        if np.ma.is_masked(seg) and np.ma.getmaskarray(seg).any():
            return None
        out.append(np.asarray(seg, float))
    return np.array(out)


def stage_snr(work):
    from ttmt.synth import inject as INJ, realdata as RD
    from ttmt.synth.media import first_arrival
    from ttmt.atlas.cells import network_snr
    C = json.load(open(work / "candidates.json"))
    lat0, lon0 = C["centre"]
    M = RD.pred_model("ridgecrest_2019")
    keep, rows = [], []
    for e in C["candidates"]:
        d = datetime.fromtimestamp(e["t"], timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
        t0, t1 = e["t"] + WIN[0], e["t"] + WIN[1]
        snr = np.full(len(STATIONS), np.nan)
        for i, s in enumerate(STATIONS):
            x = load_station(work, d, s, t0, t1)
            if x is None:
                continue
            la, lo, _el = C["stations"][s]
            X = np.hypot((lo - e["lon"]) * 111.19 * np.cos(np.radians(lat0)), (la - e["lat"]) * 111.19)
            tp = e["picks"].get(s, {}).get("P")
            if tp is None:
                tp = float(first_arrival(M, max(e["dep"], 0.5), np.array([X]), "P")[0][0])
            tP = e["t"] + tp
            snr[i] = INJ.card_snr(x[None], x[None], 100.0, np.array([tP]), t0)[0]
        nav = int(np.isfinite(snr).sum())
        med = float(network_snr(snr[None])[0]) if nav else float("nan")
        rows.append(dict(id=e["id"], n_sta=nav, snr_med=med))
        if nav >= MIN_STA and med >= SNR_MIN:
            keep.append(dict(e, snr=snr.tolist(), snr_med=med))
    json.dump(dict(rule=dict(C["rule"], min_sta=MIN_STA, snr_min=SNR_MIN), centre=C["centre"],
                   stations=C["stations"], all=rows, isolated=keep), open(work / "isolated.json", "w"))
    print(f"candidates {len(rows)}; with >= {MIN_STA} stations {sum(r['n_sta'] >= MIN_STA for r in rows)}; "
          f"isolated with SNR_med >= {SNR_MIN}: {len(keep)}")


if __name__ == "__main__":
    import urllib.parse  # noqa: F401
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["catalogue", "select", "fetch", "snr"])
    ap.add_argument("--work", default="/home/user/v3work")
    ap.add_argument("--day0", default="2019-07-25", help="first UTC day (V4-GEN-FIX: 2019-08-08)")
    ap.add_argument("--ndays", type=int, default=14)
    a = ap.parse_args()
    DAY0 = datetime.strptime(a.day0, "%Y-%m-%d").replace(tzinfo=timezone.utc)
    NDAYS = a.ndays
    w = Path(a.work); w.mkdir(parents=True, exist_ok=True)
    {"catalogue": stage_catalogue, "select": stage_select, "fetch": stage_fetch, "snr": stage_snr}[a.stage](w)
