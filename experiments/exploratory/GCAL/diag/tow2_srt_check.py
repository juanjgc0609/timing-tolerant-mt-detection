"""p1_cal_card §9 (rule 35): TOW2 and SRT data checks. (1) StationXML of SCEDC (scedc-pds FDSNstationXML/CI) against
stations.csv and the set manifest: coordinates, orientation, sensitivity, epochs. (2) Picks: observed S-P against
distance per station (implied Vp/Vs), and the time of the horizontal-energy maximum after P against the analyst S.
Run from experiments/exploratory/GCAL: python diag/tow2_srt_check.py <work dir>"""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
from obspy import read_inventory, UTCDateTime
from ttmt import datasets as DS
out = {"stationxml": {}}
import hashlib, os, tempfile, urllib.request
MAN = json.load(open("diag/stationxml_extract.json"))


def _xml(s):
    """StationXML is not kept in the repo (38 MB): fetched to a temp cache and checked against the recorded sha256."""
    p = os.path.join(tempfile.gettempdir(), "ttmt_stationxml", f"CI_{s}.xml")
    if not os.path.exists(p):
        os.makedirs(os.path.dirname(p), exist_ok=True); urllib.request.urlretrieve(MAN[s]["url"], p)
    if hashlib.sha256(open(p, "rb").read()).hexdigest() != MAN[s]["sha256"]:
        raise SystemExit(f"{p}: sha256 differs from diag/stationxml_extract.json (SCEDC file changed?)")
    return p
centre = DS.RIDGECREST.frame()
E, names, STA, model = P.load(a[0])
for s in ("TOW2", "SRT"):
    inv = read_inventory(_xml(s))
    chs = [c for n in inv for st in n for c in st if c.code.startswith("HH")
           and c.start_date <= UTCDateTime("2019-07-25") and (c.end_date is None or c.end_date >= UTCDateTime("2019-08-09"))]
    X, Y = DS.RIDGECREST.to_xy(chs[0].latitude, chs[0].longitude, centre)
    out["stationxml"][s] = {"channels": [[c.code, c.latitude, c.longitude, c.azimuth, c.dip,
                                          float(c.response.instrument_sensitivity.value), str(c.start_date.date)] for c in chs],
                            "xy_from_xml": [float(X), float(Y)], "xy_manifest": STA[names.index(s), :2].tolist()}
rows = {s: [] for s in names}
for e in E:
    tt = P.G._tt(model, e["x"], STA)
    for k, s in enumerate(names):
        tp, ts = e["arr"][k]
        if not (np.isfinite(tp) and np.isfinite(ts)):
            continue
        d = float(np.linalg.norm(STA[k] - e["x"]))
        x = e["seg"][k]; j0 = int((tp - e["a0"]) * 100) + 30; j1 = min(x.shape[-1], int((tp - e["a0"] + 2.5 * (tt[1, k] - tt[0, k])) * 100))
        h = np.convolve((x[0] ** 2 + x[1] ** 2), np.ones(20) / 20, "same")
        jm = j0 + int(np.argmax(h[j0:j1])) if j1 > j0 + 10 else None
        rows[s].append((d, ts - tp, tt[1, k] - tt[0, k], None if jm is None else e["a0"] + jm / 100.0 - ts))
summ = {}
for s, r in rows.items():
    if len(r) < 5:
        continue
    d, sp, spp, hm = (np.array([x[i] for x in r if x[3] is not None], float) for i in range(4))
    vr = float(np.median(sp / np.maximum(spp, 1e-3)))
    summ[s] = {"n": len(d), "dist_median": float(np.median(d)), "SP_obs_over_pred_median": vr,
               "Hmax_minus_S_median": float(np.median(hm)), "Hmax_minus_S_iqr": np.quantile(hm, [0.25, 0.75]).tolist()}
out["picks"] = summ
for s in names:
    if s in summ:
        print(s, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in summ[s].items()})
print(json.dumps(out["stationxml"], indent=1, default=str))
json.dump(out, open("diag/tow2_srt_check.json", "w"), indent=1, default=str)
