"""Fake Hi-net work folder for a mechanical test of run.py --net hinet (stages count -> report) in the cloud, where
no Hi-net data exists (process lesson of 27 Dec 2026: the laptop run stopped on a cloud-only path). Gaussian noise
with a Ricker pulse at the P and S arrivals; layout as tools/data/hinet_isolated_fetch.py (isolated.json with
centre, stations, noise_pool, isolated; win/win_<t0>.npz with data (7, 3, 15000), unit nm/s). Numbers mean nothing.

    python experiments/exploratory/V6-GEN-CONFIRM/fake_hinet.py /tmp/fake_hinet
"""
import json
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "data"))
import hinet_isolated_fetch as HF  # noqa: E402

FS, LEN, WIN0 = 100.0, 150.0, -60.0


def ricker(n, fs, f=6.0):
    t = (np.arange(n) - n // 2) / fs
    a = (np.pi * f * t) ** 2
    return (1 - 2 * a) * np.exp(-a)


def main(W):
    W = Path(W); (W / "win").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(7)
    lat0, lon0 = 36.0, 140.0
    sta = {s: [lat0 + 0.1 * np.cos(k), lon0 + 0.1 * np.sin(k), 0.0] for k, s in enumerate(HF.STATIONS)}
    day = datetime(2012, 9, 5, tzinfo=HF.JST)
    d0 = day.timestamp()
    ids, k = [], 0
    while len(ids) < 14:                                   # event ids in the v3 half only
        if HF.split(f"fake{k}") == "v3":
            ids.append(f"fake{k}")
        k += 1
    w = ricker(int(1.0 * FS), FS)
    ev = []
    for i, eid in enumerate(ids):
        t = d0 + 3600 + 400 * i
        donor = i < 4
        amp = 400.0 if donor else rng.uniform(1.5, 6.0)
        x = rng.standard_normal((7, 3, int(LEN * FS)))
        picks, snr = {}, []
        for j, s in enumerate(HF.STATIONS):
            tp, ts = 3.0 + 0.4 * j, 5.2 + 0.7 * j
            for tt, c in ((tp, 2), (ts, 0)):
                i0 = int((tt - WIN0) * FS)
                x[j, c, i0:i0 + len(w)] += amp * w
            picks[s] = {"P": tp} if j % 3 else {"P": tp, "S": ts}
            snr.append(float(amp * 2 + 3))
        np.savez_compressed(W / "win" / f"win_{int(round(t + WIN0))}.npz", data=x, t0=t + WIN0,
                            codes=np.array(HF.STATIONS), unit="nm/s", ctable="fake")
        ev.append(dict(id=eid, t=t, lat=lat0 + 0.001 * i, lon=lon0, dep=10.0, mag=2.0, picks=picks, snr=snr,
                       snr_med=float(np.median(snr)), split="v3"))
    pool = []
    for q in range(12):
        t0 = d0 + 20000 + 200 * q
        np.savez_compressed(W / "win" / f"win_{int(round(t0))}.npz", data=rng.standard_normal((7, 3, int(LEN * FS))),
                            t0=t0, codes=np.array(HF.STATIONS), unit="nm/s", ctable="fake")
        pool.append(t0)
    json.dump(dict(rule={}, centre=[lat0, lon0], stations=sta, noise_pool={str(int(d0)): pool}, all=[], isolated=ev),
              open(W / "isolated.json", "w"))
    print(f"fake Hi-net folder {W}: {len(ev)} v3 events (4 donors), {len(pool)} noise windows")


if __name__ == "__main__":
    main(sys.argv[1])
