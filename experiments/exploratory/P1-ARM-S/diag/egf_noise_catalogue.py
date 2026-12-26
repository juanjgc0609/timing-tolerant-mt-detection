"""review addendum 3 item A (post hoc, descriptive): catalogued origins (all SCEDC phase files of 2019-07-28,
within 100 km of the station centroid, any magnitude) inside the smoke test's noise windows [q, q + 150] s and the
60 s around them, in scene order (C1/C3 per target, then pairs), with the smoke test's split outcomes beside them."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import egf_smoke as ES  # noqa: E402

W = Path(sys.argv[1])
ph = W / "phases"; ph.mkdir(exist_ok=True)
d = ES.DAY
keys = ES.RI._list(f"event_phases/{d.year}/{d.year}_{d.timetuple().tm_yday:03d}/")
from concurrent.futures import ThreadPoolExecutor  # noqa: E402


def get(k):
    p = ph / Path(k).name
    if not p.exists():
        p.write_bytes(ES.RI._get(f"{ES.RI.BUCKET}/{k}"))
    return p


with ThreadPoolExecutor(8) as ex:
    paths = list(ex.map(get, keys))
cat = [e for e in (ES.RI.parse_phase(p.read_bytes().decode(errors="replace")) for p in paths) if e]
lat0, lon0 = 35.80308, -117.64063
cat = [e for e in cat if np.hypot((e["lon"] - lon0) * 111.19 * np.cos(np.radians(lat0)), (e["lat"] - lat0) * 111.19) <= 100]
print(f"catalogued origins that day within 100 km: {len(cat)}")
# rebuild the smoke test's quiet-window order (same code and seed)
rng = np.random.default_rng(ES.SEED)
orig = ES.all_day_origins()
quiet = [q for q in np.arange(0, 86400 - ES.LEN, ES.LEN) + d.timestamp() if not any(q - 60 <= t <= q + ES.LEN + 60 for t in orig)]
quiet = [q for q in quiet if all(ES.RI.load_station(W, d, s, q, q + ES.LEN) is not None for s in ES.RI.STATIONS[:8])]
rng.shuffle(quiet)
rows = [json.loads(x) for x in open(Path(__file__).resolve().parents[1] / "egf_smoke_out.txt") if x.startswith("{")]
kinds = []
for k in range(ES.NT):
    kinds += ["C1", "C3"]
kinds += [f"pair{ES.DTAUS[k % 4]:.2f}" for k in range(ES.NPAIR)]
for i, kind in enumerate(kinds):
    q = quiet[i]
    hits = [e for e in cat if q - 60 <= e["t"] <= q + ES.LEN + 60]
    inside = [e for e in hits if q <= e["t"] <= q + ES.LEN]
    sp = [r["split"] for r in rows[2 * i:2 * i + 2]]
    print(f"scene {i:2d} {kind:9s} split(K2-null, K2-A2) {sp}; catalogued in window {len(inside)}"
          f" (M max {max([e['mag'] for e in inside], default=float('nan')):.1f}), within +-60 s {len(hits)}")
