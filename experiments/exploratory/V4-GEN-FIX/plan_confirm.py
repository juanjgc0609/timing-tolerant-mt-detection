"""Planning numbers for a confirmation of the corrected V4 criterion (descriptive, from data already read).

Uses run.py's own choose_donor (learning log 26-12: a planning trial applies exactly the run's selection rules) on the
V4 window (2019-08-08..08-22, 1,811 isolated) to count, for several caps on donor uses, the events with a donor and
the real blocks <= 5 that are COMMON (analyst picks of both the event and its donor at the station). Power of one
<= 5 cell as in coverage_power.py, with the residual gap -0.05 measured a posteriori on V4 common blocks.
python experiments/exploratory/V4-GEN-FIX/plan_confirm.py > experiments/exploratory/V4-GEN-FIX/out/plan_confirm.txt
"""
import importlib.util, json
from math import erf, sqrt
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v4run", HERE / "run.py"); R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)
iso = json.load(open("/home/user/v4work/isolated.json")); iso_d = json.load(open("/home/user/v3work/isolated.json"))
half = R.v3_half(); donors = [d for d in iso_d["isolated"] if d["id"] in half]
lat0, lon0 = iso["centre"]; kx = 111.19 * np.cos(np.radians(lat0)); codes = list(iso["stations"])
Phi = lambda x: 0.5 * (1 + erf(x / sqrt(2)))
print(f"V4 window: {len(iso['isolated'])} isolated events; donor pool {len(donors)} (v3 half)")
for cap in (3, 6, 10, 1000):
    R.MAX_USES = cap
    uses, n_ev, cnt = {}, 0, {"P": 0, "S": 0}
    for e in sorted(iso["isolated"], key=lambda e: e["t"]):
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        d, _ = R.choose_donor(e, donors, uses, idx, kx, lat0, lon0)
        if d is None:
            continue
        uses[d["id"]] = uses.get(d["id"], 0) + 1; n_ev += 1
        for i in idx:
            s = codes[i]
            for ph in "PS":
                if e["snr"][i] <= 5 and e["picks"].get(s, {}).get(ph) is not None and d["picks"].get(s, {}).get(ph) is not None:
                    cnt[ph] += 1
    pw = {}
    for ph, p in (("P", 0.65), ("S", 0.77)):
        se = sqrt(2 * p * (1 - p) / max(cnt[ph], 1)) * 1.2        # x1.2: reweighting and donor-group design effect
        pw[ph] = Phi((0.10 + 0.05) / se) - Phi((-0.10 + 0.05) / se)
    print(f"cap {cap:4d}: events with donor {n_ev} ({n_ev / len(iso['isolated']):.2f}); common real blocks <= 5: "
          f"P {cnt['P']} S {cnt['S']}; power per <= 5 cell at gap -0.05: P {pw['P']:.2f} S {pw['S']:.2f}; "
          f"joint (two cells) {pw['P'] * pw['S']:.2f}")
