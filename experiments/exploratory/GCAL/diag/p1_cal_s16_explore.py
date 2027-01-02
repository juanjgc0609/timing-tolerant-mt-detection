"""p1_cal_card §16.2 (EXCL_S=TOW2,SRT and N_FORMS=1 for §16.3) (exploratory, declared before running; no file written): the §16 builder (2 Hz, TOW2 S out,
analyst reference) in two forms, the registered grid and the wide grid restricted to r = 1: per (station, phase)
gains, delays, convergence and the split-half check. Run from experiments/exploratory/GCAL with both TTMT_*_ROOT:
    python diag/p1_cal_s16_explore.py <work dir>"""
import json, sys, warnings
sys.argv, a = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, ".")
import numpy as np
warnings.filterwarnings("ignore")
import p1_cal as P
from ttmt import gcal as GC
E, names, STA, model = P.load(a[0])
ns = len(names)
import os
EX = os.environ.get("EXCL_S", "TOW2").split(","); TAG = "" if EX == ["TOW2"] else "_" + "_".join(EX)
P.NAMES[:] = names; P.EXCL[:] = [(s_, "S") for s_ in EX]; P.FC = 2.0
rc, rr = P.rows_for(E, 2.0, STA, model), P.rows_for(E, P.FC_RAY, STA, model)
out = {}
_fa = GC.fit_attenuation
FORMS = (("registered", None), ("r1", tuple(g for g in GC.ATT_GRID_WIDE if g[3] == 1.0)))
for form, grid in FORMS[: int(os.environ.get("N_FORMS", "2"))]:
    GC.fit_attenuation = _fa if grid is None else (lambda *x, **k: _fa(*x, **(k | {"grid": grid})))
    F = P.fit(rc, ns, STA, model)
    g = F["c4"].reshape(2, ns, 3)[:, :, 0]
    out[form] = {"p3": [float(v) for v in F["p3"]], "converged": F["converged"],
                 "gains_P": dict(zip(names, g[0].round(3).tolist())), "gains_S": dict(zip(names, g[1].round(3).tolist())),
                 "delays_S": dict(zip(names, np.round(F["delays"][:, 1], 2).tolist())),
                 "max_abs_delay": float(np.abs(F["delays"]).max()),
                 "sane_registered": bool(min(x for i, x in enumerate(F["c4"]) if i not in GC.excluded_rows(names, P.EXCL)) >= P.GAIN_BOUNDS[0]
                                         and F["c4"].max() <= P.GAIN_BOUNDS[1] and np.abs(F["delays"]).max() < P.DELAY_MAX and F["converged"]),
                 "split": {k: [round(v["gain"], 3), [round(x, 3) for x in v["ci95"]]] for k, v in
                           P.split_check(rc, rr, ns, STA, model).items()}}
    print(form, json.dumps(out[form]))
GC.fit_attenuation = _fa
json.dump(out, open(f"diag/p1_cal_s16_explore{TAG}.json", "w"), indent=1)
