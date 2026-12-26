"""p1_cal_card §1 diagnosis (rule 39), after the run failed sanity: per (station, phase) gain, delay and data
availability of the full fit; the attenuation law against the grid edges. Same events and code as p1_cal.py."""
import json, sys
sys.argv, a = sys.argv[:1], sys.argv[1:]
import numpy as np
sys.path.insert(0, ".")
import p1_cal as P
E, names, STA, model = P.load(a[0])
rc = P.rows_for(E, P.FC, STA, model)
F = P.fit(rc, len(names), STA, model)
g = F["c4"].reshape(2, len(names), 3)[:, :, 0]
have = np.array([e["have"] for e in E]); arr = np.array([np.isfinite(e["arr"]) for e in E])
out = {"p3": list(F["p3"]), "grid_edges": {"a": [0.0, 3.0], "bP": [0.0, 1.6], "bS": [0.0, 1.6], "r": [0.25, 16.0]},
       "stations": {s: {"gain_P": float(g[0, k]), "gain_S": float(g[1, k]), "delay_P": float(F["delays"][k, 0]),
                        "delay_S": float(F["delays"][k, 1]), "events_with_data": int(have[:, k].sum()),
                        "picks_P": int(arr[:, k, 0].sum()), "picks_S": int(arr[:, k, 1].sum())}
                    for k, s in enumerate(names)}}
print(json.dumps(out, indent=1))
json.dump(out, open("diag/p1_cal_diag.json", "w"), indent=1)
