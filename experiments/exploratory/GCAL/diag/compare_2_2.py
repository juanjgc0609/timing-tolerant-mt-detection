"""2/2 equivalence of confirm_ext (review 6512543448 A). Reproduce from the repository root:
  git worktree add /tmp/old 9949c8e
  cp experiments/exploratory/GCAL/diag/smoke_confirm_ext_tune.py /tmp/old/experiments/exploratory/GCAL/diag/
  (cd /tmp/old/experiments/exploratory/GCAL && SMOKE_FC=2.0,2.0 SMOKE_OUT=/tmp/old22.json python diag/smoke_confirm_ext_tune.py)
  (cd experiments/exploratory/GCAL && SMOKE_FC=2.0,2.0 SMOKE_OUT=/tmp/new22.json python diag/smoke_confirm_ext_tune.py)
  python experiments/exploratory/GCAL/diag/compare_2_2.py /tmp/old22.json /tmp/new22.json
(TTMT_WORK_ROOT and TTMT_DATA_ROOT set; tune targets only.)"""
import json, sys
o, n = (json.load(open(p)) for p in sys.argv[1:3])
d = 0.0
for a, b in zip(o["rows"], n["rows"]):
    for ko, kn in (("C4t", "cand"), ("ray", "ray"), ("ray_d", "ray_d"), ("C4t", "C4t@2"), ("ray", "ray@2"),
                   ("ray_d", "ray_d@2")):
        d = max(d, abs(a[ko] - b[kn]))
dc = max(abs(a[k] - b[k]) for a, b in zip(o["controls"], n["controls"]) for k in ("ray", "ray_d", "cand")
         if a[k] is not None)
res = {"n_rows": [len(o["rows"]), len(n["rows"])], "n_controls": [len(o["controls"]), len(n["controls"])],
       "max_abs_diff_rows": d, "max_abs_diff_controls": dc,
       "primary_gain": [o["summary"]["vs_best_ray"]["C4t"]["gain"], n["summary"]["primary"]["gain"]],
       "ci": [o["summary"]["vs_best_ray"]["C4t"]["ci95"], n["summary"]["primary"]["ci95"]],
       "controls": [o["summary"]["controls"], n["summary"]["controls"]]}
print(json.dumps(res, indent=1))
json.dump(res, open("experiments/exploratory/GCAL/diag/smoke_2_2_equivalence.json", "w"), indent=1)
