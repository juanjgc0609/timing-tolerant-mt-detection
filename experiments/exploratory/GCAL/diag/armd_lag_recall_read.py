"""p1_cal_card §17.18 reader: arm D recall at P1's operating point (30 false detections per hour of record) with the
registered network lag N vs the per-station median table T-med, paired, exact McNemar; controls on the first 20."""
import json
import numpy as np
from scipy.stats import binom
R = [json.loads(l) for l in open("diag/armd_lag_recall_parts.jsonl") if l.strip()]
ERR = [r for r in R if "error" in r]; R = [r for r in R if "error" not in r]
n = len(R); hours = n * 6.0 / 3600.0; allowed = int(np.floor(30.0 * hours))


def thr(key, rows):
    f = np.sort(np.concatenate([np.array(r[key]["false"], float) for r in rows] + [np.zeros(0)]))[::-1]
    return float(f[allowed]) if f.size > allowed else float("-inf")


TH = {k: thr(k, R) for k in ("N", "Tmed")}
hitN = np.array([r["N"]["hit"] > TH["N"] for r in R]); hitT = np.array([r["Tmed"]["hit"] > TH["Tmed"] for r in R])
b, c = int((hitT & ~hitN).sum()), int((hitN & ~hitT).sum()); m = b + c
p = float(min(1.0, 2 * min(binom.cdf(min(b, c), m, 0.5), 1.0))) if m else 1.0
C = [r for r in R if "neg_perm" in r]
thP = thr("neg_perm", R) if False else TH["N"]                        # controls read at N's threshold (declared)
pos = (np.mean([r["pos_N030_delayed"]["hit"] > thP for r in C]) - np.mean([r["pos_N_delayed"]["hit"] > thP for r in C])) if C else None
neg = int(sum(r["neg_perm"]["hit"] > thP for r in C) - sum(r["N"]["hit"] > thP for r in C)) if C else None
ctrl = bool(C) and pos >= 0.25 and abs(neg) <= 2
out = {"n": n, "errors": [(r["id"], r["error"][:80]) for r in ERR], "hours": hours, "allowed_false": allowed,
       "threshold": TH, "recall": {"N": float(hitN.mean()), "Tmed": float(hitT.mean())},
       "T_only": b, "N_only": c, "mcnemar_exact_p": p, "n_control": len(C),
       "control_pos_recall_gain": pos, "control_neg_perm_diff_events": neg, "controls_pass": ctrl,
       "no_dead_station": {"n": int(sum(not r["N"]["dead"] for r in R)),
                           "T_only": int(sum(t and not h for t, h, r in zip(hitT, hitN, R) if not r["N"]["dead"])),
                           "N_only": int(sum(h and not t for t, h, r in zip(hitT, hitN, R) if not r["N"]["dead"]))}}
hitT_atN = np.array([r["Tmed"]["hit"] > TH["N"] for r in R])       # descriptive (review): T-med at N's threshold
out["descriptive_Tmed_at_N_threshold"] = {"recall": float(hitT_atN.mean()), "T_only": int((hitT_atN & ~hitN).sum()),
                                          "N_only": int((hitN & ~hitT_atN).sum()),
                                          "threshold_difference_Tmed_minus_N": TH["Tmed"] - TH["N"]}
out["reading"] = ("controls fail: no reading" if not ctrl else
                  "T-med raises arm D recall" if p < 0.05 and b > c else
                  "T-med lowers arm D recall" if p < 0.05 and c > b else "inconclusive")
print(json.dumps(out, indent=1))
json.dump(out, open("diag/armd_lag_recall.json", "w"), indent=1)
