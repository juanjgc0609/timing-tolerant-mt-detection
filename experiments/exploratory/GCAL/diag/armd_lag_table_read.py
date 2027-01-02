"""p1_cal_card §17.16 reader: stage A -> power (sigma of log(neg_shuffled/N) on the 30 control events); stage B ->
the declared reading. Usage: python diag/armd_lag_table_read.py A|B"""
import json, sys
import numpy as np
from scipy.stats import norm
R = [json.loads(l) for l in open("diag/armd_lag_table_parts.jsonl") if l.strip()]
ERR = [r for r in R if "error" in r]; R = [r for r in R if "error" not in r]
print("events with an error (reported, not scored):", [(r["id"], r["stage"], r["error"][:80]) for r in ERR])
A = {r["i"]: r for r in R if r["stage"] == "A"}; B = {r["i"]: r for r in R if r["stage"] == "B"}


def ratio(pairs, seed=20270105):
    pr = [(a, b) for a, b in pairs if a > 0 and b > 0]
    lr = np.log([a / b for a, b in pr])
    bs = np.random.default_rng(seed)
    med = [np.median(bs.choice(lr, lr.size)) for _ in range(2000)]
    return {"n": len(pr), "median_ratio": float(np.exp(np.median(lr))), "ci95": np.exp(np.quantile(med, [0.025, 0.975])).tolist(),
            "became_0": sum(a == 0 < b for a, b in pairs), "left_0": sum(b == 0 < a for a, b in pairs)}


nodead = [r for r in A.values() if not r.get("dead")]
out = {"n_control": len(A), "n_control_no_dead_station": len(nodead), "controls": {"pos": ratio([(r["pos_N030_delayed"], r["pos_N_delayed"]) for r in A.values()]),
                    "neg_shuffled": ratio([(r["neg_shuffled"], r["N"]) for r in A.values()]),
                    "neg_perm": ratio([(r["neg_perm"], r["N"]) for r in A.values()])}}
c = out["controls"]
out["controls_pass"] = bool(c["pos"]["ci95"][0] > 1 and c["neg_shuffled"]["ci95"][1] <= 1.05
                            and 1 / 1.05 <= c["neg_perm"]["median_ratio"] <= 1.05)
lr = np.log([r["neg_shuffled"] / r["N"] for r in A.values() if r["N"] > 0 and r["neg_shuffled"] > 0])
sig = float(np.std(lr, ddof=1)); se = 1.2533 * sig / np.sqrt(120)
out["power"] = {"sigma_log_neg_shuffled_over_N": sig, "se_median_n120": se,
                "mde80_vs_1": float(np.exp((1.96 + 0.8416) * se)),
                "power_true_1.05_lower_gt_1": float(norm.cdf(np.log(1.05) / se - 1.96)),
                "power_true_1.10_lower_gt_1.05": float(norm.cdf((np.log(1.10) - np.log(1.05)) / se - 1.96))}
out["no_recovery_label"] = "no recovery" if out["power"]["power_true_1.05_lower_gt_1"] >= 0.8 else "inconclusive"
if sys.argv[1] == "B":
    N = {i: (A[i]["N"] if i in A else B[i]["N"]) for i in B}
    S = {k: ratio([(B[i][k], N[i]) for i in B]) for k in ("Tmed", "Tmode")}
    S.update({k + "_SLA_JRC2_CCC": ratio([(B[i][k], N[i]) for i in B if B[i]["has_SLA_JRC2_CCC"]]) for k in ("Tmed", "Tmode")})
    live = [i for i in B if not B[i].get("dead") and not (i in A and A[i].get("dead"))]
    S.update({k + "_no_dead_station": ratio([(B[i][k], N[i]) for i in live]) for k in ("Tmed", "Tmode")})
    S["n_no_dead_station"] = len(live)
    hit = {k: float(np.mean([B[i][k] > 0 for i in B])) for k in ("Tmed", "Tmode")}; hit["N"] = float(np.mean([N[i] > 0 for i in B]))
    S["hit_share"] = hit
    rec = any(S[k]["ci95"][0] > 1.05 and hit[k] >= hit["N"] for k in ("Tmed", "Tmode"))
    nor = all(S[k]["ci95"][0] <= 1 for k in ("Tmed", "Tmode"))
    S["reading"] = ("controls fail: no reading" if not out["controls_pass"] else "a per-station table recovers arm D score"
                    if rec else out["no_recovery_label"] if nor else "between (neither rule)")
    out["result"] = S
print(json.dumps(out, indent=1))
json.dump(out, open(f"diag/armd_lag_table_{sys.argv[1]}.json", "w"), indent=1)
