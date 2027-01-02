"""Compare two pick_digest.py outputs (laptop and cloud): per realisation, same pick list or not, pick counts, and
relative difference of the probability sums."""
import json
import sys

L, C = (json.load(open(p)) for p in sys.argv[1:3])
same = 0
for k in sorted(L):
    l, c = L[k], C[k]
    d = l["digest"] == c["digest"]
    same += d
    print(f"{k}: P {l['P']}/{c['P']} S {l['S']}/{c['S']} {'same' if d else 'DIFF'} "
          f"prob_sum rel diff {(l['prob_sum'] - c['prob_sum']) / l['prob_sum']:+.2e}")
print(f"identical pick lists {same} of {len(L)}; picks P {sum(v['P'] for v in L.values())}/{sum(v['P'] for v in C.values())}"
      f" S {sum(v['S'] for v in L.values())}/{sum(v['S'] for v in C.values())}")
