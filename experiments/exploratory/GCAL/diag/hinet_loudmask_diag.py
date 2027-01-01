"""card 19.13 (descriptive, cloud, stored rows only): how the loud-stretch mask (b) and the same-date reference (c)
move each method's margins relative to the registered reading (a), per event. No verdict changes."""
import json
import numpy as np
for f in ("", "_45"):
    A, B, C = (json.load(open(f"confirm_ext_hinet{f}{s}.json")) for s in ("", "_loudmask", "_samedate"))
    ids = [r["id"] for r in A["rows"]]
    assert ids == [r["id"] for r in B["rows"]] == [r["id"] for r in C["rows"]], "usable sets differ"
    print(f"{'4.5' if f else '2.0'} Hz: n {len(ids)} (same usable events in a, b and c)")
    for k in ("cand", "ray", "ray_d"):
        a, b, c = (np.array([r[k] for r in D["rows"]]) for D in (A, B, C))
        print(f"  {k:6s} median margin a {np.median(a):.3f}  b {np.median(b):.3f}  c {np.median(c):.3f};"
              f"  b/a per event median {np.median(b / a):.2f} [{(b / a).min():.2f}, {(b / a).max():.2f}];"
              f"  c/a {np.median(c / a):.2f} [{(c / a).min():.2f}, {(c / a).max():.2f}]")
    for nm, D in (("a", A), ("b", B), ("c", C)):
        print(f"  {nm}: share of events with margin >= 1: cand "
              f"{np.mean([r['cand'] >= 1 for r in D['rows']]):.2f}, ray {np.mean([r['ray'] >= 1 for r in D['rows']]):.2f}")
