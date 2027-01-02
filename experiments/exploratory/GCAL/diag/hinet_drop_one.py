"""card 19.14 (EXPLORATORY, not registered; laptop, Hi-net windows): the registered statistic, reference (a) only,
with one station's rows zeroed in every operator (candidate and ray alike), for each of the 7 stations, at 2 Hz and
4.5 Hz vs the best 1-D ray at 3 Hz. Same sample, same usable events, same seed. Outputs
diag/hinet_drop_<STA>_<fc>.json; console to diag/hinet_drop_one_out.txt.
Run from experiments/exploratory/GCAL with both TTMT_*_ROOT:  python diag/hinet_drop_one.py C:/Users/juanj/ttmt/v3_hinet"""
import sys, types
W = sys.argv[1]
sys.argv = ["x"]; sys.path.insert(0, ".")
import run as G
for fc in (2.0, 4.5):
    for i, s in enumerate(G.HN_STATIONS):
        G.DROP_STATION[0] = i
        print(f"=== drop {s} (index {i}), candidate {fc} Hz", flush=True)
        a = types.SimpleNamespace(select2="select2.json", confirm="confirm.json", work=W, n=150, cand_fc=fc,
                                  ray_fc=3.0, force_loudmask=False, primary_only=True,
                                  out=f"diag/hinet_drop_{s}_{fc:g}.json")
        G.confirm_ext_hinet_stage(a)
G.DROP_STATION[0] = None
