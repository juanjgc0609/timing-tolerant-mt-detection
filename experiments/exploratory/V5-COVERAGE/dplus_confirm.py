"""Single confirmation of D+ on Ridgecrest 2019-09-19..10-02 (card.md, "Confirmación única de D+", 0053bdc; owner
2027-01-01 23:12 UTC). Same V6 stages, unchanged; D+ donor pool (v3 half of D-3 + the V4 window + the V4 confirmation
window, read only); targets in /home/user/v7work are never donors; seed 20261234.
    python dplus_confirm.py count | picks | picks --ref model --limit 600 | report"""
import argparse, importlib.util, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
spec = importlib.util.spec_from_file_location("v6run", ROOT / "experiments/exploratory/V6-GEN-CONFIRM/run.py")
V6 = importlib.util.module_from_spec(spec); spec.loader.exec_module(V6)
SEED, WORK, DONORS = 20261234, Path("/home/user/v7work"), Path("/home/user/v5run/D+_donors")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["count", "picks", "report"])
    ap.add_argument("--ref", choices=["analyst", "model"], default="analyst")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    R = V6.R
    half = R.v3_half()
    extra = {e["id"] for w in ("v4work", "v5work") for e in json.load(open(Path("/home/user") / w / "isolated.json"))["isolated"]}
    targets = {e["id"] for e in json.load(open(WORK / "isolated.json"))["isolated"]}
    assert not (targets & (half | extra)), "a target of the new window is in the donor pool"
    R.v3_half = lambda: half | extra
    R.MAX_KM, R.MAX_USES, R.RATIO, R.SEED = 3.0, 10, 4.0, SEED
    ns = argparse.Namespace(net="ridgecrest", work=str(WORK), donors=str(DONORS), ref=a.ref, quick=a.quick,
                            limit=a.limit, controls="registered")
    getattr(V6, f"stage_{a.stage}")(ns)


if __name__ == "__main__":
    main()
