"""V5 variants read in the V6 frame (record SNR via snr_def="record", all stations, rule A) on the V4 window
(Ridgecrest 08-08..08-22, already used: variant SELECTION only, never evidence). Declared in card.md, section
"Variantes en el marco de V6". Usage:
  python v6frame.py picks --variant D+
  python v6frame.py picks --variant D+ --ref model --limit 600      (1-D bias control, as in V6)
  python v6frame.py report --variant D+
Work folder /home/user/v5run/v6_<variant> (targets = V4 window); donors = the variant's donor folder from V5 prep."""
import argparse, importlib.util, json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


V6 = _load("v6run", ROOT / "experiments/exploratory/V6-GEN-CONFIRM/run.py")
V5 = _load("v5run", HERE / "run.py")
SEED = 20261232                       # the V5 selection seed (declared), not V6's 20261233
RUN = Path("/home/user/v5run")
SRC = Path("/home/user/v4work")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["count", "picks", "report"])
    ap.add_argument("--variant", required=True, choices=["D+", "Uinf", "R8", "U20", "R5", "B"])
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--ref", choices=["analyst", "model"], default="analyst",
                    help="model: the 1-D bias run, as in V6 (use with --limit 600)")
    a = ap.parse_args()
    W = RUN / f"v6_{a.variant}"
    W.mkdir(parents=True, exist_ok=True)
    for f in ("isolated.json", "events.json", "raw", "phases"):
        if (SRC / f).exists() and not (W / f).exists():
            (W / f).symlink_to(SRC / f)
    v = dict(V5.BASE, **V5.VARIANTS[a.variant])
    R = V6.R                                           # V4 run module shared by V6 (same object V5 would patch)
    V5.R = R
    if v["pool"] == "v3+used":                         # same donor pool rule as V5's D+
        half = R.v3_half()
        extra = {e["id"] for w in ("v4work", "v5work") for e in json.load(open(Path("/home/user") / w / "isolated.json"))["isolated"]}
        R.v3_half = lambda: half | extra
    ns = argparse.Namespace(net="ridgecrest", work=str(W), donors=str(RUN / f"{a.variant}_donors"),
                            ref=a.ref, quick=a.quick, limit=a.limit)
    R.MAX_KM, R.MAX_USES, R.RATIO = v["km"], v["uses"], v["ratio"]
    V6.R.SEED = SEED
    getattr(V6, f"stage_{a.stage}")(ns)
    if a.stage == "picks" and V6.R.SEED != SEED:
        sys.exit("seed changed under us")


if __name__ == "__main__":
    main()
