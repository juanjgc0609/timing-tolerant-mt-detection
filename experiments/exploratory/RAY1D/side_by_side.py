"""RAY1D, side by side (owner's request of 7 December 2026, descriptive; no zone, no new criterion).

From measure.json (the rows of the recorded measure stage; nothing is re-measured): per set and per operator
(straight G, G_ray, G_ray with free surface), on the same targets and stations, the median margin m (CAP6, main) and
m without cap, each with a 95 % interval by realisation (10 000 resamples); and, paired per target, the share of
targets where G_ray gives a larger m than the straight G. Bootstrap seed 20261207, its own stream.
Usage: python side_by_side.py [measure.json]
"""
import json, sys
from pathlib import Path
import numpy as np

B, SEED = 10000, 20261207
OPS = ("straight", "ray", "ray_fs")


def main(path):
    rows = json.loads(Path(path).read_text())["rows"]
    rng = np.random.default_rng(SEED)
    for sid in sorted({r["set_id"] for r in rows}):
        r = [x for x in rows if x["set_id"] == sid]
        labs = sorted({x["label"] for x in r})
        by = {l: [x for x in r if x["label"] == l] for l in labs}
        idx = [rng.choice(len(labs), len(labs)) for _ in range(B)]
        print(f"{sid}: n {len(r)} targets in {len(labs)} realisations, same targets and stations for every operator")

        def stat(f):
            pt = f(r)
            bs = [f([x for i in ii for x in by[labs[i]]]) for ii in idx]
            lo, hi = np.quantile(bs, [0.025, 0.975])
            return f"{pt:.3f} [95 % {lo:.3f}, {hi:.3f}]"

        for tag, name in (("m", "m (CAP6, main)"), ("m_nocap", "m without cap (descriptive)")):
            print(f"  {name}")
            for k in OPS:
                lab = {"straight": "straight G", "ray": "G_ray", "ray_fs": "G_ray + free surface (descriptive)"}[k]
                print(f"    {lab:36s} median {stat(lambda rr, k=k: float(np.median([x[f'{tag}|{k}'] for x in rr])))}")
            print(f"    share of targets with G_ray > straight: "
                  f"{stat(lambda rr: float(np.mean([x[f'{tag}|ray'] > x[f'{tag}|straight'] for x in rr])))}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("measure.json"))
