"""Numerical noise of a frozen pick-based comparator (rule 29; written 2 January 2027 before it was run,
descriptive). Reruns the frozen configuration on the same stored PhaseNet probabilities: (a) twice unchanged (is the
pipeline itself deterministic?), (b) with Gaussian noise of standard deviation sigma added to every probability
sample (clipped to [0, 1]), three seeds per sigma, to see how far the objective moves for perturbations of the size
of a CPU/GPU difference.

    python prob_sensitivity.py <tune dir> --frozen FILE [--sigma 1e-6 --sigma 1e-5 --sigma 1e-4] --out PATH
"""
import argparse
import json
import os
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
SETS = ("ss_ridgecrest_2019_egf_v1", "ss_hinet_2012_egf_v1")
TERMS = HERE.parent / "ST-RETUNE" / "terms_ridgecrest_2019.json"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tune")
    ap.add_argument("--frozen", required=True)
    ap.add_argument("--sigma", type=float, action="append", default=None)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    import warnings
    warnings.simplefilter("ignore", RuntimeWarning)
    import tune_cli
    from ttmt.associate import pickers, pipeline as PL, tune as TU
    fz = json.load(open(a.frozen))
    m, cfg, a6 = fz["method"], dict(fz["params"]), "_a6" in os.path.basename(a.frozen)
    recs = []
    for s in SETS:
        rs = TU.load_manifest(os.path.join(a.tune, s, "tune_phasenet.json"), m)
        if a6 and "ridgecrest" in s:
            for r in rs:
                r.data["terms"] = tune_cli.load_terms(str(TERMS), r.data["frame"])
        recs += rs
    orig = pickers.load_probabilities
    run = PL.runner(m)

    def objective(sigma=0.0, seed=0):
        rng = np.random.default_rng(seed)

        def noisy(path, codes=None):
            prob, dt, t0, meta = orig(path, codes)
            if sigma > 0:
                prob = np.clip(prob + rng.normal(0.0, sigma, prob.shape).astype(prob.dtype), 0.0, 1.0)
            return prob, dt, t0, meta
        pickers.load_probabilities = noisy
        try:
            return TU.objective(recs, [run(cfg, r) for r in recs])[0]
        finally:
            pickers.load_probabilities = orig

    out = {"method": m, "frozen": fz["objective"], "unchanged": [objective(), objective()], "perturbed": {}}
    print(json.dumps(out), flush=True)
    for sg in a.sigma or [1e-6, 1e-5, 1e-4]:
        v = [objective(sg, 20270105 + k) for k in range(a.seeds)]
        out["perturbed"][f"{sg:g}"] = {"objectives": v, "max_abs_diff_from_unchanged": float(max(abs(x - out["unchanged"][0]) for x in v))}
        print(json.dumps({f"{sg:g}": out["perturbed"][f"{sg:g}"]}), flush=True)
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
