"""Known-truth check of the amendment 7b rule code (rule 40), without data or EQNet2: the three-outcome classifier and
the bootstrap by record of `eqnet2_same_context.py` on synthetic d with a known answer. Usage: python this.py"""
import importlib.util
from pathlib import Path
import numpy as np

spec = importlib.util.spec_from_file_location("sc", Path(__file__).resolve().parent / "eqnet2_same_context.py")
sc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sc)
rng = np.random.default_rng(sc.SEED)
g = [f"r{i % 10}" for i in range(110)]
cases = {"zero (negative control by construction)": (np.zeros(110), "fail"),
         "float32 jitter below EPS": (rng.uniform(0, 5e-5, 110), "fail"),
         "large effect": (0.5 + rng.normal(0, 0.05, 110), "pass"),
         "small real effect": (0.04 + rng.normal(0, 0.01, 110), "near"),
         "no effect, noisy": (rng.normal(0, 0.05, 110), "fail")}
bad = 0
for name, (d, want) in cases.items():
    med, lo, hi = sc.boot(d, g, rng)
    got = sc.outcome(lo, med)
    bad += got != want
    print(f"{name}: median {med:.4f}, 2.5 % {lo:.4f} -> {got} (expected {want})")
print("all as expected" if not bad else f"{bad} unexpected")
raise SystemExit(bad)
