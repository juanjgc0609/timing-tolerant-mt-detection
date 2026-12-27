"""Rank correlation of D2b's real null gain (C1, neighbour templates) with the scene energy, from the printed lines
of diag/egf_d2b_near_out.txt (review of #103). Bootstrap over scenes, 2,000 draws, seed 1.

    python diag/egf_d2b_null_energy.py > diag/egf_d2b_null_energy_out.txt
"""
import re
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

g, e = [], []
for line in open(Path(__file__).resolve().parent / "egf_d2b_near_out.txt"):
    m = re.match(r"real C1\s*: G ([-\d.e+]+), energy ([-\d.e+]+)", line)
    if m:
        g.append(float(m[1])); e.append(float(m[2]))
g, e = np.array(g), np.array(e)
rho = spearmanr(e, g)[0]
rng = np.random.default_rng(1)
bs = [spearmanr(e[i], g[i])[0] for i in (rng.integers(0, len(g), len(g)) for _ in range(2000))]
lo, hi = np.percentile(bs, [2.5, 97.5])
print(f"real C1 nulls n {len(g)}: Spearman rho(energy, null gain) {rho:.3f} [{lo:.3f}, {hi:.3f}] (bootstrap 95 %)")
