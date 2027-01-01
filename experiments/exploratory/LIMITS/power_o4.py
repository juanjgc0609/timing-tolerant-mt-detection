"""Power of the LIMITS data-limit outcome under amendment 1 (O4), seed 20270103: per-event P(certified below z^2) at
lambda = z^2/4, z^2/16, z^2/64 for three scatters, then P(>= 64 of 80 certified) (the 80 % rule) by the binomial."""
import numpy as np
from scipy.stats import binom
import sim_lambda as S
S.rng = np.random.default_rng(20270103)
for sig in (0.5, 1.0, 1.5):
    row = []
    for f in (4, 16, 64):
        p = np.mean([S.o4(S.Z2 / f, sig)[1] for _ in range(400)])
        row.append(f"z2/{f}: p {p:.2f} P(>=64/80) {binom.sf(63, 80, p):.2f}")
    print(f"sigma {sig}: " + "; ".join(row))
