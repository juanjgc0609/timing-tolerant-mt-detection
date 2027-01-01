"""E1' precision (rule 30), seed 20270104: 95 % CI half-width of the gap in dB, log10(lambda50_D / lambda50_oracle),
for a probit curve of slope like the oracle at the search level (10-90 % over ~4 dB) and a fine grid of 13 levels
(1 dB steps) x R injections, templates clustered (K templates with a random lambda50 offset of sd s_t dB).
Cluster bootstrap over templates (1000). The oracle's lambda50 is taken as known (it is theory, checked by injection)."""
import numpy as np
from scipy.stats import norm
rng = np.random.default_rng(20270104)
lv = np.arange(-6, 7, 1.0)                          # dB around the true lambda50 of arm D
SLOPE = 2.56 / 4.0                                  # probit units per dB (10-90 % over 4 dB)


def fit50(x, k, n):
    # probit fit by grid search on (mu, slope); returns mu in dB
    best, mu_b = -np.inf, 0.0
    for mu in np.arange(-6, 6.01, 0.1):
        for sl in (0.3, 0.45, 0.64, 0.9):
            p = np.clip(norm.cdf(sl * (x - mu)), 1e-6, 1 - 1e-6)
            ll = np.sum(k * np.log(p) + (n - k) * np.log(1 - p))
            if ll > best:
                best, mu_b = ll, mu
    return mu_b


for K, R, st in ((7, 40, 0.0), (7, 40, 2.0), (7, 40, 4.0), (14, 40, 2.0), (7, 80, 2.0)):
    hw = []
    for _ in range(60):
        off = rng.normal(0, st, K)
        per = max(1, R // K)
        data = [(lv, rng.binomial(per, norm.cdf(SLOPE * (lv - o)))) for o in off]
        boots = []
        for _ in range(300):
            idx = rng.integers(0, K, K)
            k = np.sum([data[i][1] for i in idx], 0)
            boots.append(fit50(lv, k, per * K))
        hw.append((np.quantile(boots, 0.975) - np.quantile(boots, 0.025)) / 2)
    print(f"K {K:2d} templates, R {R} per level, template sd {st} dB: median CI half-width {np.median(hw):.2f} dB")
