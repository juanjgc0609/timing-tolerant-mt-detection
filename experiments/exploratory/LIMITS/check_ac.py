"""Numerical checks of Appendix AC (T1-T4), seed 20270101. Output: check_ac_out.txt. numpy + scipy only."""
import numpy as np
from scipy.stats import norm

rng = np.random.default_rng(20270101)
N_MC = 200_000
out = []

# T1: NP with known signal is attained by the whitened matched filter; Pinsker/TV bounds vs NP at small alpha
n, d, a = 200, 3.0, 1e-2
s = rng.standard_normal(n); s *= d / np.linalg.norm(s)
X = rng.standard_normal((N_MC, n)); za = norm.isf(a)
t0, t1 = X @ s / d, (X + s) @ s / d
out.append(f"T1 MC: FA {np.mean(t0 > za):.4f} (alpha {a}), Pd {np.mean(t1 > za):.4f}, theory {norm.sf(za - d):.4f}")
for al in (1e-2, 1e-4, 30 / (3600 * 100 * 1e4)):
    z = norm.isf(al)
    out.append(f"T1 bounds alpha {al:.2e} d 3: NP {norm.sf(z - 3):.4f}  alpha+TV {min(1, al + 2 * norm.cdf(1.5) - 1):.4f}"
               f"  alpha+Pinsker {min(1, al + 1.5):.4f}")

# T2: mismatch rho and search price (max over N independent trials, threshold eta_N)
g = s + 0.15 * rng.standard_normal(n); g /= np.linalg.norm(g); rho = g @ s / d
out.append(f"T2 mismatch: rho {rho:.3f} MC Pd {np.mean((X + s) @ g > za):.4f} theory {norm.sf(za - rho * d):.4f}")
for N in (1, 10, 100, 1000):
    eta = norm.isf(a / N)                                 # Bonferroni threshold of the max over N
    Z = rng.standard_normal((20_000, N))
    fa = np.mean(Z.max(1) > eta)
    out.append(f"T2 search N {N:5d}: eta_N {eta:.3f} (sqrt(2 log N) {np.sqrt(2 * np.log(N)) if N > 1 else 0:.3f}),"
               f" FA of max {fa:.4f} <= {a}, Pd at d 3 with search {norm.sf(eta - d):.4f}")

# T3: a pick-based test (count of stations whose own matched filter exceeds a pick threshold) vs NP, same alpha
K, dk = 7, 3.0 / np.sqrt(7)                               # 7 stations, network d = 3
Y0 = rng.standard_normal((N_MC, K)); Y1 = Y0 + dk
for pick in (1.0, 1.5, 2.0):
    c0, c1 = (Y0 > pick).sum(1), (Y1 > pick).sum(1)
    # smallest count threshold with FA <= alpha; randomisation ignored (conservative for the pick test)
    for m in range(K + 1):
        if np.mean(c0 >= m) <= a:
            break
    out.append(f"T3 picks (thr {pick}): count >= {m}, FA {np.mean(c0 >= m):.4f}, Pd {np.mean(c1 >= m):.4f}"
               f" <= NP {norm.sf(za - 3):.4f}")

# T4: Laplace noise of the same variance: LR-optimal test exceeds the Gaussian 'ceiling'
b = 1 / np.sqrt(2); amp = d / np.sqrt(n)
L0 = rng.laplace(0, b, (N_MC, n))
llr = lambda Y: (np.abs(Y) - np.abs(Y - amp)).sum(1) / b
thr = np.quantile(llr(L0), 1 - a)
out.append(f"T4 Laplace: LR-optimal Pd {np.mean(llr(L0 + amp) > thr):.4f} vs Gaussian NP {norm.sf(za - d):.4f}"
           f" vs Fisher-information prediction {norm.sf(za - d * np.sqrt(2)):.4f}")
print("\n".join(out))
