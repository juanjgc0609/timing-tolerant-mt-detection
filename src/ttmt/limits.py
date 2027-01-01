"""Detection limits (LIMITS card, `experiments/exploratory/LIMITS/card.md`): how much of an event set any detector could
see, and whether the misses of a method are the data's or the method's. Owner's choice of 1 January 2027 ("Paquete
recomendado"); design v3 of `/mnt/project-files/cotas-deteccion/propuesta-cotas-deteccion.md`, reviewed.

Quantities, per event, with the origin time and location KNOWN (catalogue), on data already band-passed by the
caller:

- Whitening. Each channel is pre-whitened by an AR(p) filter fitted (Yule-Walker) on that channel's noise windows,
  then scaled to unit variance on the same noise. Under stationary Gaussian noise the whitened noise is ~i.i.d. N(0,1).
- lambda_hat (glossary: "energía blanqueada en exceso"). sum of squared whitened samples over the event window minus
  its noise expectation (the number of samples). Unbiased for the whitened signal energy lambda when signal and noise
  are independent; var ~ 2 n + 4 lambda under Gaussian noise.
- (a) Gaussian oracle, amendment 1 of the card: an event is CERTIFIED below (above) the oracle's threshold when the
  one-sided 95 % upper (lower) bound of its lambda estimate is below (above) z_alpha^2 (``certify``). The raw-energy
  lambda_hat has sd sqrt(2 n + 4 lambda) >> z^2, so with it almost nothing is certified (review of 0076994); the card
  compares the estimators O1-O4 in simulation (``sim_lambda.py``). Pd = Phi(sqrt(lambda) - z) is NOT a ceiling with
  real noise (T4, heavy tails; F1, dependence between stations).
- (b) Realisable detector (lower bound): the same whitened energy, with the threshold at the empirical 1 - alpha
  quantile of the same statistic on noise windows of the same length. It does not know the waveform, so it is
  weaker than any waveform-aware optimum: it shows what can AT LEAST be achieved.
- (e) Tails: excess kurtosis and the 4-sigma tail ratio of the whitened noise (Gaussian: 0 and 1); descriptive, and
  the rule only for the 8.3e-9 sensitivity (amendment 1). The primary validity rule is ``statistic_validity``.
- alpha for a single test: B * L / 3600 (B false alarms per hour, L the window length in s), the level of a detector
  that tested every disjoint window of length L at the budget B. A lax level (0.08-0.33 for L 10-40 s); the distance
  to the search level 8.3e-9 is the price of the search.

Decision (card, written before any run): ``verdict``. Intervals: Wilson 95 %. Paired test: ``stats.exact_mcnemar``
(single source, rule 27). numpy and scipy only.
"""
from math import sqrt

import numpy as np
from scipy.stats import kurtosis, norm

from .stats import exact_mcnemar

AR_ORDER = 8
KURT_HEAVY = 1.0        # median excess kurtosis over channels above this -> heavy tails (card, written before)
TAIL4_HEAVY = 5.0       # or P(|x| > 4) / Gaussian P(|x| > 4) above this -> heavy tails
GAUSS_TAIL4 = 2 * norm.sf(4.0)


def alpha_single(budget_per_hour, window_s):
    """per-test level of a single known-time test at a budget of false alarms per hour."""
    return float(budget_per_hour) * float(window_s) / 3600.0


def fit_ar(noise, p=AR_ORDER):
    """Yule-Walker AR(p) fit on one channel's noise (1-D array or list of 1-D arrays). Returns (a, sd): the whitening
    filter e_t = x_t - sum_k a_k x_{t-k} and the sd of e on the same noise."""
    segs = [np.asarray(s, float) for s in (noise if isinstance(noise, (list, tuple)) else [noise])]
    segs = [s[np.isfinite(s)] - np.nanmean(s) for s in segs if np.isfinite(s).sum() > 4 * p]
    if not segs:
        raise ValueError("no usable noise")
    n = sum(len(s) for s in segs)
    r = np.array([sum(float(np.dot(s[:len(s) - k], s[k:])) for s in segs) / n for k in range(p + 1)])
    R = np.array([[r[abs(i - j)] for j in range(p)] for i in range(p)])
    a = np.linalg.solve(R + 1e-12 * r[0] * np.eye(p), r[1:])
    e = np.concatenate([_filt(s, a) for s in segs])
    return a, float(np.std(e))


def _filt(x, a):
    p = len(a)
    x = np.asarray(x, float)
    e = x.copy()
    for k in range(1, p + 1):
        e[k:] -= a[k - 1] * x[:-k]
    return e[p:] if len(x) > p else e[:0]


def whiten(x, a, sd):
    """whitened, unit-variance series (the first p samples are dropped)."""
    return _filt(x, a) / sd


def window_energy(w, i0, i1):
    """sum of squares and number of finite samples of a whitened series in [i0, i1)."""
    seg = np.asarray(w[max(i0, 0):max(i1, 0)], float)
    seg = seg[np.isfinite(seg)]
    return float(np.sum(seg ** 2)), int(seg.size)


def lambda_hat(energy, n):
    """excess whitened energy (unbiased for lambda under unit-variance white noise)."""
    return float(energy) - float(n)


def oracle_pd(lam, alpha):
    """(a) Neyman-Pearson power of the known-waveform test in Gaussian noise."""
    return float(norm.sf(norm.isf(alpha) - sqrt(max(float(lam), 0.0))))


def certify(est, sd, alpha, q=1.6448536269514722):
    """three states of (a): +1 certified above z_alpha^2, -1 certified below, 0 indeterminate (one-sided 95 % bounds)."""
    z2 = norm.isf(alpha) ** 2
    return 1 if est - q * sd > z2 else (-1 if est + q * sd < z2 else 0)


def energy_sd(lam, n):
    """sd of the raw-energy lambda_hat under white Gaussian noise (plug-in lambda clipped at 0)."""
    return float(sqrt(2.0 * n + 4.0 * max(float(lam), 0.0)))


def statistic_validity(noise_E, n, alpha, lo=0.8, hi=1.25):
    """primary validity rule of the Gaussian reading (card, amendment 1): on noise windows with n whitened samples
    each, var(E)/(2n) in [lo, hi] and the false-alarm rate at the chi2_n threshold inside the binomial 95 % interval
    of alpha. Returns (ok, ratio, rate, interval)."""
    from scipy.stats import binom, chi2
    E = np.asarray(noise_E, float)
    ratio = float(np.var(E, ddof=1) / (2.0 * n))
    rate = float(np.mean(E > chi2.isf(alpha, n)))
    k_lo, k_hi = binom.ppf(0.025, len(E), alpha), binom.ppf(0.975, len(E), alpha)
    iv = (k_lo / len(E), k_hi / len(E))
    return bool(lo <= ratio <= hi and iv[0] <= rate <= iv[1]), ratio, rate, iv


def empirical_threshold(noise_stats, alpha):
    """(b) 1 - alpha quantile of the statistic on noise windows; needs >= 1/alpha windows, else ValueError."""
    v = np.sort(np.asarray(noise_stats, float))
    if len(v) * alpha < 1:
        raise ValueError(f"{len(v)} noise windows cannot estimate a {alpha:g} quantile")
    return float(np.quantile(v, 1.0 - alpha, method="higher"))


def tails(w):
    """(e) excess kurtosis and 4-sigma tail ratio of a whitened noise series."""
    w = np.asarray(w, float)
    w = w[np.isfinite(w)]
    w = (w - w.mean()) / w.std()
    return float(kurtosis(w, fisher=True)), float(np.mean(np.abs(w) > 4.0) / GAUSS_TAIL4)


def heavy_tails(kurts, tail4s):
    """card rule for (e): heavy if the median excess kurtosis > KURT_HEAVY or the median 4-sigma ratio > TAIL4_HEAVY."""
    return bool(np.median(kurts) > KURT_HEAVY or np.median(tail4s) > TAIL4_HEAVY)


def wilson(k, n, z=1.959963984540054):
    """Wilson score interval of a proportion."""
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def verdict(cert_a, det_b, det_d, valid, share=0.80, high=0.50, p_mc=0.05):
    """Outcome of the LIMITS rule (card, amendment 1). cert_a: per event -1/0/+1 from ``certify`` with the chosen
    estimator; det_b, det_d: booleans per event for the realisable detector (b) and arm D, on the same events;
    valid: result of the validity rule of the Gaussian reading (``statistic_validity``, all noise sets).

    Outcomes, checked in this order:
      'datos'        >= share of the events certified below (a)'s threshold, and the Gaussian reading valid
      'ninguno'      >= share certified below, but the Gaussian reading not valid (T4: its ceiling does not hold)
      'metodo'       lower Wilson bound of (b) >= high, and arm D detects fewer (one-sided exact McNemar p < p_mc)
      'sin_problema' lower Wilson bound of (b) >= high, and arm D not worse than (b)
      'mixto'        anything else
    """
    c = np.asarray(cert_a, int)
    b, d = (np.asarray(x, bool) for x in (det_b, det_d))
    n = len(c)
    k_below, k_above = int(np.sum(c == -1)), int(np.sum(c == 1))
    kb, kd = int(b.sum()), int(d.sum())
    ib, idd = wilson(kb, n), wilson(kd, n)
    only_b, only_d = int(np.sum(b & ~d)), int(np.sum(d & ~b))
    p = exact_mcnemar(only_b, only_d)
    det = dict(n=n, a_below=(k_below, wilson(k_below, n)), a_above=(k_above, wilson(k_above, n)), b=(kb, ib),
               d=(kd, idd), only_b=only_b, only_d=only_d, p_mcnemar=p, valid=valid)
    if n and k_below / n >= share:
        return ("datos" if valid else "ninguno"), det
    if ib[0] >= high:
        return ("metodo" if p < p_mc else "sin_problema"), det
    return "mixto", det
