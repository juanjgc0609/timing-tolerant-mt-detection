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
- (a) Gaussian oracle with lambda_hat: Pd = Phi(sqrt(max(lambda_hat, 0)) - z_alpha), the Neyman-Pearson power for a
  KNOWN waveform in Gaussian noise (T1). "Detected" = Pd >= 0.5, i.e. lambda_hat >= z_alpha^2. It is NOT a ceiling
  with real noise (T4, heavy tails; F1, dependence between stations): it is the theoretical reference.
- (b) Realisable detector (lower bound): the same whitened energy, with the threshold at the empirical 1 - alpha
  quantile of the same statistic on noise windows of the same length. It does not know the waveform, so it is
  weaker than any waveform-aware optimum: it shows what can AT LEAST be achieved.
- (e) Tails: excess kurtosis and the 4-sigma tail ratio of the whitened noise (Gaussian: 0 and 1).
- alpha for a single test: B * L / 3600 (B false alarms per hour, L the window length in s), the level of a detector
  that tested every disjoint window of length L at the budget B.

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


def oracle_detects(lam, alpha):
    return bool(lam >= norm.isf(alpha) ** 2)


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


def verdict(det_a, det_b, det_d, heavy, low=0.20, high=0.50, p_mc=0.05):
    """Outcome of the LIMITS rule (card section "Criterio"). det_a, det_b, det_d: booleans per event for the Gaussian
    oracle (a), the realisable detector (b) and arm D, on the same events. heavy: result of ``heavy_tails``.

    Returns (outcome, details). Outcomes, checked in this order:
      'datos'      upper Wilson bound of (a) < low, and no heavy tails
      'ninguno'    upper bound of (a) < low, but heavy tails (the Gaussian ceiling does not hold: T4)
      'metodo'     lower bound of (b) >= high, and arm D detects fewer (one-sided exact McNemar p < p_mc)
      'sin_problema' lower bound of (b) >= high, and arm D not worse than (b)
      'mixto'      anything else
    """
    a, b, d = (np.asarray(x, bool) for x in (det_a, det_b, det_d))
    n = len(a)
    ka, kb, kd = int(a.sum()), int(b.sum()), int(d.sum())
    ia, ib, idd = wilson(ka, n), wilson(kb, n), wilson(kd, n)
    only_b, only_d = int(np.sum(b & ~d)), int(np.sum(d & ~b))
    p = exact_mcnemar(only_b, only_d)
    det = dict(n=n, a=(ka, ia), b=(kb, ib), d=(kd, idd), only_b=only_b, only_d=only_d, p_mcnemar=p, heavy=heavy)
    if ia[1] < low:
        return ("ninguno" if heavy else "datos"), det
    if ib[0] >= high:
        return ("metodo" if p < p_mc else "sin_problema"), det
    return "mixto", det
