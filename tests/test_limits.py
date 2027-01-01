"""Known-truth controls of ttmt.limits (LIMITS card, rule 40): positive (known lambda injected in coloured noise),
negative (noise only -> rate ~ alpha), tails (Gaussian vs Laplace) and the verdict's five outcomes."""
import numpy as np
from scipy.stats import norm

from ttmt import limits as L


def _ar_noise(rng, n, dist="gauss"):
    e = rng.standard_normal(n) if dist == "gauss" else rng.laplace(0, 1 / np.sqrt(2), n)
    x = np.zeros(n)
    for t in range(2, n):                   # coloured: AR(2)
        x[t] = 1.2 * x[t - 1] - 0.5 * x[t - 2] + e[t]
    return x


def test_whitening_gives_unit_white_noise():
    rng = np.random.default_rng(1)
    x = _ar_noise(rng, 40000)
    a, sd = L.fit_ar(x[:20000])
    w = L.whiten(x[20000:], a, sd)
    assert abs(w.std() - 1) < 0.03
    assert abs(np.corrcoef(w[:-1], w[1:])[0, 1]) < 0.03


def test_positive_control_lambda_hat_unbiased_and_empirical_rate():
    rng = np.random.default_rng(2)
    noise = _ar_noise(rng, 60000)
    a, sd = L.fit_ar(noise)
    nwin, lam_true, alpha = 200, 36.0, 0.05
    pulse = np.sin(2 * np.pi * np.arange(nwin) / 25.0) * np.hanning(nwin)
    lam_hats, noise_stats, hits = [], [], []
    wn = L.whiten(_ar_noise(rng, 400 * (nwin + 20)), a, sd)
    for k in range(400):
        noise_stats.append(L.window_energy(wn, k * (nwin + 20), k * (nwin + 20) + nwin)[0])
    thr = L.empirical_threshold(noise_stats, alpha)
    for k in range(300):
        seg = _ar_noise(rng, nwin + 400)
        ws = L.whiten(seg, a, sd)
        sw = L.whiten(np.r_[np.zeros(400), pulse], a, sd)      # whitened signal (linear filter)
        sw *= np.sqrt(lam_true / np.sum(sw[-nwin:] ** 2))
        w = ws + sw
        e, n = L.window_energy(w, len(w) - nwin, len(w))
        lam_hats.append(L.lambda_hat(e, n))
        hits.append(e > thr)
    assert abs(np.mean(lam_hats) - lam_true) < 4 * np.sqrt((2 * nwin + 4 * lam_true) / 300)
    # energy detector with n = 200 samples: power from the chi2 approximation
    p_theory = norm.sf((np.quantile(noise_stats, 1 - alpha) - nwin - lam_true) / np.sqrt(2 * nwin + 4 * lam_true))
    assert abs(np.mean(hits) - p_theory) < 0.12


def test_negative_control_noise_only_rate_is_alpha():
    rng = np.random.default_rng(3)
    x = _ar_noise(rng, 30000)
    a, sd = L.fit_ar(x)
    w = L.whiten(_ar_noise(rng, 2 * 600 * 120), a, sd)
    st = [L.window_energy(w, k * 120, k * 120 + 100)[0] for k in range(1200)]
    thr = L.empirical_threshold(st[:600], 0.05)
    assert abs(np.mean(np.array(st[600:]) > thr) - 0.05) < 0.03


def test_oracle_matches_neyman_pearson():
    assert abs(L.oracle_pd(9.0, 0.01) - norm.sf(norm.isf(0.01) - 3)) < 1e-12
    assert L.alpha_single(30, 10) == 30 * 10 / 3600


def test_tails_flag_laplace_not_gauss():
    rng = np.random.default_rng(4)
    g = [L.tails(rng.standard_normal(20000)) for _ in range(7)]
    la = [L.tails(rng.laplace(size=20000)) for _ in range(7)]
    assert not L.heavy_tails([k for k, _ in g], [t for _, t in g])
    assert L.heavy_tails([k for k, _ in la], [t for _, t in la])


def test_empirical_threshold_refuses_too_few_windows():
    try:
        L.empirical_threshold(np.arange(10), 0.01)
    except ValueError:
        return
    raise AssertionError


def test_negative_control_a_on_noise_only():
    """rule 40, the control missing in 0076994: on pure noise, (a) must certify 'above' in <= 5 % of windows."""
    rng = np.random.default_rng(5)
    n, alpha = 10500, 0.1
    above = [L.certify(e - n, L.energy_sd(e - n, n), alpha) == 1 for e in np.sum(rng.standard_normal((400, n)) ** 2, 1)]
    assert np.mean(above) <= 0.05 + 2 * np.sqrt(0.05 * 0.95 / 400)


def test_statistic_validity_gauss_passes_laplace_fails_ratio():
    rng = np.random.default_rng(6)
    n = 500
    Eg = np.sum(rng.standard_normal((2000, n)) ** 2, 1)
    El = np.sum(rng.laplace(0, 1 / np.sqrt(2), (2000, n)) ** 2, 1)
    assert L.statistic_validity(Eg, n, 0.1)[0]
    ok, ratio, *_ = L.statistic_validity(El, n, 0.1)
    assert not ok and ratio > 1.25            # Laplace: var(x^2) = 5 instead of 2


def test_verdict_outcomes():
    n = 80
    z = np.zeros(n, bool)
    below = -np.ones(n, int)
    none = np.zeros(n, int)
    few = z.copy(); few[:5] = True
    many = z.copy(); many[:60] = True
    half = z.copy(); half[:30] = True
    assert L.verdict(below, few, few, valid=True)[0] == "datos"
    assert L.verdict(below, few, few, valid=False)[0] == "ninguno"
    assert L.verdict(none, many, few, valid=True)[0] == "metodo"
    assert L.verdict(none, many, many, valid=True)[0] == "sin_problema"
    assert L.verdict(none, half, half, valid=True)[0] == "mixto"
    assert abs(L.wilson(16, 80)[0] - 0.127) < 0.002 and abs(L.wilson(16, 80)[1] - 0.300) < 0.002
