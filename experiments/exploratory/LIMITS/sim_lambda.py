"""LIMITS amendment 1: options O1-O4 for estimating lambda, compared in simulation with the rule written in the card
before this script ran. Seed 20270102. Output: sim_lambda_out.txt. numpy + scipy only.

Setting (Hi-net-like): 7 stations x 3 components = 21 channels, 5 s windows at 100 Hz (m = 500, n = 10 500), noise
already whitened (i.i.d. N(0, 1)); alpha_1 = 0.10 (L ~ 12 s), z^2 = 1.642. True signal per channel: amplitude a_c
(lognormal across channels) times a 5 Hz Ricker at the true time; scaled so that sum ||s_c||^2 = lambda.

Declarations per option, one-sided 95 % bounds:
  O1  raw energy: lam = sum x^2 - n, sd sqrt(2n + 4 lam+). "above" if lam - 1.645 sd > z^2, "below" if lam + 1.645 sd
      < z^2, else indeterminate.
  O2  waveform-model projection, template = Ricker at 4 Hz with a per-channel time error N(0, 0.03 s), free amplitude
      per channel (p = 21): lam_G = sum <w_c, g_c>^2 - p, sd sqrt(2p + 4 lam_G+). Same three states.
  O2b as O2 with a single network template whose channel weights are the TRUE amplitude pattern (p = 1): the best
      case of a model that predicts relative amplitudes.
  O3  neighbour-EGF template: 5 Hz +- 3 % and time error N(0, 0.01 s), p = 21.
  O4  magnitude scaling: ln lam = c + b M + eps, eps ~ N(0, sigma^2). Calibrated on 30 events with M in [1.5, 3]
      (lam from raw energy; there lam >> sqrt(2n)), prediction upper bound for the test event from the regression
      (t quantile, prediction sd). "below" if the upper bound < z^2, "above" if the lower bound > z^2.
Rule (card, amendment 1): (i) P(above | lam = 0) <= 0.05; (ii) P(below | lam >= z^2) <= 0.05; (iii) power =
P(below | lam <= z^2 / 4). Eligible for "data limit" only with (i) and (ii).
"""
import numpy as np
from scipy.stats import norm, t as student_t

rng = np.random.default_rng(20270102)
FS, M_SAMP, NCH = 100.0, 500, 21
N = NCH * M_SAMP
Z2 = norm.isf(0.10) ** 2
Q = 1.645
R = 2000                                    # replicas per lambda value


def ricker(f, t0, t):
    a = (np.pi * f * (t - t0)) ** 2
    return (1 - 2 * a) * np.exp(-a)


T = np.arange(M_SAMP) / FS


def unit(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.where(n > 0, n, 1)


def signal(lam):
    amp = np.exp(rng.normal(0, 0.7, NCH))
    s = amp[:, None] * ricker(5.0, 1.0, T)[None]
    return s * np.sqrt(lam / np.sum(s ** 2)) if lam > 0 else 0 * s, amp


def states(est, sd):
    above = est - Q * sd > Z2
    below = est + Q * sd < Z2
    return above, below


def one(lam, opt):
    s, amp = signal(lam if lam > 0 else 1.0)
    if lam == 0:
        s = 0 * s
    x = s + rng.standard_normal((NCH, M_SAMP))
    if opt == "O1":
        e = np.sum(x ** 2) - N
        return states(e, np.sqrt(2 * N + 4 * max(e, 0)))
    if opt in ("O2", "O3"):
        f, dt = (4.0, 0.03) if opt == "O2" else (5.0 * (1 + rng.normal(0, 0.03)), 0.01)
        g = unit(np.array([ricker(f, 1.0 + rng.normal(0, dt), T) for _ in range(NCH)]))
        e = np.sum(np.sum(x * g, 1) ** 2) - NCH
        return states(e, np.sqrt(2 * NCH + 4 * max(e, 0)))
    if opt == "O2b":
        g = amp[:, None] * ricker(4.0, 1.0 + rng.normal(0, 0.03), T)[None]
        g = g / np.linalg.norm(g)
        e = np.sum(x * g) ** 2 - 1
        return states(e, np.sqrt(2 + 4 * max(e, 0)))
    raise ValueError(opt)


def o4_calibration(sigma, b=np.log(10) * 1.5 * 2 / 1.5):
    """returns a predictor M -> (ln-lam prediction, prediction sd, dof). True law: ln lam = c + b M + eps, with lam = 1
    at M = 0 (so the 80 small events, M in [-1, 0.5], straddle z^2). b: amplitude ~ 10^M in the band."""
    Mc = rng.uniform(1.5, 3.0, 30)
    lam_true = np.exp(b * Mc + rng.normal(0, sigma, 30))
    lam_hat = np.array([np.sum((np.sqrt(l / N) + rng.standard_normal(N)) ** 2) - N for l in lam_true])
    y = np.log(np.maximum(lam_hat, 1e-3))
    X = np.c_[np.ones(30), Mc]
    beta, res, *_ = np.linalg.lstsq(X, y, rcond=None)
    s2 = float(np.sum((y - X @ beta) ** 2) / 28)
    XtXi = np.linalg.inv(X.T @ X)

    def pred(M):
        x0 = np.array([1.0, M])
        return float(x0 @ beta), float(np.sqrt(s2 * (1 + x0 @ XtXi @ x0)))
    return pred, b


def o4(lam, sigma):
    pred, b = o4_calibration(sigma)
    # the event's magnitude implied by its true lambda, through the true law with its own scatter
    M = (np.log(max(lam, 1e-6)) - rng.normal(0, sigma)) / b
    mu, sd = pred(M)
    tq = student_t.isf(0.05, 28)
    above = np.exp(mu - tq * sd) > Z2
    below = np.exp(mu + tq * sd) < Z2
    return above, below


def rates(opt, sigma=None):
    out = {}
    for name, lam in (("lam0", 0.0), ("lamZ", Z2), ("lam4Z", 4 * Z2), ("lamQ", Z2 / 4)):
        if opt == "O4" and lam == 0:
            lam = 1e-6          # magnitude scaling has no lambda = 0 event; the smallest event stands in
        rr = [one(lam, opt) if opt != "O4" else o4(lam, sigma) for _ in range(R if opt != "O4" else 400)]
        out[name] = (np.mean([a for a, _ in rr]), np.mean([b for _, b in rr]))
    return out


if __name__ == "__main__":
    lines = [f"n {N}, z^2 {Z2:.3f}, replicas {R} (O4: 400, each with its own 30-event calibration)"]
    for opt, sig in (("O1", None), ("O2", None), ("O2b", None), ("O3", None), ("O4", 0.5), ("O4", 1.0), ("O4", 1.5)):
        r = rates(opt, sig)
        i_ = r["lam0"][0]
        ii = max(r["lamZ"][1], r["lam4Z"][1])
        iii = r["lamQ"][1]
        ok = i_ <= 0.05 and ii <= 0.05
        tag = opt + (f" sigma {sig}" if sig else "")
        lines.append(f"{tag:14s} (i) above|lam=0 {i_:.3f}  (ii) below|lam>=z2 {ii:.3f}  (iii) below|lam=z2/4 {iii:.3f}"
                     f"  eligible {ok}   [above|lam=4z2 {r['lam4Z'][0]:.3f}]")
    print("\n".join(lines))
