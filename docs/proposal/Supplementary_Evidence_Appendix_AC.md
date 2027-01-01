# Appendix AC. Detection limits: a ceiling with known signal, its decomposition, pick-based methods, and when the ceiling fails

**Status: result in review (rule 31).** Each result below is checked numerically
(`experiments/exploratory/LIMITS/check_ac.py`, seed 20270101, output `check_ac_out.txt`). None of them has had an
independent review or the director's review yet. **None is new as mathematics.** T1 is the Neyman-Pearson lemma for a
Gaussian shift. T2 is the standard mismatch and Bonferroni computation. T3 is the data-processing property of tests.
T4 is the Fisher-information argument behind Huber's robust testing. They are written here so that the LIMITS
measurement (`experiments/exploratory/LIMITS/card.md`) rests on exact statements with their assumptions. The
possible contribution is the measurement, not these results. Novelty check: `/mnt/project-files/cotas-deteccion/`,
§6 (hypothesis, moderate support; January literature watch to close).

Owner's choice of 1 January 2027 ("Paquete recomendado"), from his question of 27 December 2026: "saber hasta qué
punto el problema es del método y hasta qué punto es de los datos".

## Notation

- $\mathbf x\in\mathbb R^n$ are the data of one event, all stations, components and samples in its windows.
- Noise $\mathbf n\sim\mathcal N(0,\Sigma)$ with $\Sigma$ known and positive definite. $W=\Sigma^{-1/2}$ whitens it.
- Signal $\mathbf s$. Whitened signal energy $\lambda=\lVert W\mathbf s\rVert^2=\mathbf s^\top\Sigma^{-1}\mathbf s$, with $d=\sqrt\lambda$.
- $z_\alpha=\Phi^{-1}(1-\alpha)$.
- A test is any measurable $\varphi(\mathbf x)\in[0,1]$. Its level is $E_0\varphi$ and its power is $E_1\varphi$.

## AC.1 T1: the ceiling with a known signal

**Assumptions.** The hypotheses are simple: $H_0:\mathbf x=\mathbf n$ and $H_1:\mathbf x=\mathbf s+\mathbf n$, with $\mathbf s$
known (waveform, origin time and location). $\Sigma$ is known, including the dependence between stations.

**Theorem AC.1.** Every test of level $\alpha$ has power at most $P_d^\ast(\lambda,\alpha)=\Phi(\sqrt\lambda-z_\alpha)$. The whitened
matched filter $T=\langle W\mathbf x,W\mathbf s\rangle/\sqrt\lambda$, which rejects when $T>z_\alpha$, attains it.

*Proof.* The likelihood ratio is $\exp(\mathbf s^\top\Sigma^{-1}\mathbf x-\lambda/2)$, increasing in $T$. By the Neyman-Pearson lemma
the most powerful level-$\alpha$ test rejects for large $T$. $T\sim\mathcal N(0,1)$ under $H_0$ and $\mathcal N(\sqrt\lambda,1)$ under $H_1$, so
its threshold is $z_\alpha$ and its power is $\Phi(\sqrt\lambda-z_\alpha)$. $\square$

**Remarks.**

- The bound $P_d\le\alpha+\mathrm{TV}(P_0,P_1)$, whether with the exact TV $2\Phi(d/2)-1$ or with Pinsker's $d/2$, holds but
  is almost empty at small $\alpha$. At $d=3$ and $\alpha=8.3\cdot10^{-9}$ (T4.20's per-trial level), T1 gives 0.0041, the TV
  bound gives 0.866 and Pinsker gives 1 (`check_ac_out.txt`).
- The subspace version (a $\chi^2_p$ statistic, as in `ttmt.detectability`) is a different test. It is the GLRT with
  the source **unknown** inside a $p$-dimensional subspace. Its power is below $P_d^\ast$ for every $p>1$, so it is not
  the ceiling with a known signal.
- If $\Sigma$ is estimated, or the dependence between stations is left out of it (gap F1 of the formulation audit),
  T1 no longer holds exactly.

## AC.2 T2: decomposition into data, model and search

**Assumptions.**

- The detector uses a template $\mathbf g$ (whitened, $\lVert\mathbf g\rVert=1$) and the linear statistic $\langle W\mathbf x,\mathbf g\rangle$.
- It scans $N$ trials (origin times and locations). Its threshold $\eta_N$ keeps the false alarms of the maximum at
  or below $\alpha$, for example $\eta_N=z_{\alpha/N}$ by Bonferroni.
- The event is at one of the trials.
- $\rho=\langle W\mathbf s,\mathbf g\rangle/\sqrt\lambda$.

**Proposition AC.2.** The probability that the event's own trial exceeds the threshold is $\Phi(\rho\sqrt\lambda-\eta_N)$. The
power of the scan is at least that. So, relative to the ceiling $\Phi(\sqrt\lambda-z_\alpha)$, the loss splits into:

- **data:** $\sqrt\lambda$ against $z_\alpha$, which no method can change;
- **model:** $(1-\rho)\sqrt\lambda$;
- **search:** $\eta_N-z_\alpha$, with $\eta_N\le z_\alpha+\sqrt{2\log N}+o(1)$ by the union bound.

*Proof.* At the event's trial, $\langle W\mathbf x,\mathbf g\rangle\sim\mathcal N(\rho\sqrt\lambda,1)$. The power of the maximum is at least the
probability of this one statistic. The bound on $\eta_N$ follows from the Gaussian tail $\Phi^{-1}(1-\alpha/N)$. $\square$

**Checks** (`check_ac_out.txt`).

- Mismatch: with $\rho=0.825$, MC 0.5594 against theory 0.5588.
- Search: for $N=1,10,100,1000$ the maximum's false-alarm rate stays at or below 0.01. The power at $d=3$ falls
  from 0.75 to 0.46, 0.24 and 0.10.

**Scope.** Arm D is not this statistic. Arm D takes the maximum of a moment-tensor subspace score with M6 refits, so
for arm D AC.2 is an **approximate model** and is called so. The quantity $\rho^2$ is the noise-free counterpart of
`f_emp`. Under white noise, $E\cos^2_{\rm obs}\approx\rho^2\cdot\mathrm{SNR}/(1+\mathrm{SNR})$, so `f_emp` is biased low at low SNR.

## AC.3 T3: methods that use picks

**Assumptions.** These are the same simple hypotheses as T1. The method's decision is any function of picks, and the
picks are any (possibly random) function of $\mathbf x$, whatever the picker's training.

**Corollary AC.3.** Such a method is a test on $\mathbf x$. At level $\alpha$ its power is at most $\Phi(\sqrt\lambda-z_\alpha)$.

*Proof.* The composition is a randomised test $\varphi(\mathbf x)=E[\psi(\text{picks})\mid\mathbf x]$ with the same level and
power. Apply Theorem AC.1. $\square$

**Scope.** The ceiling is the one with time and place known, so the gap of an associator also contains its own search
price. The bound is valid but is not a like-for-like comparison between methods.

**Check.** A pick-count test on 7 stations (a pick when a station's own filter exceeds 1.0, 1.5 or 2.0; decide on
the count) gives power 0.32, 0.48 and 0.14 against the ceiling of 0.75, at the same $\alpha$.

## AC.4 T4: with non-Gaussian noise the Gaussian ceiling is not a ceiling

**Assumptions.** The noise is i.i.d. with a known density $f$ of variance $\sigma^2$, not Gaussian. The signal is known.

**Proposition AC.4.** The Gaussian value $\Phi(\sqrt\lambda-z_\alpha)$, with $\lambda$ computed from $\sigma^2$, is not an upper bound
on the power of the optimal test.

- For weak signals the optimal test behaves like a Gaussian shift with $\lambda_f=\lambda\,\sigma^2 I(f)$, where $I(f)$ is the
  Fisher information for location.
- Among densities of variance $\sigma^2$, $\sigma^2 I(f)\ge1$, with equality only for the Gaussian (Cramér-Rao). So every
  non-Gaussian $f$ allows more power.

*Check.* For Laplace noise ($\sigma^2 I=2$) at $d=3$ and $\alpha=0.01$, the LR-optimal test reaches 0.958, the
Fisher-information prediction is 0.972 and the Gaussian "ceiling" is 0.750.

**Consequence for real data.**

- A ceiling computed with a Gaussian model does not bound what a method could do on real, heavy-tailed or
  non-stationary noise.
- For that reason the LIMITS card uses a realisable detector with empirical thresholds as a **lower** bound. It
  concludes "data limit" only when, in addition, the whitened noise shows no heavy tails.
- Huber's minimax theory gives the other direction: a **guarantee** under the least favourable noise of a
  contamination class, not a ceiling.

## AC.5 Two upper bounds used elsewhere

**Search price.** $\eta_N\le z_\alpha+\sqrt{2\log N}+o(1)$ (union bound). A matching lower bound, meaning that no method can
avoid this price, holds only in minimax settings with nearly orthogonal alternatives (Arias-Castro, Candès and Durand,
2011). It is not claimed here.

**Selection among K variants.** For losses in $[0,1]$ and $n$ i.i.d. events, Hoeffding's inequality with a union bound
gives $\max_k|\hat R_k-R_k|\le\sqrt{\log(2K/\delta)/(2n)}$ with probability at least $1-\delta$. Events that share noise
days are not i.i.d., so the bound is **optimistic** here. It is used only as a counting aid next to rule 28.

## References

- Neyman, J. and Pearson, E. S. (1933). On the problem of the most efficient tests of statistical hypotheses.
  *Phil. Trans. R. Soc. A* 231.
- Kay, S. M. (1998). *Fundamentals of Statistical Signal Processing, Vol. II: Detection Theory*. Prentice Hall.
- Scharf, L. L. and Friedlander, B. (1994). Matched subspace detectors. *IEEE Trans. Signal Process.* 42(8).
- Harris, D. B. (2006). Subspace detectors: theory. Lawrence Livermore National Laboratory technical report.
- Huber, P. J. (1965). A robust version of the probability ratio test. *Ann. Math. Statist.* 36(6).
- Arias-Castro, E., Candès, E. J. and Durand, A. (2011). Detection of an anomalous cluster in a network.
  *Ann. Statist.* 39(1).
