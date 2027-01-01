# LIMITS: how much of the Hi-net sample any detector could see (E1) and what the comparators see (E2)

Status: card written **before** any run and before any LIMITS number exists (1 January 2027). Exploratory.
Nothing here changes P1, the plan's gates or the preregistration.

## Origin and owner decision

- Owner, 27 December 2026 (relayed): "si podemos demostrar una cota de qué tanto se podría hacer, o sea, de detectar
  los sismos, incluido cuando hay tanto ruido o problemas como los que se han encontrado"; "saber hasta qué punto el
  problema es del método y hasta qué punto es de los datos".
- Owner, 1 January 2027 22:26 UTC (decision card): **"Paquete recomendado"**. That means the T1-T4 appendix (in
  review, rule 31) and E1 and E2 on the 80 Hi-net events with arm D, under the criterion below (proposal v3, reviewed
  by the independent review on 1 January 2027).
- Why: in the GCAL Hi-net reading (#93 §19.12-19.14), almost no event clears the noise threshold (candidate 2-3 %,
  ray 0 %). Whether that is the data or the method is not known.

## Data (rule 35, rule 16, rule 28)

- The 80 events of the **gcal half** of the D-3 Hi-net isolated list, the sample already read by the GCAL Hi-net
  confirmation (#93 §12, §16, §19.12). The "usable" label (66 of 80) is kept as a covariate. Results are reported on
  all 80 and, apart, on the 66.
- **The v3 half is not touched.** The sealed V6 Hi-net measures live there. No reserved window is read.
- Noise: the same-day noise pool windows of `tools/data/hinet_isolated_fetch.py` (GCAL reference (c)), only days that
  hold one of the 80 events.
- A data-use ledger row is added **before** the run.

## What is measured (per event; origin time and location known from the JMA catalogue)

- **Front end.**
  - Primary: Butterworth 4, zero phase, 2-8 Hz. This is the band of the new Hi-net windows in GCAL (§16.2).
  - Sensitivity: arm D's registered 0.5-6 Hz.
  - Both bands are declared now, and both are reported. The verdict uses the primary.
  - Three components, every station with data.
- **Window** per station: from P − 0.5 s to S + 2 s, with the JMA picks. Where a pick is missing, the 1-D model time
  is used. Masking: the loud-stretch mask of GCAL §19.8, on the noise only.
- **Whitening** (`ttmt.limits`): AR(8) Yule-Walker per channel, fitted on that day's noise windows, then unit
  variance.
- **(a) Gaussian oracle with λ̂.**
  - λ̂ = network whitened energy in the windows minus its noise expectation.
  - Pd = Φ(√λ̂ − z_α); the event counts as detected if λ̂ ≥ z_α².
  - This is not a ceiling with real noise (T4, F1).
- **(b) Realisable detector (lower bound).**
  - The same network energy, with its threshold at the empirical 1 − α quantile of the statistic.
  - That quantile comes from the same window pattern slid over that day's noise windows, with ≥ 1/α windows (else
    the event is reported as "threshold not estimable").
- **(c) Arm D** runs on the same 80 windows.
  - Configuration: P1's frozen arm-D configuration (operator, filter, lags) as it stands when its branch merges.
  - Threshold: the score at 30 false detections per hour, set on the same-day noise windows
    (`stats.operating_point`).
  - A hit follows the registered rule (`ttmt.scoring`).
- **(d) ρ² of C4t and of the best 1-D ray**, with the noise bias corrected.
  - The correction: cos²_obs ≈ ρ²·SNR/(1 + SNR), with SNR = λ̂/n per station.
  - Read with T2 as an approximate model for arm D, to split what arm D loses between the model and the search.
- **(e) Tails.**
  - Per channel: excess kurtosis and the ratio of P(|x| > 4) to its Gaussian value, on the whitened noise.
  - Heavy tails if the median over channels exceeds 1.0 (kurtosis) or 5 (ratio). Thresholds written now.
  - A QQ plot is saved for the record.
- **Level.**
  - (a) and (b): α for a single test, α₁ = 30·L/3600, with L the event's window span in seconds.
  - Sensitivity for (a) only: T4.20's per-trial α = 8.3·10⁻⁹. It cannot be estimated empirically for (b).

## Controls (rule 40), before the real reading counts

- **Positive.** A synthetic pulse with known λ is injected into real noise of the same day, on 40 windows. λ̂ must
  recover λ within 4 SE, and (b)'s rate must match the χ² approximation within 0.12.
- **Negative.** On noise-only windows not used for the threshold, the rate of (b) and (c) must fall inside the
  binomial 95 % interval of α.
- If a control fails, the run stops and the cause is found (rule 39) before anything is read.
- Unit tests of the same controls run in CI: `tests/test_limits.py`.

## Criterion (written before; proposal v3 with the review's addendum)

Wilson 95 % intervals on the 80. With n = 80, an observed 20 % has CI [12.7, 30.0] and an observed 50 % has CI
[39.3, 60.7]. `ttmt.limits.verdict` implements this rule; outcomes are checked in this order:

| Outcome | Condition |
|:--|:--|
| **Data limit** | Upper CI of (a) < 20 % (in practice ≤ 8 of 80) **and** (e) shows no heavy tails |
| **No detector tested reaches them** | Upper CI of (a) < 20 %, but heavy tails (the Gaussian ceiling does not hold, T4) |
| **Method limit** | Lower CI of (b) ≥ 50 % and arm D detects fewer on the same events (one-sided exact McNemar p < 0.05); (d) says which factor dominates |
| **No problem at this size** | Lower CI of (b) ≥ 50 % and arm D not worse than (b); this contradicts GCAL §19.13 and gets investigated |
| **Mixed** | Anything else; the decomposition is reported with its CI |

- Read with rule 36 (pass, near or fail). No outcome abandons a line automatically.
- Power (rule 30): the data-limit outcome needs ≤ 8/80 detected by (a). The probability of that is P(X ≤ 8), with
  X ~ Bin(80, p) and p the true rate:

  | True rate p | P(X ≤ 8) |
  |:--|:--|
  | 5 % | 0.98 |
  | 10 % | 0.59 |
  | 15 % | 0.13 |

  So "mixed" is the likely outcome unless the true rate is near 5 %. Declared now.

## E2: GaMMA and PyOcto on the same 80 events

- **Inputs.** The same windows, PhaseNet picks with the frozen weights, and the frozen a6 Hi-net configurations.
- **Rule 26.** First, reproduce their frozen tune numbers exactly.
  - The Hi-net configurations have no station terms: the T4.24 terms criterion failed on Hi-net (0.54-0.57 against
    0.85).
  - They are the best **registered** configurations, not necessarily the best possible ones.
- **Scoring.** Hits against the JMA catalogue with `ttmt.scoring` (rule 27).
- **False detections.** Counted per hour on the same-day noise windows and reported next to the recall
  (`stats.budget_check`, budget 30/h).
- **Comparison.** The main comparison is with arm D (c), paired, by exact McNemar.
- **Prediction** written before, as the owner's hypothesis: GaMMA and PyOcto recall < 20 %.
- **Reporting.** On the 80 and, apart, on the 66. A high recall of the associators on the 66 alone would be almost
  mechanical, because the 66 were selected by picker SNR.
- HARPA and EQNet2 join after their tuning ends.
- **Cost.** Seconds per hour of data for every method, on the same machine (E3, proposal item 9).

## Dependencies (rule 21) and order

This card, `src/ttmt/limits.py` and `tests/test_limits.py` depend only on `main`. The runner script
(`run.py`) is written after these merge:

- #93 (GCAL): the gcal-half sample, the nm/s Hi-net loader, C4t;
- the branch `p1/operador-senal`: P1's frozen arm-D configuration;
- the V-3 Python win32 extractor (#95), if #93 still needs it.

Until then no E1(c), (d) or E2 number can be produced. E1 (a), (b) and (e) could run earlier on the loader alone. They
do not, so that the 80 windows are read once, with every part present.

## Risks and pivot (rule 6)

- λ̂ may be too noisy at these SNRs. Pivot: the Ridgecrest gcal sample (n 550, already read) as the main set, and
  Hi-net as the secondary one.
- The dependence between stations (F1) makes (a) optimistic. (b) and (c) use thresholds measured on real noise, which
  keep it.
- The ceiling is that of known time and place, on these stations and components. It is not "the most that can be
  improved". A method with more stations or components can exceed it.

## Amendment 1 (1 January 2027, before any data is read): the definition of "detected" in (a) changes

**Why.** The review of 0076994 (`/mnt/project-files/supervision/revision-pr104-0076994.md`) proved a defect in (a).
λ̂ = Σx² − n has sd √(2n + 4λ), about 145 for the 7 Hi-net stations and 5 s windows. That is far above
z_α₁² ≈ 0.2-1.9. On pure noise, "λ̂ ≥ z²" fires in about 45 % of windows. "Data limit" was unreachable by construction,
and the negative control for (a) was missing (rule 40). This was my error: the unit test checked the formula and not
the estimator. It is in the learning register.

**Change (rule 14).** "Detected by (a)" no longer means "λ̂ ≥ z²". The owner approved the v3 criterion, so this change
needs his OK before the run, as does the choice among the options below. No data has been read.

**The options for estimating λ** (rule 44: all are tried, in simulation only, with one rule written now):

| Option | How λ is estimated | What its "data limit" would mean |
|:--|:--|:--|
| O1 | Raw energy with its upper CI bound (three states: above, below, indeterminate) | Data limit, with no model |
| O2 | Projection on a waveform model (C4t or ray, free amplitude per channel, p = 21): λ̂_G = Σ⟨w, g⟩² − p | Only a **model** limit: it estimates ρ²λ ≤ λ, so it can never certify that the data lack energy |
| O3 | Projection on a neighbour EGF template (p = 21) | As O2, with a model closer to the truth |
| O4 | Amplitude scaling: log λ regressed on catalogue magnitude over well-recorded events (where energy gives λ precisely), then the upper prediction bound for each small event | Data limit, conditional on the magnitude-scaling model, whose scatter is measured |

**Rule, written before the simulation** (`sim_lambda.py`, seed 20270102). Per option, with the event's λ known:
- **(i) Noise-only control:** on λ = 0, the share declared "above z²" must be ≤ 0.05.
- **(ii) Validity of a data-limit claim:** when the true λ ≥ z², the share declared "below z²" must be ≤ 0.05.
- **(iii) Power:** when the true λ ≤ z²/4, the share declared "below z²" is measured.
- An option may support "data limit" only if (i) and (ii) hold. Among the eligible options, the one with the
  highest (iii) is proposed. An option that fails (ii) can only support a statement about its model, and is labelled
  as such.
- O4 is simulated at three true scatters (σ_lnλ = 0.5, 1.0, 1.5), because its real scatter is unknown until it is
  measured. The real run measures that scatter on calibration events that are not among the 80.

**Validity rule of the Gaussian reading, replacing the tails rule as the primary rule (review §2).**
- On the noise windows, var(E)/(2n) must lie in [0.8, 1.25].
- The false-alarm rate at the χ² threshold must fall inside the binomial 95 % interval of α₁.
- Kurtosis and the 4σ ratio stay as descriptive measures, and as the rule for the 8.3·10⁻⁹ sensitivity only, with
  ≥ 10⁵ samples per channel.

**α₁ (review §4).**
- α₁ = 30·L/3600 is a lax level: 0.08 to 0.33 for L between 10 and 40 s (z² from 1.9 down to 0.2).
- The distance from α₁ to the search level 8.3·10⁻⁹ (z² ≈ 32) is the price of the search.
- The distribution of L is reported.

### Amendment 1: simulation result (`sim_lambda.py`, seed 20270102, `sim_lambda_out.txt`) and proposal

**Read with the rule as written** (criteria (i)-(iii) above):

| Option | (i) above at λ = 0 | (ii) below at λ ≥ z² | (iii) power, below at λ = z²/4 | Eligible as written |
|:--|:--|:--|:--|:--|
| O1 raw energy | 0.049 | 0.050 | 0.051 | yes |
| O2 model, p = 21 | 0.007 | 0.051 | 0.059 | **no** (by 0.001; MC SE ≈ 0.005) |
| O2b model with the true amplitude pattern, p = 1 | 0.000 | **0.308** | 0.394 | **no** |
| O3 EGF template, p = 21 | 0.005 | 0.050 | 0.051 | yes |
| O4 magnitude scaling, σ 0.5 | 0.000 | 0.048 | **0.540** | yes |
| O4, σ 1.0 | 0.000 | 0.062 | 0.220 | **no** (by 0.012; MC SE ≈ 0.011) |
| O4, σ 1.5 | 0.000 | 0.050 | 0.145 | yes |

**What this shows** (measured in simulation; the reason is also shown).
- **From the recordings alone, an event cannot be certified as below the oracle's threshold.** O1, O2 and O3 say
  "below" about 5 % of the time, whatever the true λ. That is chance.
- The reason: at α₁, z² lies between 0.2 and 1.9. Any estimate of λ has sd ≥ √2 (at least one degree of freedom),
  so its bound cannot fall below z².
- This is a version of the point of T1-T3: proving that no detector sees an event takes the same information as
  detecting it.
- A model that fixes the amplitudes (O2b) is precise but underestimates λ by ρ², so its "below" is not valid (0.31).
  A waveform model can therefore only support statements about its own model, never about the data.
- **Only an amplitude estimate from outside the recordings (O4) has power.** Its validity rests on the
  amplitude-magnitude law and on its measured scatter.
- O2 and O4 at σ 1.0 fail (ii) by less than their Monte Carlo error. They are reported as failing, as written
  (rule 15).

**Power of "data limit"** (80 % of the 80 events certified below; `power_o4.py`, seed 20270103,
`power_o4_out.txt`), for O4 with all 80 events at the same λ:

| Scatter σ_lnλ | λ = z²/4 | λ = z²/16 | λ = z²/64 |
|:--|:--|:--|:--|
| 0.5 | 0.00 | 1.00 | 1.00 |
| 1.0 | 0.00 | 0.00 | 0.48 |
| 1.5 | 0.00 | 0.00 | 0.00 |

"Data limit" can be reached only if the amplitude law is tight (σ ≈ 0.5) and the events are well below the
threshold. Otherwise the likely outcome is "mixed". This is declared now.

**Proposal (needs the owner's OK before the run, rule 14):**
1. (a) primary = **O4**, labelled "data limit conditional on the amplitude-magnitude law".
   - Its scatter is measured on calibration events that are **not** among the 80, and not in the v3 half.
   - They come from already-used Hi-net data (R1 development partition, or GCAL tune sources), with magnitude
     ≥ 1.5 so that raw energy gives λ precisely.
   - The exact list is written into this card before the 80 are read.
2. O1 is reported next to it.
3. O2 and O3 (C4t or ray, EGF) are reported only as a "model ceiling", never as a data limit.
4. The outcome "data limit" becomes: ≥ 80 % of the 80 events certified below by O4, and the Gaussian reading valid
   (`limits.statistic_validity`). Without that validity, the outcome is "no detector tested reaches them". The
   other outcomes are unchanged.
