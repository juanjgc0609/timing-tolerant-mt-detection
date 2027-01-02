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

### Amendment 1, note from the review (1 January 2027)

The eligibility of O2, O3 and O4 (σ 1.0 and 1.5) under "(ii) ≤ 0.05" is **Monte Carlo noise**. A valid 95 % bound
sits at 0.050 ± SE, so the rule without a tolerance decides it by coin toss. The tolerance is not changed here: that
would change a criterion (rule 14). The conclusion does not depend on it, because O1-O3 have no power.

## Amendment 2 (1 January 2027, before any data is read): E1' replaces E1 (needs the owner's OK)

**Why E1 could not answer the question.** To prove that the data alone are too weak, E1 had to show, event by event,
that even a perfect detector would miss it. But the noise is as large as the signal at that threshold, so that proof
comes out by chance (about 5 %), except through a magnitude law whose scatter makes it almost useless (power ≈ 0
for a scatter of 0.7-1.4, a hypothesis). E1's likely outcome was "mixed", with little information (review, addendum
1, §3).

**E1': detection curves with known truth.** It does not certify events one by one. It measures, on real noise, how
much signal each detector needs.

- **Injection** (written here; not the semisynthetic generator of `ttmt.synth`):
  - x = noise + c · template, aligned at the template's catalogue origin and added sample by sample on all 21
    channels.
  - The template is the real recorded event window, band-passed like the data. c is set so that the whitened energy
    of c · template in the event windows equals the target λ.
  - The λ of each injection is known exactly (the template is known, and the noise is whitened with that day's AR
    fit).
- **Templates.**
  - The source events of the Hi-net tune EGF set (`ss_hinet_2012_egf_v1`, already used data) with SNR_med ≥ 20 at
    the 7 stations, so that the noise carried by the template is < 5 % in amplitude once scaled down (c ≪ 1).
  - The expected number is about 7 sources; the list is written here before the run.
  - None of the 80 gcal-half events is used as a template, and none from the v3 half.
- **Noise.** The same-day noise windows of the 80 events' days (gcal half; the v3 half is not touched), with the
  loud-stretch mask of GCAL §19.8. Windows used to set a threshold are not used for injection (split by window,
  seed 20270105).
- **λ grid.**
  - Stage 1, locating: 3 dB steps from the oracle's λ₅₀ up to +45 dB, 10 injections per level.
  - Stage 2, measuring: 13 levels in 1 dB steps, centred on each method's stage-1 λ₅₀, 40 injections per level,
    spread over templates and noise windows.
  - Only stage 2 enters the estimate. Stage 1 only places the grid.
- **Methods, on the same injections.**
  - Oracle: matched filter with the exact injected template, at known time and place. Its threshold is the
    empirical 1 − α quantile of the same filter on noise-only windows, at α₁ and at the search level.
  - (b): energy at known time and place, threshold at α₁ (as in E1).
  - Arm D: P1's frozen configuration (operator, filter, lags) as it stands when its branch merges, at 30 false
    detections per hour; a hit follows the registered rule.
  - Secondary: GaMMA and PyOcto (E2 configurations) on the same injections.
- **Measured quantities.**
  - λ₅₀ per method: the λ at Pd = 0.5, from a probit fit in dB. 95 % CI by cluster bootstrap over templates
    (1000 resamples).
  - **Method gap** = 10·log₁₀(λ₅₀(arm D) / λ₅₀(oracle at α₁)) dB. It splits into:
    - **search price** = λ₅₀(oracle, search level) / λ₅₀(oracle, α₁);
    - **model and implementation** = λ₅₀(arm D) / λ₅₀(oracle, search level).
    - The same split is made for GaMMA and PyOcto.
  - **Data part, descriptive only:** the share of the 80 events whose O4-predicted λ lies below λ₅₀ of the oracle at
    α₁ (and at the search level), conditional on the magnitude law. Its scatter σ is measured on the templates and on
    the R1 development events; none of the 80 is used.
- **Controls (rule 40), before any curve counts.**
  - λ = 0: each method's false rate at its threshold must fall inside the binomial 95 % interval of its nominal
    level. For arm D, the false rate per hour is checked with `stats.budget_check` on held-out noise.
  - Largest λ of the stage-2 grid: Pd ≥ 0.95 for every method whose curve is reported.
  - Oracle on real noise against theory: the empirical curve against Φ(√λ − z_α). The difference is reported in dB.
    It is the T4 check on real noise, not a pass rule.
  - Injection: linearity of the injected amplitude (recovered c / set c within 1 % on noise-free windows).
- **Dependence on the injector (rule 24).**
  - The unvalidated semisynthetic generator (V-3, V6: not validated at SNR ≤ 5 nor in Hi-net) is **not** used.
    The injection is a plain sum of real noise and a scaled real recording.
  - What is left to validate is whether a scaled recording looks like a real small event. Three checks, written now.
  - **(R1) Spectrum.** Small events have higher corner frequencies than the M ≥ 2 templates. Check: the median
    spectral ratio in 2-8 Hz of the 80 real events against the templates, each normalised to its own band energy.
    Criterion: |ratio| ≤ 3 dB in every 1 Hz bin. If it fails, the curves are reported as valid "for events with the
    templates' spectrum" and the failing bins are named.
  - **(R2) Statistic.** The distribution of (b)'s statistic for the 80 real events against injections at each
    event's O4-predicted λ. Descriptive: a KS distance and a QQ plot. No pass rule, because the O4 prediction is
    itself uncertain.
  - **(R3) Location.** The templates cover only the source locations of the tune set. The curves are reported as
    valid for those locations, and the distance from each of the 80 events to its nearest template is given.
- **Reading (rule 36).** The gap is a measured fact with its CI, not a gate. It is read as follows:
  - the split says how much of the loss is the search (which no detector that does not know time and place can
    avoid) and how much is the model and the implementation;
  - the data part says, conditional on the magnitude law, how many of the 80 are below what even the oracle needs.
  - No outcome abandons a line or changes P1.
- **Precision (rule 30; `power_e1p.py`, seed 20270104, `power_e1p_out.txt`).** 95 % CI half-width of one method's
  λ₅₀ with 13 levels × 40 injections:

  | Templates | Spread of λ₅₀ between templates | CI half-width |
  |:--|:--|:--|
  | 7 | 0 dB | 0.25 dB |
  | 7 | 2 dB | 1.25 dB |
  | 7 | 4 dB | 2.58 dB |

   | 14 | 2 dB | 1.08 dB |
  | 7, with 80 injections per level | 2 dB | 1.30 dB |

  The precision is set by the number of templates and by how much their λ₅₀ differ, not by the number of injections.
  With about 7 templates, expect ±1-3 dB per λ₅₀. The gap combines two λ₅₀, and the oracle's one is nearly exact.
- **Cost (rule 10).**
  - Arm D: 13 × 40 = 520 injected windows per stage 2 and about 140 in stage 1, plus the noise windows for its
    threshold.
  - First, a smoke run of 3 levels × 5 injections measures the time per window. The full run is sent only with that
    time written here.
  - The oracle and (b) cost seconds. GaMMA and PyOcto cost minutes (E2).
- **Data (rules 16 and 28).** Templates: tune partition (already used). Noise: gcal-half days (already read). The
  magnitude law: templates plus the R1 development partition (spent). The v3 half, the reserved windows and the 80
  events' own waveforms are not read, except for the R1 spectral check and the R2 comparison, which read the 80 (they
  were already read by GCAL). A ledger row is added before the run.
- **Dependencies (rule 21).** As in E1: #93 (mask, loader) and P1's arm-D branch.

### Amendment 2, fixes from its review (1 January 2027, before any data is read)

- **D1, oracle at the search level.** The empirical 1 − 8.3·10⁻⁹ quantile would need more than 10⁸ noise windows,
  so it is not measured. The search-level oracle threshold is **theoretical**: z² of the Gaussian, plus, as a
  sensitivity, the tail extrapolated from the empirical noise distribution (a generalised-Pareto fit above its 0.99
  quantile). Both are labelled as such. The **search price therefore rests on a model** (Gaussian, or the
  extrapolated tail) and is reported with that label. The oracle at α₁ stays empirical.
- **D2, the templates' own noise.** A recording is t = s_t + n_t.
  - Injecting c·t adds c²‖n_t‖² that counts as "signal" in λ. The oracle knows that noise exactly, and arm D does
    not, so the gap would be inflated.
  - Fix 1: λ is corrected, λ = c²(‖W t‖² − E‖W n_t‖²), with E‖W n_t‖² measured on the template's own pre-event noise
    (60 s before P, same AR whitening, same window lengths).
  - Fix 2: the window is P − 0.5 … S + 2 s per station. Only channels where the template has SNR ≥ 5 in that
    window are used, for the oracle and for λ alike. The other channels still receive the injection, since the
    real data carry them, but add nothing to λ or to the oracle.
  - Control: a **clean template**. It is the template passed through a Wiener filter on each channel,
    G(f) = max(0, 1 − P_n(f)/P_t(f)), with P_n taken from the same 60 s of pre-event noise and P_t from the template
    window, using the same window and SNR mask. It keeps the real phase and has no free parameters (review,
    addendum 3). The oracle's λ₅₀ with the clean template and with the corrected real template must agree within
    1 dB. If they do not, the corrected-λ curves are labelled as affected by template noise, and the clean-template
    gap becomes the primary one.
  - The 60 s of pre-event noise must not contain another catalogued event. If it does, the nearest event-free
    stretch of the same length is used instead, and this is recorded.
- **Bootstrap and per-template report.** The gap is computed template by template, as λ₅₀(arm D, template j) /
  λ₅₀(oracle, template j), and its CI comes from a bootstrap over templates, paired, so each resample keeps the two
  λ₅₀ of the same template together. λ₅₀ of every method is also reported for each template. With about 7 templates
  the result is descriptive (rule 15: n given with every figure).
- **Leakage (rule 16).** The GCAL card (#93) says that C4t's per-station gains and delays, and the Hi-net filter
  (d10, n 49), were chosen on the **Hi-net tune set, whose 7 EGF sources are exactly these templates**. So:
  - All 7 tune sources are labelled **"seen by the operator"**. Arm D's curve on them is optimistic, so the gap is
    a lower bound.
  - The primary templates are events **not** seen by C4t: R1 development-partition Hi-net events (spent data), with
    template SNR ≥ 20 at ≥ 5 stations.
  - Before the run, the exact list of events behind C4t's Hi-net gains, delays and d10 filter is taken from #93's
    calibration inputs and written here. Any overlap with the primary templates is excluded.
  - If fewer than 5 unseen templates qualify, the primary set is "seen" templates, and the result says so.
- **Consequences of R2 and R3, written now.**
  - **R2:** if the real (b) statistics of the 80 events contradict O4's predictions, the "data part" is reported as
    **unreliable** and not summarised. "Contradict" means: the median of the real statistic lies outside the 10-90 %
    band of the injections at the O4-predicted λ.
  - **R3:** events more than 10 km from the nearest template are reported apart, and the curves are not applied to
    them.
  - R1 is unchanged.
- GaMMA and PyOcto stay as written (a6 registered configurations).

### Owner decision on amendment 2 (1 January 2027, 23:11 UTC, decision card)

Card: "¿Cambiamos E1 por E1' (curvas con sismos reales inyectados en ruido real)?". The owner chose **"Sí, usar E1'"**.
E1' replaces E1. Amendment 1 (O1-O4) stays as the record of why. The data part (O4) is descriptive. E2 is unchanged.
Nothing runs before #93 and P1's arm-D branch are merged (rule 21) and the smoke run's time per window is written
here.

## Runners (2 January 2027, written before any real data is read): `run_e1p.py` and `run_e2.py`

Both runners read only already-read Hi-net windows (the gcal half and their same-day noise). Nothing runs on real data until the independent review approves them and the laptop has a free slot. Their real-data modes need the P1 operator (#109, now in main). The differences from the card text, declared here:

- **Arm D on Hi-net.** P1 amendment 2 (owner, 2 January 2027) keeps C4t on Ridgecrest only, because Hi-net has no C4t calibration file. So arm D on Hi-net runs in P1's Hi-net cells: the straight operator is primary and the 1-D ray operator is secondary. The 0.25 s Hi-net lag was measured on the R1 record (2012-09-02), which is the same record the templates come from. This is reported as a limitation, not as leakage into the operator, since neither straight nor ray is fitted to it. Arm D's Hi-net curves are labelled optimistic for arm D.
- **Arm D on a slice.** M0 runs on [origin − 12 s, origin + 45 s] and not on the whole 150 s window, to keep the cost down. Only detections with origin in [6, 18) s of the slice are kept (`restrict_scan`), so the scanned span is exactly the 12 s that the false-rate hours count. The review of e8d0eb0 found that the first version kept origins in [0, 24) s while it counted 12 s, which doubled the false rate. The noise windows are cut into slices of the same length, and the 30 per hour operating point is set on those slices (`stats.operating_point`).
- **An empty noise set.** If arm D (or a comparator) gives no score at all on the threshold noise, the runner stops. It accepts a threshold of −∞ (any detection counts) only with `--accept-empty-noise`, after an audit of why there was no score, and the report says so. The fake runs use the flag because the synthetic picker gives no picks on noise, so they test the plumbing only. The operating point is tested with known scores in `tests/test_limits_runners.py` (positive and negative control).
- **Stage 2.** Stage 2 runs arm D only on its own ±6 dB grid around its stage-1 λ₅₀.
- **Cost, measured.** One arm D run takes about 36 s on cloud CPU (fake run: 22 runs in 818 s). The planned stage 1 plus stage 2 is about 1,400 arm D runs: about 14 h in the cloud, less on the laptop. The oracle and the energy detector are negligible in comparison. E2 is 2 × 80 event windows plus the noise windows per comparator.
- **E2, rule 26.** `run_e2.py reproduce --out OUT.json` must reproduce each frozen a6 objective within 1e-6 on the registered tuning partition, with the same control as `ST-RETUNE/tow2_retune.py`. Only then does it write `OUT.<method>.reproduced.json` with the figure, the difference and the commit. `real` checks that content (difference within 1e-6, same commit) and refuses to run otherwise. Hi-net is run without station terms, as registered.
- **Fake runs (cloud, no real data; repeated after the review fixes, same result, 22 arm D runs in 609 s).** `run_e1p.py fake`: "FAKE END-TO-END OK" (3 templates, 1 seen; oracle hit rate 0.2/0.4/0.8 at 0/3/6 dB; clean versus corrected λ within 20 %). `run_e2.py fake` (with a stub associator): "FAKE E2 PLUMBING OK" (3/3 hits, 0 false).
