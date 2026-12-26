# Experiment card: M6-SPLIT-EST2. The splitting estimator with 10 isolated events, after the search fix

Stage: S1, declared 6 December 2026 before any run on its seeds. The owner chose "Declarar de nuevo con 10 eventos"
on the supervision card (6 December 2026, 16:05 UTC). Simulation only, in the cloud. No record of the M6-SPLIT line
changes.

**The three 1-event checks of M6-SPLIT-EST part 3 failed (positive 0.571, negative 0.100, recovery 0.323) and stay
recorded as failed.** This card does not change them, nor re-read them. It declares new checks in the 10-event
setting, which is the setting of arm iii.

## Step 1. The search fix and its criterion (`PART=step1`)
**Defect.** In M6-SPLIT-EST part 3, with 10 events, 93 of 100 events ended with a final RSS above the RSS of the fit
started at the truth (median +962.8). Exploration on seeds 992-995 (outside every declared seed; a hypothesis, not a
result) found the cause: gross onset misreads of P or S (more than 0.25 s, up to about 1.5 s) in about 2.5 % of
station-windows. The 2-sample time bound cannot leave them, and each one adds a large RSS.

**Fix** (`m6split.estimate_iso_split`, used by `adcg_loop(joint_ts=True)`; default off, so every earlier run
reproduces):
1. The joint search of splitting and S times (JOINT_TS), with the S-time span widened by 8 samples (TS_WIDE).
2. `reacquire_times`: with that splitting, every block time is searched over anchor +- 24 samples (coarse grid of
   0.5 sample, then a bounded search), and re-anchored with the usual 2-sample bound.
3. The joint estimate again.

Unit test: `tests/test_m6split.py::test_reacquire_repairs_a_gross_onset_misread_noise_free`.
- Setup: 4 noise-free windows; the P onset of window 0 at station 3 is misread by +16 samples.
- With the fix, the final RSS is below a tenth of the RSS of the estimate alone (`joint_refit`). Without the
  re-acquisition it is not: the test fails without the fix.
- Review of 3eea917: the coarse grid ran for any bound above 2 samples, so blocks without a read (bound 4) changed
  in runs with the fix off. It now runs only inside `reacquire_times` (flag `COARSE_T`), tested by
  `test_coarse_time_grid_only_inside_reacquire`; `adcg_loop` with defaults gives block times identical to 3cc591c
  (checked on the test scene, 2 atoms, isolated window, bound_unread 4).

**Criterion, fixed before running (supervisor):** on the diagnostic seeds of part 3 (recovery 20261191, splitting
20261194; 100 repetitions of 10 events), the final RSS is above the truth-start RSS (relative tolerance 1e-6) in at
most 5 of 100 events. Recovery on these seeds is reported, descriptive only (the seeds are spent).
- Instrument check first (rule 40): the noise-free truth-start relative RSS must be ~0, as in M6-SPLIT-EST.
- Negative reference: without the fix, 93/100 on the same seeds (part 3, recorded).
- **If step 1 fails, nothing below runs.** The result goes to the supervisor.

## Step 2. M6-SPLIT-EST2 checks, new seeds (`PART=rec`, `pos`, `neg`)
All with the fix, 10 isolated events per station sharing the station splitting, mismatched pulses, "near" stratum,
100 repetitions (800 stations) each. Pass marks are the same as before; none is changed after seeing data (rule 14).
1. **Recovery** (seeds 20261201 / 20261204; SNR 12, delta ~ U[0.02, 0.2] s, phi ~ U[0, pi)): delta within
   0.02 s and phi within 15 degrees at >= 0.80 of stations. The RSS check is reported, descriptive.
2. **Positive control** (seed 20261202; SNR 100, delta ~ U[0.1, 0.2] s): the same recovery at >= 0.95.
3. **Negative control** (seed 20261203; SNR 12, no splitting): estimated delta <= 0.02 s at >= 0.90 of stations.
- **Descriptive only:** recovery by stratum of the mean over the 10 events of |sin 2(psi - phi)|, psi the fitted S
  polarisation angle in the ray frame (strata [0, 0.4), [0.4, 0.7), [0.7, 1]). It tests the hypothesis that the
  1-event failures came from polarisations near the axes. Fitted, not true, tensors are used.

## Decision, fixed before running
- Arm iii runs once **only if all four pass** (step 1, recovery, positive, negative), declared in its own card with
  `joint_ts=True` and the usual thresholds (validity 12/200, AUC 0.90, recall zones), as a new attempt in the ledger.
- The results go to the supervisor before arm iii runs.
- If any fails, arm iii does not run; the next step is the owner's.

## Runs
`PART=<part> python experiments/exploratory/M6-SPLIT-EST2/run.py > <part>_out.txt`, each once, each under 2 h
(about 15-20 min on 4 cores). Step 1 first.

Rules: 14, 16 (new seeds after a fix), 21 (review before running), 28 (all attempts kept), 39 (known truth),
40 (instrument check, positive and negative controls), 43.

## Result of step 1 (run once at 4a496b9, reviewed as fit to run, 6 December 2026; `step1_out.txt` unchanged)
- Instrument: noise-free truth-start relative RSS 1.0e-11, ok.
- **Search criterion: final RSS above the truth start in 17 of 100 events (pass mark 5). FAILS.** Without the fix,
  93 of 100 on the same seeds; the median (final - truth start) moves from +962.8 to -219.6.
- Descriptive (seeds spent): recovery 771/800 = 0.964; median delta error 0.005 s, median phi error 1.7 degrees.
  By stratum of mean |sin 2(psi - phi)|: [0, 0.4) 7 stations, 0.571; [0.4, 0.7) 597, 0.960; [0.7, 1] 196, 0.990.
- **Decision, as declared: step 2 (recovery, positive and negative controls) and arm iii do not run.** The result
  goes to the supervisor; the next step is the owner's.
- Reading (hypothesis, not tested): the fix removes most of the search failures, but a remainder stays in 17 % of
  events. With 10 events the splitting is still recovered at 0.964 on these seeds; the RSS gap may come from block
  times or tensors, not from the splitting. Not diagnosed here.
- Rules: 14, 16, 21 (reviewed before running), 28 (attempt kept), 39, 40 (instrument check), 43.
