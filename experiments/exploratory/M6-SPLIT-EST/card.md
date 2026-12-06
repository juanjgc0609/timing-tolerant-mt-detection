# Experiment card: M6-SPLIT-EST. Known-truth diagnosis of the S-splitting estimator

Stage: S1, declared 6 December 2026 before any run on its seeds. The owner chose "Diagnosticar el estimador" on
the supervision card (6 December 2026, 15:30 UTC). M6-SPLIT-AUDIT part 1 showed that the estimator recovers a known
splitting at 0.209 of stations (pass mark 0.80), and worse with 10 events. Simulation only, in the cloud. No record
of the M6-SPLIT line changes.

## Part 1. Diagnosis on the 100 events of M6-SPLIT-AUDIT part 1 (`PART=diag`)
Same events, seeds and settings as that part (mismatched pulses, SNR 12, exact slow-S delay, delta ~ U[0.02, 0.2]
s), with 1 event and with the 10 isolated events. The estimate is made exactly as there (one atom by
`m6.adcg_loop`, then `m6split.joint_refit` in station mode).

What is measured:
- **Cost at the truth against cost at the estimate.** The cost the estimator minimises is the total RSS of the
  windows over tensors, block times and splitting jointly. "Cost at the truth" is that RSS with the fit started at
  the truth (block times at the true arrivals, splitting held at the true values) and tensors and times refitted to
  convergence (`converge_iso`). "Cost at the estimate" is the RSS after the estimator.
- **The profile at the truth-start state (used for the reading; review of 87d9a84).** The same per-station cost,
  evaluated with the windows' tensors and times from the fit started at the truth, on the same grid. Its minimum is
  compared with the truth.
- **The profile at the estimator's final state** of the per-station cost that `estimate_split` minimises (`_iso_cost` with the windows' tensors and
  times at the estimator's final state), on a 48 x 41 grid (3.75 degrees, 0.005 s). Its minimum is compared with the
  truth and with the estimate. This is descriptive: the per-station cost is conditional on times that have already
  moved.
- **The S block time minus the true S arrival** at the estimate, and how it relates to the error in delta.

Reading, fixed before the run (the supervisor's three cases), made on the 1-event line. The 10-event line is
reported the same way.
- **SEARCH:** the cost at the truth is lower than at the estimate in more than 10 % of events. The search (grid,
  start or step, including the alternation between times and splitting) misses the optimum. This is a defect and
  is fixed.
- **COST FUNCTION:** otherwise, if the profile minimum at the truth-start state is off the truth (0.02 s, 15 degrees) at more than 20 % of
  stations, the problem is in the cost (how it combines windows, weighting). This is a defect and is fixed.
- **IDENTIFIABILITY:** otherwise, the minimum is at the truth and the search finds it, and the estimator still fails.
  This is recorded as a limit and nothing more is run.

Checks on the instrument (rule 40), made before the reading; the run stops if either fails:
- The estimator here must reproduce M6-SPLIT-AUDIT part 1: 167 of 800 stations with 1 event, and 98 (numpy 1.26.4)
  or 99 (numpy 2.5.3) of 800 with 10 events.
- On noise-free data from 5 sources on grid nodes (matched pulse, seed 20261183), the fit started at the truth must
  give a relative RSS below 1e-6. Smoke test: 1.0e-11.
- Reported: how many truth-start block times end at the 2-sample bound.

## Part 2. Controls of the estimator (rule 40; `PART=ctrl`, new seeds)
- **Positive:** 100 single events, SNR 100, delta ~ U[0.1, 0.2] s, mismatched pulses (seed 20261181). Pass: delta
  error <= 0.02 s and phi error <= 15 degrees at >= 95 % of the 800 stations.
  Meaning: before a fix, the positive control tells whether the estimator fails even when the signal is clear, which
  would make it a defect and not a noise limit. After a fix, it must pass for the fix to count.
- **Negative:** 100 single events without splitting, SNR 12 (seed 20261182). Pass: estimated delta <= 0.02 s at
  >= 90 % of the stations.

## Part 3. If a fix is made
- A unit test that fails without the fix and passes with it.
- M6-SPLIT-AUDIT part 1 is repeated with the fix and its criterion (>= 0.80, mismatched, one event), on NEW seeds
  (rule 16, review of 87d9a84): recovery 20261191, splitting 20261194, 100 events. The seeds 20261161 and 20261164
  inform the diagnosis and the fix, so they do not count for the criterion. The controls of
  part 2 are repeated too.
- Only if part 1 passes, arm iii of M6-SPLIT2c is run once with the same thresholds (12 of 200; AUC 0.90; recall
  zones on exact counts against arm i) and new seeds, declared in its own card before it runs. It is recorded as a
  new attempt in the ledger.

## Exploration before declaring (outside every declared seed; hypothesis, not a result)
On seeds 996 and 5, recovery stays at about 0.3 even at SNR 1000 with matched pulses. With noise-free data on a grid
node, the S block time moves by about the delay towards the slow arrival, and the estimated delay shrinks. This
points to the search: an alternation between times and splitting that stops at a local optimum. The declared run
tests it.

## Cost
Smoke test on seed 999 only (1 event 1 s, 10 events 9 s per event). Each job is under 2 h.

## Result (run once at d3ea78d, 6 December 2026, numpy 2.5.3; `diag_out.txt` and `ctrl_out.txt` are unchanged)
- **Instrument.** Both checks pass. The noise-free truth-start fit gives a relative RSS of 1.0e-11. The recovery
  reproduces M6-SPLIT-AUDIT part 1: 167 of 800 with 1 event, 99 of 800 with 10 events.
- **Reading: SEARCH** (a defect, to be fixed), on the 1-event line and on the 10-event line.
  - With 1 event, the fit started at the truth has the lower total RSS in 72 of 100 events (median -58.2).
  - With 10 events it has the lower total RSS in 100 of 100 (median -4019).
  - The search therefore misses an optimum that exists.
- **The cost function is not the problem.** The profile minimum at the truth-start state falls at the truth at 0.695
  of stations with 1 event and at 1.000 with 10 events. More data makes the cost sharper. At the estimator's final
  state the profile is off the truth (0.224 and 0.244), because the block times have already moved: the S block time
  sits +0.023 s (median) from the true S arrival.
- Truth-start block times at the 2-sample bound: 40 of 1600 with 1 event, 485 of 16000 with 10 events.
- **Controls: both FAIL**, as a search defect predicts.
  - Positive control (SNR 100, delta >= 0.1 s): 0.302 of stations recovered, against the pass mark of 0.95.
  - Negative control (no splitting): 0.234 of stations with delta <= 0.02 s, against the pass mark of 0.90. The
    median estimated delta is 0.040 s.
- Next, by the card's part 3:
  - a fix of the search: splitting and S block times searched jointly, not in alternation;
  - a unit test that fails without the fix;
  - the controls repeated;
  - M6-SPLIT-AUDIT part 1 repeated on the new seeds 20261191 and 20261194 (>= 0.80);
  - only then, one run of arm iii.
- Rules: 39 (known truth), 40 (instrument checks plus positive and negative controls), 16 (new seeds for the
  post-fix check), 14 (no threshold changed).

## Part 3, declared 6 December 2026 before any run of the fix (`PART=fix`)
Approved by the supervision thread with three conditions: declare before running; all three checks pass, or arm
iii does not run; send the three results before arm iii.

**The fix.** It is `m6split.JOINT_TS` (default off, so every earlier run reproduces). In station mode,
`estimate_split` searches the splitting and the S block times jointly. For every (phi, delta) on the grid of
`_grid_split`, and in its bounded refinements, every S block time at that station is searched over 25 candidates
from anchor - bound - delta_max to anchor + bound, plus its current value. The best time is kept with the
splitting. The anchor moves to it when the time falls outside the bound, so later time refits stay around it.

Why. The diagnosis showed that the alternation leaves the S time at the unsplit optimum, between the fast and slow
arrivals, and the delay is then estimated from there.

Unit test: `tests/test_m6split.py::test_joint_time_search_recovers_a_known_splitting_noise_free`.
- Setup: 4 noise-free events with the same splitting and different tensors.
- With the fix: delta within 0.02 s at >= 7 of 8 stations, which passes.
- Without the fix: fewer than 7 stations, so the alternation fails the same check.

Checks, all with the fix (thresholds as declared above):
1. Positive control (seed 20261181, as in part 2): >= 0.95.
2. Negative control (seed 20261182): >= 0.90.
3. Recovery, M6-SPLIT-AUDIT part 1 criterion, on NEW seeds (recovery 20261191, splitting 20261194), 100 single
   events, mismatched pulses, SNR 12: >= 0.80.
- **If any of the three fails, arm iii does not run.** The results go to the supervisor and the owner first.
- Descriptive, not a criterion:
  - the same recovery with 10 events per station (the arm iii setting);
  - the supervisor's check that the final RSS is not larger than the RSS of the fit started at the truth, counted
    over events.

Exploration before declaring (seeds 993-995, outside every declared seed; a hypothesis, not a result), about 6
events each:
- with 10 events per station the fix recovers about 0.97, against 0.125 without it;
- with 1 event, SNR 100, it recovers about 0.56-0.69. With one event, a station whose S polarisation lies near
  either axis has no information on the splitting (a known null of splitting estimates). So checks 1 and 3 may fail
  for that reason, not for a defect. The declared reading does not change for it.

## Result of part 3 (run once at f665dde, reviewed as fit to run, 6 December 2026; `fix_out.txt` unchanged)
1. Positive control with the fix: 0.571 (pass mark 0.95). **FAILS** (0.302 before the fix).
2. Negative control with the fix: 0.100 (pass mark 0.90). **FAILS**, and worse than before the fix (0.234).
3. Recovery with the fix, 1 event, new seeds: 258/800 = 0.323 (pass mark 0.80). **FAILS** (0.209 before the fix,
   on the old seeds).
- **Decision, as declared: arm iii does not run.**
- Descriptive:
  - With 10 events per station (the setting of arm iii), the fix recovers 757 of 800 = 0.946 (stations with
    delta >= 0.05 s: 0.944). Without it, on the old seeds, the rate was 0.124.
  - RSS check, final RSS against the fit started at the truth: 20 of 100 events are worse with 1 event (median
    -52.5), and 93 of 100 with 10 events (median +962.8). With 10 events the splitting is recovered, but the joint
    optimum over tensors and times is still not reached.
- Reading (hypothesis, not tested):
  - With one event, the splitting is often unidentifiable. When the S polarisation is near the fast or the slow axis,
    any phi and delta fit equally well. The joint search, which now really searches, then takes noise-driven
    values, which is why the negative control got worse.
  - With several events of different polarisations the splitting is identifiable, and the fix recovers it.
  - The stratification by the angle between the S polarisation and the axes, suggested in review, would test this.
    It is not run here.
- No record of the M6-SPLIT line changes. The next step is the owner's.
- Rules: 14 and 16 (thresholds and seeds as declared, no change after seeing data), 39, 40 (both controls run and
  reported), 28 (attempt kept).
