# Experiment card (DRAFT, not approved, nothing run): ARM-S-CAL. Arm S fitted to its own search

Drafted 26 December 2026 after P1-ARM-S-AUDIT (audit.md). **Owner's choice: "Recalibrar el umbral del brazo S"
(decision card, 26 December 2026, 03:04 UTC).** Stage A (exploration seeds only) starts; stages B and C wait for the
independent review of this card. **Nothing confirmatory runs before the owner approves
this card and the independent review has passed it.** Control 3 stays FAILED as recorded; nothing here re-scores it.

## Why
The audit located two causes of the false splits of control 3:
1. Seed block times in overlapping scenes (C3) end up to about 4 samples off. This explains 9 of 27 C3 false
   splits (oracle times: 27 to 18).
2. The move step lets two atoms on one source fit a **mismatched pulse** better than the one-event alternative
   does (C1: 14/200 with mismatched pulses, 0/200 matched).
Raising thr treats the symptom of cause 2. This card first attacks the causes, then calibrates what remains.

## Stage A. Choose the variant (exploration seeds only: 990-999, outside every declared seed)
Candidates, each a flag of `ArmSConfig` with default off:
- **A0** as at efaa87d (reference).
- **A1 seed times**: `reacquire_seeds` with a small window (development so far, seed 999, clean C3: +-24 samples
  repairs part and makes weak P blocks jump to other arrivals; +-6 repairs 3 of 8 scenes). Must pass its own unit
  test (fails without the fix) before it counts.
- **A2 symmetric null (attacks cause 2)**: the one-event alternative may fit each station's pulse with the same
  shape freedom that two near atoms have: per station and phase `v r + w r' + u r''` with free 3-vectors and time
  (`m6._free_station_shape`, `ArmSConfig.shape_null`; draft ADR-0015 in project files `brazo-s/`). Corrected
  26 December 2026 before any stage-A run: the first draft said "pulse plus its time derivative", but a first-order
  term is only a time shift and changes nothing (checked on a synthetic station); the broadening term r'' is the one
  that matters. The class still contains the one-event truth (RSS 1e-13), so known-truth controls apply unchanged.
- **A3 = A1 + A2.**
Selection rule, fixed before any exploration number: on 10 exploration seeds x 40 scenes per block (400 per block,
C1 and C3) and 20 pairs per dtau (2 per seed; `cal_stageA.py`), at thr 23.8, choose the variant with the lowest max(C1, C3) false-split rate among those whose pair
recall loses at most 0.05 pooled against A0. Ties go to the simpler variant (A0 < A1 < A2 < A3). Every variant's
numbers are kept (rule 28). Known-truth checks for each candidate before it counts (rules 39-40): clean C1 and
clean-snapped C3 (matched, SNR 1e4, seeds at the truth) give no split; thr = +inf gives the comparator bit for bit.

## Stage B. Calibrate thr for the chosen variant (new calibration seed, declared in the run script)
- Declared target true false-split rate **0.05** (rule 30: from a declared rate, not from the observed one).
- thr = the 95th percentile of the largest gain per scene over the pooled C1 and C3 calibration scenes (400 + 400),
  but never below 23.8 (we never loosen the test).
- If the chosen variant already gives at most 0.05 in both blocks at 23.8, thr stays at 23.8.

## Stage C. Confirm (fresh seed, run once)
- False-split blocks C1, C3, C1s, **400 scenes each**. Pass: 95 % Clopper-Pearson upper bound <= 0.10 in all three
  (the target approved on 7 December, unchanged; three zones of rule 36 as written in card.md).
- Power (rule 30, computed before running): with n = 400 the bound <= 0.10 needs at most 28 split scenes. If the
  true rate is 0.05, the chance of passing is 0.97; at 0.06 it is 0.83; at 0.07 it is 0.55. With n = 200 (control 3's
  size) it would be 0.70 at 0.05, too low, hence 400.
- Pair recall (positive control): 40 pairs per dtau, near stratum, SNR 12, mismatched. Pass marks of control 3
  (M6-CAL step 3 minus 0.10: 0.55 / 0.70 / 0.90 / 0.90). **Largest acceptable recall loss**, fixed now: pooled pair
  recall at most 0.10 below A0 at thr 23.8 on the same pairs. More than that is reported as a cost and the owner
  decides (rule 36).
- Cost estimate: control 3 took 554 s on 4 cores for 680 scenes; stage C has 1360 scenes, about 20-30 min. Stage A
  about 40 min per variant on 4 cores. Stage B about 30 min.

## Readings
- Stage C passes: arm S enters P1 with the chosen variant and thr (P1 card text updated by the supervisor).
- Near miss (bound above 0.10, point estimate at or below 0.07): the owner decides with the rates, intervals and
  recall cost.
- Clear fail: arm S is not in P1; the line goes to the owner with the audit.

Rules: 12, 14 (thr change declared here, owner approval needed), 16 (exploration, calibration and confirmation on
disjoint seeds), 21, 28, 30, 36, 39, 40, 43.
