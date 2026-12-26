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

## Result of stage A (run once, 26 December 2026; exploration seeds 990-999 only; `cal_stageA_out.txt` unchanged)
| variant | C1 false-split scenes | C3 false-split scenes | pair recall 0.10 / 0.25 / 0.50 / 1.00 s | pooled |
|:--|--:|--:|:--|--:|
| A0 (as efaa87d) | 18/400 = 0.045 [0.027, 0.070] | 55/400 = 0.138 [0.105, 0.175] | 0.80 / 0.75 / 0.80 / 0.95 | 66/80 |
| A2 (shape null) | 0/400 [0, 0.009] | 3/400 = 0.007 [0.002, 0.022] | 0.60 / 0.70 / 0.75 / 0.85 | 58/80 |
- A1 and A3 were not run: the seed re-acquisition has no working version yet (audit.md, step 3 note) and no unit
  test, so by this card it cannot count. They stay listed as not attempted (rule 28).
- **Selection by the rule as written:** A2 loses 8/80 = 0.10 of pooled pair recall against A0 (limit 0.05), so it
  is not eligible; **A0 is selected.** Stage B calibrates thr for A0.
- Descriptive follow-up, written after reading the table (`cal_stageA_pairs.py`, `_out.txt`, `_read.txt`): the
  rule compared the variants at the same thr 23.8, but A2's gain scale is lower (its largest null gain per scene has
  p95 -430 against A0's 10 / 145 in C1 / C3), so a fixed thr is not a fair comparison; draft ADR-0015 itself says
  the threshold must be recalibrated per variant. Read at the thr that gives at most 0.05 per block on these
  scenes (A0 144.9, A2 -430.4), both variants give the same pair recall, 65/80 (0.80 / 0.75 / 0.80 / 0.90). A0
  recalibrated loses only 1 pair against itself at 23.8. This does not change the selection (a tie goes to the
  simpler variant, A0) and it is not a calibration (exploration seeds, thresholds read after seeing the data).
- Hypothesis for the owner (not tested): A2 makes the test independent of how strongly real pulses differ from the
  kernel, whereas A0's calibrated thr is tied to the generator's mismatch; on real data that could favour A2. It
  would need a check on real waveforms before it is claimed.
- Next: stage B (new calibration seed) and stage C (fresh seed, 400 per block) for A0, after the independent review
  of this card.
- Seeds for stages B and C, declared now (26 December 2026, before any run of either): calibration 20261226
  (C1 key 7, C3 key 8, 400 scenes each), confirmation 20261227 (C1, C3, C1s keys 7, 8, 9, 400 each; pairs 40 per
  dtau). Both new, disjoint from 20261110 (M6-CAL), 20261207 (control 3) and 990-999 (stage A).

## Robustness to pulse mismatch (declared 26 December 2026 after stage A, before its run; exploration seeds 980-989)
Asked by the coordinator: A0's recalibrated thr is tied to how much pulse mismatch the generator has, and real
pulses differ by another amount. Before the confirmation seed is spent, test that hypothesis.
- Fixed thresholds: A0 144.9, A2 -430.4 (each gives at most 0.05 per block at the generator's mismatch on 990-999,
  read in stage A's descriptive follow-up).
- Mismatch level s: centre frequency x exp(s U[ln 0.7, ln 1.4]), phase U[-45 s, 45 s] degrees; s = 0.5, 1, 1.5, 2
  (s = 1 is the current generator). Real-pulse (EGF) mismatch from the tune partition cannot be measured from the
  cloud (the waveforms are on the laptop only), so the range is the generator's own, halved and doubled. A real
  range would need a laptop run (rule 24).
- Per variant and level: C1 and C3 false-split scenes (200 each) and pair recall (20 per dtau). `cal_robust.py`.
- **Rule fixed now: A2 is preferred if** (a) its worst max(C1, C3) false-split rate over the four levels is at most
  0.05 while A0's worst exceeds 0.10, and (b) A2's pooled pair recall is not more than 0.05 below A0's at s = 1.
  Otherwise A0 stays, as selected by stage A.
- If A2 is preferred, that changes stage A's selection after seeing data: it goes to the owner with ADR-0015 and the
  numbers (rule 14) before stages B and C. If not, stages B and C run for A0 as written.

## Known-truth checks of every candidate and A1/A3 (declared 26 December 2026, before any of these runs)
Review of stage A (`brazo-s/revision-arm-s-cal-2026-12-26.md`): the card requires known-truth checks for each
candidate "before it counts", and they were not run; A0 is known to fail clean C3 (audit step 3: 35/40).
- A1 now has a version: `reacquire_seeds` (+-6 samples, 2 sweeps) with a **pair step** (joint sub-sample search of
  two overlapping blocks of different seeds at one station). Development on exploration seed 999, clean-snapped C3,
  8 scenes: seeds-only RSS at noise level (about 1e4) in 7 of 8, against 0 of 8 without it (first scene 1.05e5, was
  6.2e6). Unit test `tests/test_arm_s_reacquire.py` (joint_refit alone stays stuck; with the fix the RSS falls below
  1e-6 of the energy). The pair step's need is not isolated by the unit test.
- `cal_clean.py`: clean C1 and clean-snapped C3, 40 scenes each (exploration seeds 990-993), thr 23.8, variants
  A0-A3. **A variant is eligible only if it splits no scene in either block** (as the card says; not relaxed).
- `cal_stageA.py` with `VARIANTS=A1,A3`: stage A numbers for the two new candidates on the same exploration scenes.
- **Selection, unchanged in substance:** among the eligible variants, the stage-A rule as written (lowest max(C1, C3)
  false-split rate at thr 23.8 among those losing at most 0.05 pooled pair recall against A0). If no variant is
  eligible, nothing runs and the numbers go to the owner. The mismatch-robustness rule above is applied to the
  selected variant against A2 as declared there.
- Stage B (review recommendation, adopted before any stage-B run): thr = max(p95 C1, p95 C3) of the largest gain per
  scene, per block, never below 23.8; not the pooled p95.

### Result of the known-truth checks (run once, 26 December 2026; `cal_clean_out.txt` unchanged)
| variant | clean C1 | clean-snapped C3 | check |
|:--|--:|--:|:--|
| A0 | 0/40 | 35/40 | FAILS |
| A1 | 0/40 | 14/40 | FAILS |
| A2 | 0/40 | 32/40 | FAILS |
| A3 | 0/40 | 8/40 | FAILS |
- **No variant is eligible.** By the rule above, nothing runs in stages B and C.
- The stage-A run of A1 and A3 queued after the checks was stopped right after it started (no number printed or
  read): the two variants had already failed the eligibility check, and running them costs about 40 min (rule 10).
- Diagnosis of A3's remaining failures (exploration seed 999, scene 0; descriptive): two P blocks of different
  seeds 0.8 samples apart, each about 0.1 sample from the truth; with amplitudes of about 7000 (SNR 1e4) that leaves
  about 4 times the noise RSS. The block-by-block refinement converges too slowly for near-coincident blocks.

## A1p and A3p (declared 26 December 2026 after the result above, before any run)
- `reacquire_seeds(..., polish=3)` (`ArmSConfig.polish`): after the coordinate and pair steps, 3 sweeps of a joint
  Nelder-Mead over all block times at a station whose blocks lie within one pulse support of another seed's block
  (tensors refitted between sweeps). Development on exploration seed 999 (clean-snapped C3, 8 scenes): seeds-only
  RSS at noise level in 8 of 8 (9.4e3 to 1.13e4). Unit test `test_polish_converges_near_coincident_blocks`: two
  blocks 0.8 samples apart; without the polish 1.7e-9 of the energy, with it 6e-31 (mark 1e-12, fails without it).
- A1p = A1 + polish 3; A3p = A3 + polish 3. Same known-truth checks (`VARIANTS=A1p,A3p python cal_clean.py`, same
  scenes, eligibility = no split in either block), then stage A (`VARIANTS=A1p,A3p python cal_stageA.py`) only for
  those that pass. Selection as declared above, among eligible variants (A0 is not eligible, so the recall reference
  "against A0" stays A0's stage-A number, 66/80, as a fixed reference).

### Result of the A1p/A3p checks (run once; `cal_clean2_out.txt` unchanged)
- A1p: clean C1 0/40, clean-snapped C3 **4/40: FAILS**. A3p: 0/40, **3/40: FAILS**. Still no eligible variant; A1p/A3p
  stage A is not run (rule as declared).
- Descriptive (exploration scenes, after the result): of A1p's 4, scene 990/5 keeps a P block 3.6 samples off where
  three seeds' blocks interlock (seeds-only RSS 1.5e8, more sweeps do not help); 993/1 and 990/3 are at most 0.6
  samples off (RSS 1.7e5 and 7.5e4; 990/3 reaches noise level with three outer sweeps, 993/1 does not).

### Result of the mismatch-robustness check (run once; `cal_robust_out.txt` unchanged; exploration seeds 980-989)
| s | A0 C1 | A0 C3 | A0 pairs | A2 C1 | A2 C3 | A2 pairs |
|:--|--:|--:|--:|--:|--:|--:|
| 0.5 | 0/200 | 4/200 | 71/80 | 65/200 | 143/200 | 71/80 |
| 1.0 | 2/200 | 5/200 | 64/80 | 7/200 | 9/200 | 63/80 |
| 1.5 | 20/200 | 29/200 | 69/80 | 1/200 | 1/200 | 51/80 |
| 2.0 | 47/200 | 41/200 | 60/80 | 0/200 | 1/200 | 24/80 |
- **Rule as declared: A2 is not preferred** (its worst max(C1, C3) is 0.715, above 0.05). A0 stays.
- But A0 with its stage-A threshold also breaks when the mismatch grows: 0.145 at s = 1.5 and 0.235 at s = 2. A2
  breaks the other way (false splits when the mismatch is smaller, recall when it is larger). **Both thresholds are
  tied to the mismatch level of the simulation.** The real level is not known; only real waveforms (EGF pulses of
  the tune partition, on the laptop) can say where s lies. Until then any calibrated thr is a guess for real data.
- At s = 1 the stage-A thresholds hold on new exploration seeds (A0 0.010 / 0.025, A2 0.035 / 0.045): the
  calibration itself reproduces.

## Development after the checks (26 December 2026; exploration seed 999 only; nothing declared was run)
Rule 1 (after 2-3 failed attempts, another route). Two less fragile routes were tried on 8 clean-snapped C3 scenes
of seed 999 (`diag/dev_seed999_clean_c3*`); split scenes of 8, against 7 for A0:
- A4 multi-start (second start from free per-station pulse times, keep the lower RSS): 4/8; with reacquire and
  polish (A4p): 2/8.
- A5 free nuisance (the other seeds as free per-station pulses in both hypotheses): 8/8. The free fits of three
  overlapping events, done one atom at a time, also stall (null RSS 1e6 against a noise level of 1e4).
- Reading (hypothesis): every variant so far fits overlapping arrivals one block or one atom at a time; at SNR 1e4
  any residual coupling shows up. A solver that fits all arrivals of a station jointly (times by a global search,
  amplitudes by linear least squares, i.e. variable projection) is the route not tried yet. It is a larger piece
  of work than the patches above.
- Flags `multistart`, `free_others` stay in the code, default off, as records (rule 28); not candidates.
- A6 (prototype of a joint per-station solver, `varpro_times`: every block a free 3-vector pulse, amplitudes by
  linear least squares, times of blocks closer than 16 samples searched jointly on a grid +-6 then Nelder-Mead; the
  lattice fit restarts from those times and the lower RSS is kept): 2/8. A6p (A6 + reacquire + polish): **1/8**.
- The one remaining scene (5) has its seeds at noise level (RSS 9.35e3) and splits on seed 2 with gain 30.1 (thr
  23.8; second atom at node 277, 8.0 s). **The same scene started at the true block times also splits (gain
  29.8).** So on these 8 scenes A6p reaches the known-truth start: what is left is not a search failure but the
  test's own false split on a clean scene with ordinary noise (the "clean" scenes have unit noise; only the signal
  is scaled). Hypothesis, to be measured: the oracle's own clean-C3 rate is small but not 0 (0/40 on control 3's
  seed, 1/8 here).

## Oracle rate on clean scenes (declared 26 December 2026, before its run; exploration seeds 970-979; descriptive)
Question: is "no split in any clean scene" reachable at all? The test's own false-split rate with the seeds at the
true block times is measured on 200 clean C1 and 200 clean-snapped C3 scenes (`cal_oracle_rate.py`, A0
configuration, thr 23.8). No criterion is changed by this run; any change to the clean check goes to the owner
(rule 14).

### Result (run once; `cal_oracle_rate_out.txt` unchanged)
- Oracle (seeds at the true block times), clean C1: 0/200 [0, 0.018]. Clean-snapped C3: **5/200 = 0.025
  [0.008, 0.057]**, with the seeds at noise level (relative RSS at most 1.9e-6).
- So the check as written (no split in 40 clean-snapped C3 scenes) is failed by the known truth itself with
  probability about 1 - 0.975^40 = 0.64. It mixes two questions: whether the search finds the optimum, and the
  test's own false-split rate with unit noise ("clean" scenes scale the signal, not the noise).

## Proposal for the owner (rule 14): split the clean check into its two questions (NOT approved, nothing run)
This changes a validity check after seeing data, so it needs the owner's approval with the reason.
1. **Search check (replaces "no split" in clean-snapped C3).** On new clean-snapped C3 scenes, per scene, BOTH
   fits that make the gain must reach the residual of the same fit started at the truth, within a tolerance of
   1.0 (fixed now: 1.0 is 1/24 of thr 23.8, so a search gap below it cannot by itself carry a gain over the
   threshold):
   (a) the two-atom fit (seeds, move step, relocation): RSS <= RSS of the same fit started at the true block
       times + 1.0;
   (b) the one-event null fit (`free_one_event_joint`, with the variant's options): RSS <= RSS of the same null
       fit started at the true block times of the tested source + 1.0.
   A scene fails if (a) or (b) fails. (a) guards recall, and (b) guards false splits, because a null fit that stops
   above its optimum inflates the gain.
   Target and power (rule 30, review 3 item B), set by the effect on stage C and not by any observed rate. In the
   worst case every search failure turns into a false split, so a failure rate f adds up to f to the stage-C rate.
   At the 0.05 target, stage C passes (k <= 28 of 400) with probability 0.97; at 0.06 with 0.83; at 0.08 with
   0.26. Tolerable rate f0 = 0.01 (stage C keeps power >= 0.83); unacceptable rate f1 = 0.03 (stage C power falls
   to 0.26). Sample 400 scenes; pass if at most 6 fail. P(pass) = 0.89 at f = 0.01, 0.31 at f = 0.02, 0.044 at
   f = 0.03, 0.996 at f = 0.005. Exploration seeds 960-969 (40 per seed), new and disjoint from development
   (999), the oracle rate (970-979), robustness (980-989), stage A (990-999), and stages B and C.
2. **Noise-free check (added, stricter than before).** 40 clean-snapped C3 scenes with NO noise at all (noise term
   set to zero): no split in any scene and seeds-only relative RSS below 1e-8. Here the truth is exact, so 0 is
   required.
3. **False splits stay where they are already written:** stages B and C measure them with the 0.05 target and the
   CP <= 0.10 bound, 400 scenes per block. The clean C1 check (no split in 40) stays as written.
Why this does not relax anything: the old check tested the test's false-alarm rate with n = 40 and k = 0 (bound
0.088), which C already tests with n = 400 at a bound of 0.10 under realistic noise; and it tested the search only
through the split outcome. The new search check compares both residuals scene by scene against the known truth with a
fixed tolerance, a declared tolerable failure rate and n = 400, and the noise-free check demands exactness. A variant that fails the search can no
longer hide behind a lucky threshold, and one that matches the truth is no longer failed by the noise.
What is lost: the test's own false-split rate on clean C3 scenes at SNR 1e4 is no longer a pass/fail check. The
oracle puts it at about 2.5 % (5/200 [0.008, 0.057]); with it, the written check (0 of 40) would fail the truth
itself about 64 % of the time (1 - 0.975^40). It is still reported as a descriptive figure.
Candidate for the checks: A6p (the only one that matched the true-time start on development scenes).

## Real pulse mismatch (declared 26 December 2026, before any waveform is read; descriptive)
Question: how large is the pulse mismatch of real arrivals, on the scale s of the robustness check (s = 1 is the
generator: centre frequency x U[0.7, 1.4], phase U[-45, 45] deg; rms of ln k 0.200, rms of phase 26.0 deg)?
- Data: Ridgecrest 2019 R0 hour (sha256 verified), only the events of `realdata.egf_library` (EGF-role blocks, the
  tune EGF sources that the semisynthetic tune sets and GCAL already use; tuning data in the data-use ledger). No
  read block, no reserved window, no GCAL or V-3 confirmation event, no Hi-net.
- Arrivals: every station and phase with an accepted AIC pick and pick SNR >= 8. Front end as `arm_d.front_end`
  before the matched filter (detrend, 0.5-6 Hz, 16 Hz). P on Z; S on the horizontal direction of most energy in the
  window. Window pick -0.75 s to +1.25 s.
- Fit per arrival: a [cos(phi) w_k(t - tau) + sin(phi) H w_k(t - tau)], w_k = Ricker(2 k Hz); k on a log grid
  0.35-2.8 (121 values), tau +-0.25 s (1/16 s steps, then parabolic), phi and a by linear least squares (polarity
  folded into a, phi in [-90, 90] deg). Keep arrivals with fit correlation >= 0.8; report how many were kept.
- Statistic: s_k = rms(ln k)/0.200 and s_phi = rms(phi)/26.0 deg, for P, S and all; median ln k (systematic
  part); 95 % intervals by bootstrap over events (2000 draws, seed 20261226). s = max(s_k, s_phi).
- Controls (rule 40), same fit code, run first: (+) 200 synthetic arrivals drawn from the generator (s = 1) with
  unit noise at peak SNR 10 must give s_k and s_phi in [0.85, 1.15]; (-) 200 matched arrivals (s = 0) must give
  s_k, s_phi < 0.15. If a control fails, the real figures are not read.
- Reading: s <= 1 -> the generator is at least as mismatched as real data, and the A0 threshold 144.9 held at
  s <= 1 in the robustness check; 1 < s <= 1.5 -> partial; s > 1.5 -> thresholds calibrated at s = 1 do not hold
  for real data and the level must be raised before B and C. Caveat: real pulses are not Ricker pulses; the
  correlation cut and the kept fraction are reported, and a low kept fraction limits the reading.
Script `cal_realmismatch.py`; output `cal_realmismatch_out.txt`.

### Controls of the first statistic (run once; `cal_realmismatch_out.txt` of 566d0c3, kept as `cal_realmismatch_out_v1.txt`)
Both controls FAIL: (+) s = 1 gave s_k 1.018 but s_phi 1.283; (-) s = 0 gave s_k 0.178 and s_phi 0.735. No real
figure was read (the script stops before loading the record). Diagnosis: with the arrival time free, a phase
rotation of a narrow-band pulse is almost a time shift, so phi and tau trade off and phi is not identifiable at
SNR 10. Recorded as a failed attempt (rules 15, 28).

### Second statistic (declared 26 December 2026 after the control failure above, before any waveform is read)
What drives false splits is the energy that the kernel pulse cannot explain when its time is free, which is also
what the M6 fit sees. So the statistic is that misfit, read on the generator's own scale:
- m(x) = 1 - max over tau in +-0.25 s (step 1/64 s) and sign of corr^2(x, Ricker(2 Hz)(t - tau)), on the same
  arrivals, window and front end as above, but only arrivals with pick SNR >= 8 (no correlation cut).
- Noise correction: with sigma^2 the per-sample variance of the same trace in the 2 s before the window,
  m_c = (|x|^2 m - N sigma^2) / (|x|^2 - N sigma^2), clipped to [0, 1]; arrivals with |x|^2 < 2 N sigma^2 dropped.
- Scale: the generator's curve M(s) = median of m over 4000 noise-free draws at each s in 0, 0.1, ..., 3 (same
  draw as `cal_robust.py`); s_eff = M^-1(median m_c of the real arrivals), for P, S and all, with a 95 % bootstrap
  interval over events (2000 draws, seed 20261226). If the real median is above M(3), s_eff is reported as > 3.
- Controls (run first, same code): (+) 200 generator arrivals at s = 1 with unit white noise at peak SNR 10, noise
  measured in a 2 s pre-window: s_eff in [0.8, 1.2]; (-) 200 at s = 0: s_eff <= 0.25. If either fails, the real
  figures are not read.
- Reading as declared above (s <= 1 / 1-1.5 / > 1.5). Caveat added: white noise in the controls; real noise is
  coloured, and the correction is only as good as the pre-window estimate.
Script `cal_realmismatch2.py`; output `cal_realmismatch2_out.txt`.

### Result of the second statistic (run once; `cal_realmismatch2_out.txt` unchanged)
Controls PASS: (+) s = 1 gave s_eff 1.07; (-) s = 0 gave 0.00. Real arrivals: 12 events, 176 arrivals with pick
SNR >= 8, 157 above the noise floor. Median corrected misfit of the 2 Hz kernel pulse: P 0.817 (n 73), S 0.843
(n 84), all 0.833 (n 157). The generator gives 0.095 at s = 1 and 0.537 at s = 3, so **s_eff > 3 for P, S and
all**, in every bootstrap draw (the interval is reported as nan because the inverse is not defined above 3).
Reading as declared: s > 1.5, so **thresholds calibrated at s = 1 do not hold for real data**; the mismatch of the
generator is far smaller than that of real Ridgecrest arrivals.

Post hoc, descriptive (declared after the result; `diag/realmismatch_window*`, `diag/realmismatch_audit*`):
- shorter windows lower the misfit but do not close the gap: -0.25/+0.5 s gives P 0.695, S 0.595 against
  M(1) 0.090; at most 7 % of arrivals are below M(1.5) in any window;
- audit (rule 39): widening the time search to +-0.75 s changes little (P 0.800, S 0.765), so pick error is not
  the cause; with free k and phase the misfit falls to P 0.331, S 0.470, with best k median 1.85 for P (IQR
  1.66-2.27) and 1.66 for S (1.35-2.05). Real pulses after the 0.5-6 Hz front end are centred near 3.3-3.7 Hz,
  outside the generator's k range [0.7, 1.4], and about a third to a half of their energy is not a single pulse
  (coda) even with free shape.
Consequence (fact measured on 12 tune events; hypothesis for its effect on P1): the arm-S thresholds from the
Ricker generator, A0's 144.9 included, are not transferable to P1, whose targets are reinjected real EGF
waveforms. Stages B and C as written would confirm a threshold for a mismatch level that real data do not have.
