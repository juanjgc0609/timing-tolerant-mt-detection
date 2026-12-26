# Experiment card: P1-ARM-S. Arm S runner (pre-P1 checklist B3) and control 3 of the P1 card

Stage: S1, declared 7 December 2026 before any run on its seed. Simulation only, in the cloud. Asked for by the
coordinator after the M6 splitting checks (pre-P1 checklist B3). Stacked on PR #88 (arm D runner), whose front end,
M0, engine and onset evidence arm S reuses.

## The runner (`ttmt.p1.arm_s`)
Arm S as the P1 card defines it: the best comparator's detections, unchanged, plus the M6 "one against two" test on
each; a detection whose test passes is replaced by its two atoms. Details this module adds, fixed in `ArmSConfig`
before any run on tuning records (changing one after a P1 number is seen is a new card):
- Seeds. Every comparator detection in the window is an atom at the nearest lattice node and engine origin; all are
  refitted jointly. The window is arm D's (12 s of origin time), centred on the tested detection.
- Second atom. The best cell of the residual within near_km 10 and near_s 1.5 of the tested detection, excluding the
  cells near the other comparator detections (they are the comparator's own second events).
- Move step (ADCG local step, `moves` 2). Each atom of the pair is re-placed in turn at the best cell of the residual
  without it, inside the same region; a move is kept only if the two-event RSS drops. Without it, the seed of a merged
  detection stays at the pair's midpoint. Exploration (seed 999, outside every declared seed; a hypothesis): pair
  recall 0.2/0.1/0.0/0.0 without moves, 0.7/0.9/0.9/0.9 with moves.
- Gain = RSS of the one-event alternative of the tested seed (`m6.free_one_event_joint`, the other seeds refitted)
  minus the RSS of the two-event fit. Split if gain > thr, thr = 23.8 (M6-CAL step 3, near_km 10).
- Output. The two atoms of a split are located continuously from their refined block times (`relocate`: robust
  least squares over x, y, z, origin; 1-D first arrivals of the record's model; onset station terms as arm D), since
  the lattice step (3 km) and origin grid (0.125 s) are too coarse for pairs 3 km apart. Both keep the comparator's
  score, so the ranking of the comparator's detections is unchanged; the gains go to meta.
- `test=False` returns the comparator's detections bit for bit (control 2 of the P1 card).
- Scoring (review of 9ff1e73, item 2): arm S is scored with the comparator's s_j only. The pair gain decides the
  split and nothing else; it is not a score, and the gate score min(s, gain) of arm D is not used in arm S.

**Owner's approval (7 December 2026, 01:39 UTC, project chat: "Sí, lo apruebo"):** the design change below (move
step and relocation) and the false-split criterion (C1, C3, C1s; CP upper bound <= 0.10) are approved as written
at 77772e6.
Owner's clarification (7 December 2026, 01:39:44 UTC): <= 0.10 is the target. A bound slightly above it is reported
as a near miss (rule 36), not discarded automatically: the rate with its interval, and what arm S gains or loses in
recall T and C, go to the owner, who decides. Written into this card after `run_ctrl.py` was started (01:39 UTC) and
before any of its output was read; the pass mark itself is unchanged.

**Design change against the P1 card (review of 9ff1e73, item 1; approved by the owner).** The
move step and the continuous relocation are not in the P1 card's "Arm S" paragraph. The move step makes the
two-event fit better than M6-CAL's loop does, so at the same thr 23.8 the test is more liberal than in M6-CAL; that
is why the false-split criterion below is added. Proposed text for the P1 card: "Arm S runner: `ttmt.p1.arm_s` as
declared in `experiments/exploratory/P1-ARM-S/card.md` (seeds at the detections, second atom near the tested one,
ADCG move step, thr 23.8, continuous relocation of split atoms; scored with the comparator's score). It enters P1
only if control 3 and the false-split criterion of that card pass."

Unit tests (`tests/test_p1_arm_s.py`, seed 20261207, criteria declared before the first run; generated records of
`tests/test_p1_arm_d.py`): merged pairs at dtau 0.5 s, 3 km, hit 0 of 6 sources as given and >= 4 of 6 after arm S
(result: 6 of 6); isolated sources seeded at the truth are never split (result: 0 of 3); test off = comparator bit
for bit. All three passed at their first run. A fourth (test on, thr +inf) added after review.

## Control 3, generator part (`run_ctrl.py`, not yet run)
The P1 card's control 3: on the generator of M6-CAL step 3 (its engine and lattice; near stratum, SNR 12, mismatched
pulses, thr 23.8, near_km 10), with one merged detection per pair (midpoint of epicentres and origins), the pair
recall of arm S (test passes and the two atoms hit both sources under `m6.hits_loctv`, atoms on the lattice, no
relocation, as M6-CAL scored) is, per separation, at least M6-CAL step 3's m6 near-pair recall minus 0.10:
dtau 0.10 s >= 0.55, 0.25 s >= 0.70, 0.50 s >= 0.90, 1.00 s >= 0.90. Seed 20261207 (new; M6-CAL used 20261110),
20 pairs per separation (as M6-CAL).
- **False-split criterion (review of 9ff1e73, item 3; approved by the owner, 7 December 2026).**
  200 one-source scenes (C1) and 200 scenes with neighbours (C3: target + overlapping neighbour + isolated source,
  M6-BIAS), mismatched pulses, every true source given as a comparator detection at the truth; a scene with any
  split is a false-split scene. Third block (re-review of 5a64076, rule 40): 200 one-source scenes (C1s, key
  (SEED, 9, c)) with the comparator detection displaced inside the LOC+T tolerance, epicentre by a radius U[0, 3] km
  in a uniform direction and origin by N(0, 0.2 s) clipped to +-0.5 s, as a real comparator's location error. Pass: the 95 %
  Clopper-Pearson upper bound <= 0.10 in ALL THREE (the pass rule of M6-CAL step 3). References: M6-CAL step 3
  fresh controls 6/200 (C1) and 10/200 (C3); none for C1s. The exploration (seed 999, C1)
  gave 2/20. If it fails, arm S does not enter P1 at thr 23.8; recalibrating thr would be a new card.
- Negative (review item 4): with the test on and thr = +inf, arm S returns the comparator's detections bit for bit
  (`test_on_with_infinite_threshold_returns_the_comparator_bit_for_bit`).
- If the generator part fails, the runner is diagnosed before any T number is read (P1 card).
- Run once, only after the owner approves items 1 and 3 and an independent review of the commit that declares them:
  `python run_ctrl.py > ctrl_out.txt` (about 15 min, 4 cores). Control 3 passes only if the pair recall AND the
  false-split criterion pass.

Rules: 14, 16, 21, 39, 40, 41 (CHANGELOG shared with #86/#88), 43.

## Result of control 3 (run once, 25 December 2026, at efaa87d + main merged; `ctrl_out.txt` unchanged)
The first start of `run_ctrl.py` (7 December 2026, 01:39 UTC) was cut by the usage limit and left no output in the
repository; no part of it was read. This is the same declared run, same seed (20261207), code and configuration,
started again once. Runtime 554 s on 4 cores; numpy 2.5.3.
- **Pair recall (generator part): PASSES** at every separation: 0.60 / 0.80 / 0.95 / 1.00 at dtau 0.10 / 0.25 /
  0.50 / 1.00 s (marks 0.55 / 0.70 / 0.90 / 0.90; 20 pairs each).
- **False-split criterion: FAILS.** C1 14/200 = 0.070, 95 % CP [0.039, 0.115]; C3 27/200 = 0.135 [0.091, 0.190];
  C1s 14/200 = 0.070 [0.039, 0.115]. Target: upper bound <= 0.10 in all three.
- Reading by the owner's three zones (rule 36): C1 and C1s are near misses (upper bound 0.115, point 0.070); C3 fails
  clearly (upper bound 0.190, point 0.135; its lower bound 0.091 is close to the target). References: M6-CAL step 3
  6/200 (C1) and 10/200 (C3) at the same thr, without the move step.
- **Decision, as declared:** control 3 does not pass, so arm S does not enter P1 at thr 23.8 as it stands. Before
  this is recorded as a negative, a known-truth audit (rule 39) is declared in `audit.md` here.
