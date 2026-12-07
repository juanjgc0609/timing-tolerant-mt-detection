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

Unit tests (`tests/test_p1_arm_s.py`, seed 20261207, criteria declared before the first run; generated records of
`tests/test_p1_arm_d.py`): merged pairs at dtau 0.5 s, 3 km, hit 0 of 6 sources as given and >= 4 of 6 after arm S
(result: 6 of 6); isolated sources seeded at the truth are never split (result: 0 of 3); test off = comparator bit
for bit. All three passed at their first run.

## Control 3, generator part (`run_ctrl.py`, not yet run)
The P1 card's control 3: on the generator of M6-CAL step 3 (its engine and lattice; near stratum, SNR 12, mismatched
pulses, thr 23.8, near_km 10), with one merged detection per pair (midpoint of epicentres and origins), the pair
recall of arm S (test passes and the two atoms hit both sources under `m6.hits_loctv`, atoms on the lattice, no
relocation, as M6-CAL scored) is, per separation, at least M6-CAL step 3's m6 near-pair recall minus 0.10:
dtau 0.10 s >= 0.55, 0.25 s >= 0.70, 0.50 s >= 0.90, 1.00 s >= 0.90. Seed 20261207 (new; M6-CAL used 20261110),
20 pairs per separation (as M6-CAL).
- Negative, descriptive (no pass mark in the P1 card): 60 one-source scenes seeded at the truth; false splits
  counted. Reference: M6-CAL step 3 fresh one-source control 6/200. The exploration gave 2/20, higher than M6-CAL:
  the move step optimises the two-event fit further, so the 23.8 threshold, calibrated for the M6 loop, may let more
  false splits through in arm S. Reported next to P1; a high count weighs on arm S's recall in C.
- If the generator part fails, the runner is diagnosed before any T number is read (P1 card).
- Run once after independent review of this commit: `python run_ctrl.py > ctrl_out.txt` (about 5 min, 4 cores).

Rules: 14, 16, 21, 39, 40, 41 (CHANGELOG shared with #86/#88), 43.
