# P1-ARM-S-AUDIT. Known-truth audit of the false splits of control 3 (rule 39)

Declared 25 December 2026, after control 3 failed its false-split criterion (card.md, result section) and before
any run of this audit. Simulation, cloud. **Nothing recorded changes:** control 3 stays FAILED; thr, moves and the
criterion are not changed here. The seed is control 3's (20261207, same scene keys): spent, so every number below
is descriptive and nothing here can pass a gate.

## Question
Are the false splits (C1 14/200, C3 27/200, against 6/200 and 10/200 in M6-CAL step 3 at the same thr) an
implementation error, or the behaviour of the test as designed?

## Variants (`run_audit.py`, same scenes)
- base: as control 3. **Instrument check:** must reproduce 14/200 (C1) and 27/200 (C3); otherwise stop.
- nomove: moves 0. Share of the move step (the card already expected it to make the test more liberal).
- match: matched pulses (data pulse = model pulse), moves 2. Share of pulse-shape mismatch.
- clean: matched pulses, SNR 1e4 (noise about 0), 40 scenes each. **Negative control of the implementation:** the
  one-event alternative (free 3-vector and time per pulse and station) contains the truth, so no gain may exceed
  thr; any split here is a code defect.
- Positive control: pair recall of nomove and match on control 3's pair scenes (base passed, card.md).
- Per split scene: distance of both atoms to the true source (two atoms on the true source = the model fitting the
  pulse shape with two pulses; one far atom = fitting noise).

## Readings, fixed before running
- clean splits any scene: implementation defect; diagnose and fix before anything else.
- clean 0 splits and match near M6-CAL references (upper bound <= 0.10 in C1 and C3): the false splits come from the
  pulse mismatch that the move step exploits, not from code; the remedy is a design question for the owner
  (thr calibrated for arm S's procedure on new seeds, as M6-CAL did for its own; or fewer moves), as a new card.
- nomove near the references with match not: the move step alone; same owner question.
- Gains are reported (median, 90th and 97.5th percentile of the largest gain per scene) only to size the question;
  no threshold is read off them (they are spent seeds; rule 16).

Run once: `python run_audit.py > audit_out.txt` (about 15 min, 4 cores). Rules: 14, 16, 28, 36, 39, 40, 43.

## Result of step 1 (run once, 25 December 2026; `audit_out.txt` unchanged; 2147 s, shared CPU)
| variant | C1 false-split scenes | C3 false-split scenes | pair recall 0.10 / 0.25 / 0.50 / 1.00 s |
|:--|--:|--:|:--|
| base (instrument) | 14/200 [0.039, 0.115] | 27/200 [0.091, 0.190] | 0.60 / 0.80 / 0.95 / 1.00 (card) |
| nomove | 5/200 [0.008, 0.057] | 12/200 [0.031, 0.102] | 0.05 / 0.05 / 0.00 / 0.00 |
| match | 0/200 [0, 0.018] | 15/200 [0.043, 0.121] | 0.75 / 0.85 / 0.95 / 1.00 |
| clean (matched, SNR 1e4) | 0/40 [0, 0.088] | **11/40 [0.146, 0.439]** | not run |
- Instrument: base reproduces 14 and 27 exactly.
- Split atoms sit on the true source (median 1.0 km, 0.05-0.06 s; both within 5 km in 0.98-1.00 of atoms): the
  second atom fits the same event, not noise elsewhere.
- C1: the false splits need both the move step and the pulse mismatch (0/200 with matched pulses, 5/200 without
  moves). The move step is needed for recall (0.00-0.05 without it).
- **Negative control of the implementation: FAILS in C3** (11/40 with noise about 0). By the reading fixed before the
  run, an implementation defect is to be diagnosed before anything else. Note (written after seeing it): the premise
  "the one-event alternative contains the truth" holds for the tested source, but the OTHER seeds stay on lattice
  nodes, so at SNR 1e4 their off-node misfit is large; step 2 tests whether that, or the 3-round alternation of the
  one-event fit, is the cause.

## Step 2 (declared 25 December 2026 after step 1, before its run): `run_audit2.py`, the 40 clean C3 scenes
- as run: must reproduce 11/40 (instrument).
- conv: the one-event alternative alternated 30 rounds instead of 3. If the splits vanish, the null was not
  converged: a code defect, fixed by converging it (same family as the M6-SPLIT2b defect).
- snapped: same scenes with every true source moved to its nearest lattice node (same random stream). If the splits
  vanish here but not in conv, the cause is the lattice misfit of the neighbours, which the extra atom absorbs
  while the null leaves it unexplained: a known limit of the test's null in neighbour scenes (design question), and
  the clean control was ill-posed for C3 (the error is in the control, and it goes to the learning register).
- Neither: the defect is elsewhere; keep diagnosing (rule 39), no negative recorded.

## Result of step 2 (run once, 25 December 2026; `audit2_out.txt` unchanged; 531 s)
- Instrument: as run reproduces 11/40 (same scenes).
- conv (null alternated 30 rounds): 9/40. Convergence of the one-event alternative is not the cause.
- snapped (sources on lattice nodes): **35/40**, more, not fewer. The neighbours' off-node misfit is not the cause.
- **Neither reading fixed before the run applies; the defect is not located yet. By rule 39 no negative is
  recorded for arm S.**
- Follow-up, descriptive (`diag/`, scripts and outputs committed):
  - `diag/rel_resid_out.txt`: with sources snapped and seeded at the truth, the first joint fit of the seeds
    (lattice, before any second atom) leaves noise-level RSS in all 5 C1 scenes and in 3 of 5 C3 scenes, but
    relative RSS 7.2e-4 and 1.4e-2 in C3 scenes 2 and 3: the joint fit of overlapping seeds can end far from the
    truth even when the model contains it exactly. Hypothesis: a block-time search failure in overlapping scenes
    (onset anchors read on the neighbour's arrival, 2-4 sample bounds), the same family as the M6-SPLIT-EST2
    remainder; the extra atom then repairs that misfit and the gain counts it as a second event.
  - `diag/one_scene_2_1.txt`: in snapped scene 2 every seed splits, each with its second atom 1.5 km from it.
  - `diag/stuck_out.txt`: not informative (off-node sources at SNR 1e4 leave large residuals in every scene).
- Error in the declaration (learning register): the clean control used SNR 1e4, where any residual of the nuisance
  fit is multiplied by about 7e5 against thr 23.8; it detects any search failure, not only code defects. It did its
  job (it found one), but its readings were too narrow.

## Step 3 (declared 25 December 2026 after the step-2 follow-up, before its run): `run_audit3.py`
Known-truth check of the step-2 hypothesis. Instrument (descriptive, before declaring): on clean snapped C3 scene 0,
the three seeds started at the generator's block times reach RSS 9722 (noise level; C1 snapped scenes give about
1.27e4), against 35776 as run; and `diag/c1_snapped_out.txt`: C1 snapped clean, moves 2, splits 0/20 (gains median
-50.9), so with one source the model is exact and the test behaves.
- Variants: seeds as run, and seeds started at their true block times (oracle; the second atom unchanged), on
  clean-snapped C3 (40), base C3 (200) and base C1 (200), same scenes. As-run rows must reproduce 35, 27 and 14.
- Readings fixed now: if the oracle brings clean-snapped C3 to at most 2/40 and base C3 to at most C1's level, the
  C3 excess is a seed block-time acquisition defect in overlapping scenes (the nuisance search; same family as the
  M6-SPLIT-EST2 remainder). The fix (wide re-acquisition of seed times, as `m6split.reacquire_times`) is then
  declared with a test that fails without it and checked on NEW seeds; nothing here is re-scored. If not, keep
  diagnosing.

## Result of step 3 (run once, 25 December 2026; `audit3_out.txt` unchanged; 1878 s, shared CPU)
| block | as run | seeds at the true block times |
|:--|--:|--:|
| clean-snapped C3 (40) | 35/40 [0.732, 0.958] | **0/40** [0, 0.088] |
| base C3 (200) | 27/200 [0.091, 0.190] | 18/200 [0.054, 0.139] |
| base C1 (200) | 14/200 [0.039, 0.115] | 14/200 [0.039, 0.115] |
- Instrument: the as-run rows reproduce 35, 27 and 14.
- **The declared reading is NOT met.** It required both "clean-snapped C3 at most 2/40" (met: 0/40) and "base C3 at
  most C1's level" (not met: 18 against 14). By its "if not" branch, diagnosis continues.
- Scope of what is located (rule 39): the seed block-time defect is located **for the clean case**: with an exact
  model and no noise, the seed block times of overlapping events end up to about 4 samples off (P blocks mostly;
  `diag/` follow-up on exploration seed 999) and the second atom repairs that misfit; seeds at the true times remove
  every clean false split. **In the realistic case it explains 9 of 27 C3 false splits; the remaining 18 (and C1's
  14) are not yet diagnosed.** Step 1 points to the design (the move step lets two atoms on one source fit a
  mismatched pulse: 0/200 in C1 with matched pulses), but that is a hypothesis until tested.
- Note on the declaration of step 3 (review of 56644a9): it was declared after a check on clean-snapped scene 0 of
  the same block (RSS 9722 with true times) and `diag/c1_snapped`; the mark "at most 2/40" was fixed after seeing
  that one scene.
- Even with perfect seed times, the false-split target (upper bound <= 0.10) would be a near miss in C1 (0.115) and
  C3 (0.139). So control 3 stays FAILED as recorded; arm S at thr 23.8 is not a negative of the idea either, because
  its threshold was calibrated (M6-CAL) for a different, weaker search.
- Fix attempt for the seed times (`ArmSConfig.reacquire`, `reacquire_seeds`, default off): a +-24-sample search on
  exploration seed 999 repairs part (clean C3 7 to 5 of 8) but makes some weak P blocks jump to other events'
  arrivals (-10 to -28 samples). Not adopted; development continues before any declared check.
