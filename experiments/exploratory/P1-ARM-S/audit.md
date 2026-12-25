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
