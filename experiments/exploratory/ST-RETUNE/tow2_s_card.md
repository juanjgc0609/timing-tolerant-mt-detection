# TOW2 S station term: effect on the frozen a6 comparators (exploratory card, written 26 December 2026 before any run)

Origin: independent review of 0f2ff71 (commit comment 217290048). SCSN analyst "S" picks at TOW2 are mostly not the S
arrival (median observed / predicted S - P 0.43; horizontal maximum 2.38 s after the analyst S). The registered terms
file of ATLAS-0 amendment 6 (`terms_ridgecrest_2019.json`, SHA-256 1ba1719e...) holds TOW2 S = -0.3289 s (677 picks),
the only negative S term of 11 (others +0.12 to +1.03 s). Amendment 6 uses that file for every comparator (PyOcto,
GaMMA, HARPA) and for the model (P1 arm D receives the comparators' terms, `ttmt.p1.arm_d`), so the error is shared,
but it can still bias the comparison (rule 26). Nothing registered or frozen is changed here; this card only measures.

## What runs
Script `tow2_s_term.py` (its docstring is part of this card).
1. `terms` (cloud, catalogue only; days 190-196 are the registered calibration data, not reserved). Rebuild the 22
   registered terms from the SCSN picks (wiring control: every term within 1e-3 s, same pick counts; first written
   1e-4, relaxed after the first run showed up to 6e-4 s from the E65 travel-time change, before any TOW2 figure was
   computed; far below the 0.5-1 s at stake). Then TOW2's S term
   from plausible S picks: events with a P and an S pick at TOW2 under the registered selection whose observed S - P is
   within [0.8, 1.6] times the model's (Hadley-Kanamori, catalogue depth and distance). At least 30 such picks: their
   median S residual. Fewer: the median of the other ten S terms (the registered rule for a missing term). Only this
   number changes: `terms_ridgecrest_2019_tow2fix.json`.
   Controls (rule 40): positive, the same filter moves every other station's S term by less than 0.1 s; negative,
   the filter keeps fewer than half of TOW2's S picks. A failed control stops the step.
2. `rescore` (laptop, CPU; the tuning partition lives there). Frozen a6 configurations of PyOcto and GaMMA
   (`COMPARATORS/frozen/phasenet+pyocto_a6.json`, `phasenet+gamma_a6.json`), no retuning. Registered terms must
   reproduce the frozen objective, recall T and recall C within 1e-6 (rule 26), else that method stops. Then the
   corrected file. Reported: paired difference (corrected minus registered) of recall T (n 223), recall C (n 305) and
   the objective, 95 % interval from the registered stratified block bootstrap (2000 replicates, seed 20261226,
   operating point recomputed per replicate); targets gained and lost; false detections and threshold at the
   operating point (30 per hour, so false detections are bounded by the budget in both runs).

## Reading, fixed now (rule 36; the decision is the owner's)
- Negligible: both paired intervals of the objective lie within +-0.01 (the GAIN of amendment 6). The registered
  file stays; a note is added to the card. HARPA a6 and P1 go on as registered.
- Material: an interval excludes zero with |estimate| >= 0.01. The owner decides whether an amendment replaces the
  term; the cheapest repair is to re-score each frozen configuration (PyOcto, GaMMA, HARPA) with the corrected file,
  and to repeat the 60 trials only if the ranking of trials could change.
- Otherwise (interval wider than +-0.01 around a small estimate): reported as not resolved at this sample size.
- Precedence (added after the review of e6eaf91, before the rescore): if one method reads material and the other
  negligible, material wins. Descriptive: the order of PyOcto and GaMMA by objective with each file (their frozen
  objectives differ by 0.0024, so even a negligible change can swap them); it follows from the recalls in the output.

## Known biases of the correction (descriptive, `tow2_s_ratio_desc.py`, `_out.txt`; added before the rescore)
- The plausibility filter raises S terms slightly: 9 of the other 10 stations go up by +0.01 to +0.05 s (LRL down).
- TOW2's ratio, 10/50/90 % quantiles over the 620 S picks with a P pick of the same event: 0.241 / 0.508 / 1.263. The corrected term depends on the window: +0.801 s with [0.9, 1.4] (n 159), +0.759 s with
  [0.8, 1.6] (the rule, n 202), +0.658 s with [0.7, 2.0] (n 240): it moves by more than 0.1 s across windows. Every
  window gives a positive term 1.0-1.1 s above the registered -0.329 s, so the sign of the correction is robust, its
  size within about 0.15 s is not.

## Scope
- HARPA a6 (running now) uses the same file: `corridas-portatil-eqnet2-harpa.md` section 3, `--terms
  ridgecrest=terms_ridgecrest_2019.json`. Its trials stay valid under amendment 6; whether they need re-scoring
  follows the reading above. HARPA is not stopped.
- P1: arm D gets the same terms, so the correction, if adopted, applies to the model and to the comparators at once.
- Not covered here (reviewer's list): `Cal.terms` of the +73 % fit, and the V4 common blocks of #95; owned by their
  threads.
