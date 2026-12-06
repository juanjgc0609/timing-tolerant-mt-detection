# Experiment card: M6-SPLIT-AUDIT. Known-truth audit of the S-splitting constraint (rules 39 and 40)

Stage: S1, declared 23 November 2026 before any run on its seeds (requested by the supervision thread the same
day, under the owner's rules 39 and 40). Simulation only, in the cloud, with new seeds; no real data. The result
changes none of the four records (M6-SPLIT, M6-SPLIT2, M6-SPLIT3, M6-SPLIT2b); it only locates the cause.

Context. A post hoc audit (project files `m6-split/auditoria-2026-11-23/`, seeds 998 and 999, 20 scenes) found that
`free_one_event` mis-fits under splitting. With the fix, the true-splitting oracle gave median -107 and 0 of 20 above
23.8. M6-SPLIT2c (declared, reviewed) runs the fixed constraint. This card makes the audit formal, at full size.

## Parts, readings fixed before the run
Settings: M6-CAL scenes (8 stations, SNR 12, mismatched pulses unless stated), exact slow-S delay (`gen_fix.py`),
splitting drawn per station phi ~ U[0, pi), delta ~ U[0.02, 0.2] s.

1. **Recovery with known truth.** 100 single isolated events, each with a known splitting. Estimate (phi_i,
   delta_i) with `m6split` in station mode from that event alone (one atom read by `m6.adcg_loop`, then
   `joint_refit` with splitting). Reported for mismatched pulses (the run setting) and for matched pulses.
   - Pass: delta error <= 0.02 s and phi error <= 15 degrees (modulo 180) at >= 80 % of all stations, pooled
     over the 100 events. The criterion applies to the MISMATCHED setting only (the run setting); the matched
     line is descriptive (clarification after review, before any run).
   - Descriptive only: the same rates for stations with delta >= 0.05 s, and with 10 isolated events per station
     (the arm iii setting).
2. **Negative control with oracle.** 200 single-source control scenes with splitting in the data. The splitting
   is held at its true value in both hypotheses (`mode="fixed"`, `fixed_split`), with the one-event fix on
   (`free_atom_start=True`). Count the scenes split at thr 23.8.
   - <= 12 of 200: the model does not invent pairs when it knows the truth, so the failures of the line lie in
     the estimation or in the implementation.
   - More than 12 of 200: the model invents pairs even with the truth, and the negative belongs to the model.
   - Also reported, descriptive: the same with the fix off (`free_atom_start=False`), to measure the defect at
     full size.
3. **Positive control with oracle.** 40 near pairs per dtau in 0.1, 0.25, 0.5 and 1.0 s, with splitting in the data
   and the true splitting held. Recall (LOC+T-V, both sources, thr 23.8) must be within 0.05 of arm (i) on the
   same pair scenes without splitting (no splitting in data or model, `m6.adcg_loop`). Exact counts: pass if
   100 * (hits_i - hits_oracle) < 5 * 160.

## Seeds and cost
Recovery 20261161 (its 10 isolated events 20263161; B.SEED_ISO set to 20262161, unused); controls 20261162; pairs
20261163; splitting 20261164. Smoke test on seed 999 only (recovery 6 s per event, control 9 s, pair 9 s). Each job under 2 h: part 1; part 2 with the
fix; part 2 without the fix; part 3 (oracle and arm i). Run once, after the M6-SPLIT2c jobs on the same 4 cores.

## Result (run as declared in a81f8d9; outputs unchanged)
Part 1 ran once on 24 November 2026 (numpy 2.5.3, `part1_out.txt`, 382 s). Parts 2 and 3 were run on 6 December
2026 by the supervision thread (numpy 1.26.4, the frozen requirements), which also repeated part 1
(`part1_out_rerun_numpy1264.txt`). The criterion line of part 1 is identical in both runs (167/800). The descriptive
10-event line differs by one station (99 against 98 of 800), a numerical difference between the numpy versions.

1. **Recovery with known truth: FAILS.** Mismatched pulses, one event: 167 of 800 stations (0.209) are within
   0.02 s and 15 degrees, against the pass mark of 0.80. Median errors are 0.032 s in delta and 20.9 degrees in
   phi, and delta is estimated as 0 at 19 stations. Stations with delta >= 0.05 s: 0.229.
   - Descriptive: matched pulses give 0.206, so pulse mismatch is not the cause.
   - Descriptive: with 10 isolated events the rate is worse, 0.124 (0.122 in the rerun). Delta is estimated as 0 at
     220 of 800 stations, and the median delta error is 0.050 s, although the median phi error improves to 6.4
     degrees.
2. **Negative control with oracle: 7 of 200** control scenes split [0.014, 0.071], which is <= 12. With the true
   splitting held, the model does not invent pairs. Median largest spurious gain -87.5.
   - Descriptive, fix off: 129 of 200 split [0.574, 0.711], median +166.7. This confirms the audit's defect at full
     size.
3. **Positive control with oracle: FAILS, at the edge.** The oracle resolves 137 of 160 near pairs, arm i 145 of
   160, so 8 of 160 (0.050) are lost. The rule needs 100 * 8 < 5 * 160, that is 800 < 800, which does not hold. The
   cost is at 0.10 s (24/40 against 30/40). At 0.50 s the oracle has 36/40 against 40/40.

Reading by the declared rules (rule 39):
- By part 2, the model with the true splitting does not invent pairs. The failures of M6-SPLIT2c arm iii (16/200) and
  of the earlier attempts therefore lie in the estimation of the splitting, or in the defect the audit fixed, not in
  the model.
- By part 1, the estimator does not recover the truth. That it gets worse with more data (delta set to 0 at 220
  stations with 10 events) points to a defect of the estimator, for example in the delta grid search or in
  `_iso_cost`, rather than to a limit of identifiability. This is a hypothesis, not tested.
- By part 3, even with the true splitting, the split model loses 0.05 of near-pair recall, at the edge of the
  declared tolerance. Most of the loss is at 0.1 s.
- None of the five records (M6-SPLIT, M6-SPLIT2, M6-SPLIT3, M6-SPLIT2b, M6-SPLIT2c) changes. The line is not
  recorded as negative: rule 39 requires the estimator to be diagnosed first. The next step waits for the owner's
  decision.
- Rules: 39 (known-truth audit before any negative: this card), 40 (oracle negative and positive controls, the
  recovery truth, and arm i), 14 (no threshold relaxed, including the edge case in part 3), 28 (all attempts kept).
