# Experiment card: M6-SPLIT-EST3. Known-truth audit of the 17/100 remainder of M6-SPLIT-EST2 step 1

Stage: S1, declared 25 December 2026 before any run. Asked for by the owner (7 December 2026, 01:37 UTC: "verifica
que no sea un error de implementación. Y pues ver qué se puede lograr aún así") and relayed on 25 December
("Continúa"). Simulation only, in the cloud. **No recorded result or criterion changes:** M6-SPLIT-EST2 step 1 stays
FAILED (17/100, pass mark 5) and nothing here re-scores it.

## Part 1. Is the remainder an implementation error? (`PART=ctrl`, then `PART=diag`)
Same seeds, scenes, fix flags and estimator as EST2 step 1 (recovery 20261191, splitting 20261194; 100 repetitions of
10 events, 8 stations). These seeds are spent: everything in part 1 is descriptive.

One asymmetry is suspected before running (from reading the code, a hypothesis): the truth-start fit is converged
(`converge_iso`, up to 30 rounds), while the final estimate leaves `estimate_iso_split` after a fixed number of rounds.
The step-1 check may then compare a converged fit with an unconverged one (the same family as the M6-SPLIT2b defect).

For each repetition whose final RSS is above the truth start (relative tolerance 1e-6), in this order:
- **A, convergence**: the final state, converged with its own splitting, is no longer above the truth start. Reading:
  the check compared unequal fits; not an estimator defect.
- **B, splitting**: not A, but the final state with the true splitting substituted, converged, is no longer above.
  Reading: the splitting estimate is in the wrong place (search or identifiability of the splitting).
- **C, nuisance basin**: neither. Reading: block times or tensors sit in another basin. Reported with the largest
  |T - T_true| in samples (beyond 24 = outside the re-acquisition range).

Controls (rule 40), run first on 5 repetitions; part 1 counts only if both pass:
- Negative: the truth-start fit classified against itself must be "not worse".
- Positive: the truth-start fit with one P block time moved by +40 samples (beyond +-24), converged with the 2-sample
  bound, must be classed C with largest time error >= 38 samples.

Declared readings: if A covers at least 12 of the 17, the step-1 check had a measurement asymmetry (rule 39) and the
remainder is not an estimator defect. A corrected check (final state converged before comparing) would be a new
criterion: it goes to the owner and, if approved, is measured on new seeds (rule 16), never re-scored on these. If B
or C dominate, the remainder is a search or identifiability limit; its size, its link to splitting recovery, and the
times involved are reported.

## Part 2. What arm iii gives anyway (exploratory, declared now, run only after part 1 and its review)
The owner asked what can be achieved even with the remainder. Arm iii of M6-SPLIT2c with `joint_ts=True`, once, on new
seeds (to be fixed in the commit that adds the run script, before its run), with the M6-SPLIT2c measures: false splits
of 200 controls with the Clopper-Pearson interval (limit 12/200 recorded for reference), near-pair recall against arm
i with its interval, AUC. **Labelled exploratory**: by the decision of EST2 it is not the declared arm iii attempt and
cannot pass any gate; it gives the effect size the owner decides on (rule 36). Cost about 2 h on 4 cores, justified
only after part 1 says whether a cheaper fix comes first.

## Runs
`PART=ctrl python run.py > ctrl_out.txt`, then `PART=diag python run.py > diag_out.txt` (about 40 min, 4 cores).
Each once.

Rules: 14 (no criterion changed), 16 (spent seeds descriptive; new seeds for anything confirmatory), 21, 28 (attempt
in the ledger), 36, 39, 40, 43.

## Result of the controls (`PART=ctrl`, run once, 25 December 2026; `ctrl_out.txt` unchanged)
- Negative: "not worse" in 5 of 5: **passes**.
- Positive: class C in 5 of 5, but tmax 37.2 < 38 in repetition 4: **FAILS as written** (the rule needs both).
- **By this card ("part 1 counts only if both pass"), part 1 is recorded but read as DESCRIPTIVE only.** Making it
  count would need a corrected positive control, declared with its reason and approved by the owner, run before
  part 1 (review of f9f5ffe).
- Why 37.2 (`diag/why_372.py`, `_out.txt`): the bound is fixed. The anchor stays at truth-start T + 40 across
  rounds ("anchor moved: 0.0"), and the block ends at the bound edge, -2.0 samples. The truth-start T of that block
  was itself -0.77 from the true time, and tmax is measured against the TRUE time: 40 - 0.77 - 2.0 = 37.23. The mark
  should have been 36 (40 minus the two 2-sample bounds); the error is in the mark (learning register), not in the
  bound. Reading C ("beyond 24 = outside the re-acquisition range") is unaffected: the bound does not drift.
- The first `PART=diag` run (started 25 December) was cut with no output; it is repeated unchanged.

## Result of part 1 (`PART=diag`, second start, run once, 26 December 2026; `diag_out.txt` unchanged; 2355 s) — DESCRIPTIVE ONLY
(The positive control failed as written, so these numbers do not count as part 1; see above.)
- Reproduction: 17/100 above the truth start, as EST2 step 1.
- Classes: **A convergence 0, B splitting 0, C nuisance basin 17.** Converging the final state with its own splitting
  changes nothing (still 17/100; median gap -219.6 as in EST2); substituting the true splitting does not remove the
  gap in any of the 17 (it lowers it in 4 and raises it in 13).
- In the 17, the splitting is recovered at 7 or 8 of 8 stations; overall 771/800 = 0.964, as EST2.
- The 17 have block times far from the truth: largest error 22.7 to 46.5 samples (1.4-2.9 s), above 24 samples in
  16 of 17, and 19 to 34 blocks more than 2 samples off (the truth start: at most 2.0).
- Description (the declared branch "B or C dominate" applies): in all 17 the gap stays after converging the final
  state and after substituting the true splitting, while block times sit 1.4-2.9 s from the truth (16 of 17 beyond
  the +-24-sample re-acquisition) and the splitting is recovered at 7-8 of 8 stations. Hypotheses, not tested here:
  (i) the gap comes from gross onset misreads of block times rather than from the splitting estimator; (ii) it is
  related to the seed-time defect of P1-ARM-S-AUDIT (#90); (iii) a wider or candidate-based re-acquisition would
  remove most of the 17. Testing any of them is a new card with its own test and new seeds.
- Part 2 (exploratory arm iii) is still not run: it waits for the review of this result.
