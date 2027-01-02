# DRIFT-0: do station timing terms drift within an aftershock sequence? (exploratory)

- Status: exploratory, development data only (D-3 Ridgecrest metadata already used by V-3 and GCAL: analyst picks
  and catalogue in `data/manifests/d3_ridgecrest_2019/`). No waveform, no reserved window. Changes nothing in P1,
  the SAP or the preregistration. Part of the proposal "Adaptación a cambios del entorno" (owner's request of
  1 January 2027); the owner decides what, if anything, enters the plan.
- Rule written before any computation: `rule_before_run.md` (Spanish, sha256
  023d89ff27cd822979ebb120d80ed4a0a3486571b07ea7abefc862f0d806d7cf, 2027-01-01 22:27 UTC).
- Addendum 1, declared AFTER seeing the first run (rule 14): `addendum1.md`. The registered positive control used
  CLC P, but CLC has no data on days 213-219 (the whole second period), so CLC is "insufficient" and the control
  **fails by design**. The addendum adds a control on cells with data in both periods (+0.10 s on JRC2 P and SLA S);
  the Q1 rule itself is unchanged. The first run is kept as it came out.
- Reproduce (numpy only; run here with Python 3.13, numpy 2.5.3; outputs byte-identical to the first run):
  `python experiments/exploratory/DRIFT-0/drift0.py . experiments/exploratory/DRIFT-0/drift0_out.json > .../drift0_out.txt`
  and `python experiments/exploratory/DRIFT-0/drift0_addendum1.py . > .../drift0_addendum1_out.txt`.
  Seed 20270101 (day bootstrap, B = 2000); permutation p exact over the 3,432 assignments of 7 of 14 days.

## Results (`drift0_out.txt`, `drift0_addendum1_out.txt`)

- Q1 (travel time given geometry, week 2 vs week 1, per station and phase): **no cell flagged by the rule**
  (Holm < 0.05 and |delta| >= 0.05 s) among the 20 evaluable cells (CLC out: down in week 2). SLA S is
  -0.055 [-0.099, -0.010] s (unadjusted p 0.030, Holm 0.61): it does not survive Holm.
- Negative control (even vs odd day): 0 of 22 flagged. CLC's bootstrap interval is NaN there (some day resamples
  leave no data for one label); cosmetic, the permutation p is defined.
- Positive controls: MPM P +0.05 injected -> +0.0446 [+0.027, +0.061], Holm p 0.035, **not flagged** (|delta| < 0.05);
  addendum JRC2 P +0.10 -> +0.113 [+0.087, +0.138], flagged; SLA S +0.10 -> +0.045 (its own baseline is -0.055),
  Holm p 1.0, not flagged.
- Power (review of 1 January 2027): a real drift of exactly 0.05 s in one of the best P cells is flagged roughly half
  the time (the estimate must reach 0.05); the rule has real power only for drifts of about 0.05 s or more in the
  data-rich P cells (JRC2, MPM, SRT, TOW2, WRC2, LRL). The S cells and CCC P do not rule out 0.05 s drifts.
- Q2 (inputs and prior, week 2 / week 1, day bootstrap): events per day 0.601 [0.507, 0.727]; median magnitude
  1.080 [1.008, 1.133]; median snr_med 1.132 [1.052, 1.217]; median n_sta 0.909; depth and distance to the centre
  include 1.
- Q3 (collection): CLC has no P pick on days 213-218 and 16 % on 219 (missing day files).

## Reading (and its limits)

One network, one sequence, one jump between two consecutive weeks, timing only (no amplitudes or gains), analyst
picks as truth. "No cell flagged" is not "no drift": it bounds drifts of about 0.05 s or more in the data-rich P
cells only. That a static calibration is close to optimal within a sequence is a **hypothesis**, closed only by a
prequential test with injected drifts and a new block (ADAPT-1 in the proposal). What did change is measured: event
rate, input mix (SNR, magnitude) and station availability.
