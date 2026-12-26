# ARM-S-EGF — recalibrate arm S on real-EGF semisynthetic scenes (DRAFT, 26 December 2026; nothing run)

Replaces stages B and C of `cal_card.md` (not run). Reason, measured (`cal_card.md`, "Real pulse mismatch"): on
the R0 EGF tune events the 2 Hz kernel pulse leaves a median 0.83 of the energy unexplained against 0.095 for the
Ricker generator at s = 1 (s_eff > 3); real pulses sit near 3.3-3.7 Hz with coda. Thresholds calibrated on the
Ricker generator therefore do not transfer to P1, whose targets are reinjected real EGF waveforms. Needs: review,
then owner approval (rule 14: replaces a declared plan after seeing data).

## Data (rules 16, 35)
- Sources: the **v3 half** of the D-3 Ridgecrest isolated events (PR #94, `isolated_events.tsv`, column split = v3,
  1,225 events, analyst picks, days 206-219; no overlap with R0, the reserved windows, M2-GP or the EQNet2 test
  window). The gcal half stays whole for GCAL. The v3 half has served its use (the V-3 repeat may not be run
  again) and was read only for the generator check, never for any arm-S choice; so it is development data for
  arm S. The R0 EGF sources that P1 reinjects are not used. Allocation written in `docs/DATA_USE_LEDGER.md` before
  any read, and the GCAL and realism threads told.
- Split by source event, fixed now: u = first 8 bytes LE of sha256(f"{scsn_id}|arm-s-v1") / 2^64; u < 0.5 ->
  `cal`, else `conf` (592 and 633 events; all have snr_med > 5). Every scene of a source stays on its side.
- Noise: noise-role blocks of the same day files, at least 60 s from any catalogued origin; noise blocks are also
  split by the same salt on their start time, so cal and conf share no noise sample.
- SNR: injections only at card SNR > 5, because the injected-SNR generator still fails V-3 at SNR <= 5 (realism
  thread). Results are reported in SNR strata (5-10, 10-20, > 20).

## Scenes (same builder as P1: `ttmt.synth.inject.realise` on real waveforms)
- C1: one real source, real noise. C3: target + a second real source overlapping in time (dtau 0.1-1 s) at another
  position + an isolated source. Pairs (recall): two distinct sources, dtau 0.10 / 0.25 / 0.50 / 1.00 s.
- Within a class each source is the target of at most one scene, so the unit is the source event and the scenes of
  a class are independent. A source may be the target in C1 and in C3 and serve as neighbour or pair partner
  (the classes are separate tests; this dependence across classes is accepted and stated).
- Arm S as in `ttmt.p1.arm_s` with the A6p solver (variable projection + reacquire + polish). Search truth = the
  analyst picks shifted to the injection times.

## Arms
- Kernel K2 (2 Hz, as now) and kernel Kf (Ricker at the median best-fit frequency of the `cal` sources, measured
  on `cal` only, rounded to 0.25 Hz). The one-event null admits pulse + coda in both: per station, the EGF-shaped
  alternative = the free-shape null with r, r', r'' (A2 columns) on the chosen kernel. Two arms only (rule 28).

## Stage 1, calibration (`cal` sources only)
- Per arm: thr = the larger of the per-class 95th percentiles of the null gain over C1 and C3 scenes (400 sources
  each, from `cal`). Arm choice: the higher pooled pair recall at its own thr (160 pairs, 40 per dtau); tie -> K2.
- Search check (from the proposal in `cal_card.md`, unchanged): per scene both fits <= the fit started at the truth
  + 1.0; 400 C3 scenes from `cal`; pass with at most 6 failures (f0 0.01, f1 0.03). Noise-free check: 40 scenes,
  0 splits, relative RSS < 1e-8 (Ricker-free here: the EGF waveform itself with zero noise).

## Stage 2, confirmation (`conf` sources only, once)
- False splits: C1 and C3, 400 sources each; target 0.05, pass if the 95 % CP upper bound <= 0.10 in both (k <= 28
  of 400). Power (rule 30), on sources: P(pass) 0.97 / 0.83 / 0.55 at true rates 0.05 / 0.06 / 0.07.
- Pair recall (positive control): 40 pairs per dtau; marks 0.55 / 0.70 / 0.90 / 0.90 (control 3 marks). Largest
  acceptable loss against arm S without the move step: reported, owner decides (it has no earlier reference on
  real waveforms).
- Three outcomes (rule 36): pass; near (bound in (0.10, 0.13]) with effect on recall -> owner; clear fail.
- Needs 400 distinct `conf` targets per class (633 available); `cal` likewise (592).

## Cost (rule 10)
Waveforms: only the events' 150 s windows, cut from the scedc-pds day files day by day and the day files deleted
after cutting (14 days x 11 stations). Small test first: 20 `cal` sources end to end.

## Alternative for the owner
Start P1 with arm D only and close arm S afterwards (arm S then enters as a P1 amendment).
