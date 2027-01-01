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
  arm S. V-3 read the waveforms of 847 of the 1,225 events (PhaseNet picks and SNR, runs of 25 and 26 December;
  generator check only, nothing of arm S tuned on them); the other 378 were never read. V4-GEN-FIX (realism thread, 26 December) will read the 398 v3 events with
  snr_med >= 32 as sources, read-only, tuning nothing; shared read use, stated. The declared Ridgecrest
  extension 08-08 to 08-22 is set aside for generator validation and is not used. The lists depend on PR #94
  (reviewed at c024713, not merged): nothing is read before it is merged (rule 21). The R0 EGF sources that P1
  reinjects are not used. Allocation written in `docs/DATA_USE_LEDGER.md` before
  any read, and the GCAL and realism threads told.
- Exclusions, closed now (rule 16): the gcal half whole (it holds GCAL's 150 `confirm_ext` events, seed
  20261229, and any later GCAL sample); the R0 EGF sources (another day, not in D-3 anyway). Nothing else in the
  v3 half is declared for any use as of 26 December 2026, so no event of it is excluded. The list is the v3 rows of
  `isolated_events.tsv` at sha256 88add3d4...cdfe2; it does not change after this card.
- Split by source event, fixed now: u = first 8 bytes LE of sha256(f"{scsn_id}|arm-s-v1") / 2^64; u < 0.5 ->
  `cal`, else `conf` (592 and 633 events; all have snr_med > 5). Every scene of a source stays on its side.
- Noise: noise-role blocks of the same day files, at least 60 s from any catalogued origin; noise blocks are also
  split by the same salt on their start time, so cal and conf share no noise sample.
- SNR and the V-3 failure (rules 14, 36): V-3 ended in Falla (review of 81448ff: P picks at SNR <= 5 differ by
  -0.183 against a tolerance of 0.10), and that review wrote that with Falla the injection generator counts as
  "simulation only" and that using it at SNR > 5 needs the owner's decision and a card that declares the residual
  deficit by stratum. This card asks for that decision. Declared deficit: the injected scenes give a pick rate 1 to
  5 points below real in the SNR 5-15 strata (V-3 report). Injections only at card SNR > 5; results in SNR strata
  (5-10, 10-20, > 20). **Depends on the owner's decision on the generator.**

## Scenes (same builder as P1: `ttmt.synth.inject.realise` on real waveforms)
- C1: one real source, real noise. C3: target + a second real source overlapping in time (dtau 0.1-1 s) at another
  position + an isolated source. Pairs (recall): two distinct sources, dtau 0.10 / 0.25 / 0.50 / 1.00 s.
- Neighbours, overlapping seconds and pair partners come from the same half as the target (`cal` or `conf`).
- Source counts (review item 2): a C1 scene uses 1 source, a C3 scene 3 (target, overlapping second, isolated), a
  pair 2. Within a class, each source is the target of at most one scene; in C3 every source appears at most twice
  over all roles (400 x 3 = 1,200 <= 2 x 633 in `conf`; in `cal` C3 has 390 scenes, 1,170 <= 2 x 592); pairs use
  320 distinct sources. Classes are separate tests and may reuse sources across classes (stated).
- Because C3 sources repeat, C3 scenes are not fully independent: the pass rule uses the CP bound on scenes, and a
  bootstrap clustered by source is reported beside it: 2000 draws (seed 20261228), each draw resamples the class's
  distinct sources with replacement and keeps every scene once per drawn copy of each of its sources (a scene
  with 3 sources enters once per copy of each), and the 97.5 % percentile of the false-split rate is the bound. If the
  clustered 97.5 % bound is above 0.10 while CP passes, the outcome is "near" and goes to the owner.
- Arm S as in `ttmt.p1.arm_s` with the A6p solver (variable projection + reacquire + polish). Search truth = the
  analyst picks shifted to the injection times.

## Arms (four, all reported; rule 28)
- Kernel K2 (2 Hz, as now) or Kf (Ricker at the median best-fit frequency of the `cal` sources, measured on `cal`
  only, rounded to 0.25 Hz), crossed with the one-event null as now (`free_one_event_joint`, shape off) or the
  shape null (r, r', r'' per pulse, A2). The shape null is the design change of the draft ADR-0015 (not approved,
  rule 20): arms with it can be chosen only if the owner approves ADR-0015 with this card; otherwise only the two
  arms without it are eligible.

## Stage 1, calibration (`cal` sources only)
- Per arm: thr = the larger of the per-class 95th percentiles of the null gain over C1 (400) and C3 (390) `cal`
  scenes, and never below 23.8 (the floor of `cal_card.md` is kept, not changed). Arm choice: the higher pooled pair recall at its own thr (160 pairs, 40 per dtau); tie -> K2.
- Search check (from the proposal in `cal_card.md`, unchanged): per scene both fits <= the fit started at the truth
  + 1.0, the truth being the analyst picks shifted to the injection times; 400 C3 `cal` scenes (390 here: pass
  with at most 6 failures, same f0 0.01 and f1 0.03). This is the only exactness question that real EGFs can
  answer: an EGF is not representable by the Ricker kernel (that is the s_eff > 3 result) and carries its own noise.
- Exactness check (review item 1): on pulses made with the arm's own kernel, as in `cal_card.md`: 40 clean-snapped
  C3 kernel scenes with no noise; 0 splits and relative RSS < 1e-8.
- Stop rule (review item 7): if the search check or the exactness check fails for an arm, that arm is not
  calibrated or confirmed; if it fails for all eligible arms, nothing is confirmed and the result goes back to the
  owner. The A6p solver has not yet passed the search check anywhere.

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

## Owner decision (26 December 2026, 05:36 UTC, card "¿Cómo sigo con el brazo S, ahora que el pulso real no es Ricker?")
Chose "Recalibrar con EGF reales y ADR-0015": approves this card in place of stages B and C of `cal_card.md`, the
injection generator at SNR > 5 despite the V-3 Falla (deficit declared by stratum), and the shape null of ADR-0015
(all four arms eligible). Nothing is read before PR #94 is merged (rule 21).

## Smoke test (declared 26 December 2026 before its run; descriptive, chooses nothing; `egf_smoke.py`)
`cal` sources of one day only (2019-07-28, the day with most of the 20 lowest-u `cal` sources): the 20 lowest-u
sources of that day as targets, the next ones as seconds, isolated sources and pair partners. K = 8 stations (the
first 8 of the 11, in their fixed order, with complete data for the sources used), as P1's k = 8 records. Quiet
150 s noise windows of the same day (no D-3 origin within 60 s), drawn with seed 20261230, never reused. Injection
as V-3's inj arm (EGF [t - 5, t + 35] tapered, scale 1, sub-sample shift); target origin at 60 s, C3 second at
60 s + U[0.1, 1] s, isolated at 75 s; 8 pairs (2 per dtau). Comparator seeds = the true sources (pairs: one seed at
the first member). PhaseNet original (sha 184dd85b...) on each injected record. Arms K2-null and K2-A2, both with
the A6p solver. Reports: splits and gain quantiles per class, pair splits, seconds per test. Kf and the search
check are not in the smoke test. Its figures are not used for any threshold.

### Smoke test result (run once; `egf_smoke_out.txt` unchanged; descriptive)
Plumbing works end to end (D-3 day files, quiet noise, injection, PhaseNet, arm S with A6p): 7-23 s per test.
Stations CCC, CLC, JRC2, LRL, MPM, SLA, SRT, TOW2; 233 quiet complete noise windows that day.
| arm | C1 splits | C1 gain median / 95th pct | C3 splits | C3 gain median / 95th pct | pair splits |
|:--|:--|:--|:--|:--|:--|
| K2-null | 3/20 | -7,352 / +46,183 | 0/20 | -72,913 / -1,685 | 0/8 |
| K2-A2 | 0/20 | -76,363 / -5,701 | 0/20 | -158,272 / -7,017 | 0/8 |
Reading (descriptive, 20 targets, 8 pairs): on real waveforms the gain is dominated by the gap in flexibility
between the one-event alternative (free pulse per station) and the two-event lattice fit with the kernel: gains
run from -10^4 to -3 x 10^8 and scale with the signal energy, and no pair at any dtau has a positive gain in either
arm (0/8). A threshold that controls false splits (C1 95th percentile +46,183 for K2-null) would leave pair recall
near 0. As declared, stage 1 would calibrate a threshold that cannot separate pairs. **Stage 1 is not run**; the
result goes back to the owner (stop rule, in spirit: the smoke test shows the declared calibration cannot work).
Hypothesis for the cause (to test with known truth, rule 39): the two hypotheses are not in the same model class
on real waveforms; a same-class comparison (one free pulse against two free pulses per station, with the times
tied across stations by the lattice) would remove the kernel misfit from the gain.

### Known-truth audit of the smoke result (declared 26 December 2026 before its run; rule 39; descriptive)
Same 8 pairs (same day, seed, noise windows and injections; `egf_smoke.py audit`). Both members seeded at their
true source and origin, two-event fit as arm S (joint refit, A6p), against the one-event alternative of the first
member (plain and A2). Reported per pair: total energy, rss of the oracle two-event fit, rss of the one-event
alternatives, and the oracle gains. Reading: if the oracle gains are also negative and of the same size, the cause
is the model class (the lattice-kernel two-event fit explains real waveforms worse than one free pulse per station
even at the truth), not the search; if they are positive, the search or the seeding is at fault.

### Result of the known-truth audit (run once; `egf_audit_out.txt` unchanged)
With both members seeded at the truth, the oracle two-event fit still explains only 8-41 % of the window energy,
and the oracle gain is negative in 5 of 8 pairs with the plain null (-12,523 to -58,136,097) and in 7 of 8 with
A2. The search is not the cause: the lattice-kernel two-event model fits real waveforms worse than one free pulse
per station even at the truth. Reading as declared: model class.

### Development on the same 8 pairs and 8 C1 scenes (declared 26 December 2026 before its run; rule 28; no
performance figure, nothing chosen for the cards)
Domain: the 16 Hz front end before the matched filter (`cal_realmismatch.prep`), each station scaled by the noise
sd of the first 50 s of the record; window from 1 s before the earliest predicted P to 3 s after the latest
predicted S of the sources in the hypothesis. Times tied to the lattice: per source, station and phase, the
predicted arrival (`pred_model`, true origin and location) +- 2 samples.
- D0, noise-free control (implementation check): the same scenes without added noise; pulse = the true EGF
  waveforms themselves (per component free amplitude). H2 = both EGFs at their true times, H1 = one of the two EGFs
  (the better) with free time +- 1 s per station. Reading: gain > 0 in all 8 pairs -> the comparison code is
  right and the kernel is the problem; gain <= 0 in any pair -> implementation error, stop.
- D1, same-class Ricker family: per source, station and phase, a pulse Ricker(2 k Hz) rotated by phi with a free
  3-vector amplitude; k in 9 values on [0.6, 2.6] (log), phi in 7 values on [-90, 90) deg, time on the tied
  +- 2 samples. H1: one source (the first member); H2: both sources (true positions and origins); coordinate
  descent over the pulses (3 sweeps). Gain = RSS(H1) - RSS(H2), with the noisy scenes. Reported per scene; C1
  scenes have H2's second source at the C1 target's position shifted by the median pair dtau (0.375 s), as a
  same-class null.
- S, synthetic known-truth control of D1, run FIRST (review addendum 3 item B): the same stations, the 8 pairs'
  source positions, origins and dtau, but pulses drawn from the D1 family (k, phi uniform on the grids' ranges,
  random 3-vector amplitudes) plus white noise at peak SNR 10: S+ with both sources, S- with the first only (4
  noise draws each, 32 + 32 scenes). Reading: D1 code works if every S+ gain exceeds the largest S- gain; otherwise
  D1 is not run on real scenes.
Variants tried are all listed in the output (rule 28). Script `diag/egf_sameclass.py`.

Note (review addendum 3 item A): the smoke test's "quiet" noise windows exclude only the D-3 isolated origins, so
they can hold other catalogued aftershocks. Checked post hoc (`diag/egf_noise_catalogue_out.txt`; 572 catalogued
origins that day within 100 km): 20 of the 48 windows hold at least one catalogued origin, but none of the 3
K2-null C1 splits has one inside its window (one has an origin within 60 s of it), so catalogued aftershocks do
not explain them.

### Result of the development (run once each; `diag/egf_sameclass_out.txt`, `diag/egf_sameclass_c1_out.txt`)
- S (synthetic known truth): PASS. S+ gains min 3,669 (median 4,445), S- max 189 (median 147).
- D0 (noise-free, the real EGFs as pulses): gain > 0 in 8/8 pairs (0.002 to 0.282 of the energy). The comparison
  code is right; with the true waveform as the pulse, two events beat one.
- D1 (Ricker family, times tied, real scenes): gain > 0 in 8/8 pairs (2,130 to 7.4 x 10^7). The declared C1
  null was omitted from the first output and run afterwards, unchanged in design (8 C1 smoke scenes, second
  source 0.375 s after the target): gains 479 to 486,726, i.e. 0.02 to 0.37 of the scene energy, all positive.
Reading (development, 8 + 8 scenes): a same-class pulse comparison removes the model-class gap, but a single real
event also gains a lot from a second pulse, because its coda is not one pulse. Neither the lattice-kernel test nor
the same-class Ricker test separates a second event from coda on real waveforms. Only a model whose pulse is the
event's own waveform (D0) does. A test usable in P1 would need empirical templates (for example the waveform of a
nearby catalogued event as the pulse in both hypotheses), which is a new line of work. Variants tried in this
development: D0, D1 (one Ricker family), plus the C1 null; S as control (rule 28).

### Addendum (declared 26 December 2026 before its run; review addendum 4; development, 8 + 8 scenes)
- A: the D1 pair gains as a fraction of the scene energy, same scenes and code (`egf_sameclass.py W pairs_frac`),
  set beside the C1 null fractions (0.02-0.37).
- B: a null for D0: each pair's first EGF alone, noise-free; H2 = that EGF plus the same EGF 0.375 s later (per
  component amplitudes), H1 = the single EGF with free shift. Reading written now: the gain / energy must be within
  +-0.001 of 0 in all 8 (H1 is exact), so D0's positive gains (0.002-0.282) come from the second event; if any null
  exceeds the smallest pair gain (0.002), D0 does not separate either.

### Result of the addendum (run once; `diag/egf_sameclass_addendum_out.txt`)
- A: D1 pair gains as energy fractions 0.008-0.156 (median 0.041; 8 pairs); C1 null fractions from
  `egf_sameclass_c1_out.txt` 0.015-0.366 (median 0.035; 8 scenes). The two ranges overlap almost entirely: the
  same-class Ricker test does not separate pairs from single events on these scenes (development, n 8 + 8).
- B (noise-free; this null could not fail, so it checks the code, not the separation): D0 null gain / energy 0.00000 in all 8 (reading as declared: within +-0.001), against 0.002-0.282 for the
  pairs: with the event's own waveform as the pulse, the comparison separates (development; D0 uses the true
  waveforms, which real data do not give).
What a usable test would need (hypothesis, to be tested): templates taken from other catalogued events near each
source (the empirical Green's functions of neighbours, not the event itself), used as the pulse in both
hypotheses. The next development step would be D2: D0 with each source's EGF replaced by the EGF of its nearest
other `cal` event, with noise, against the same null.

### D2, minimal design (proposal, NOT approved; a new line the owner decides)
Neighbour templates: per source, the pulse at each station is the recorded waveform of the nearest other `cal`
D-3 event (within 3 km; never the event itself), used in both hypotheses with per-component amplitudes and times
tied to the lattice (+-2 samples). Real noise (the quiet windows, with the catalogue check). Nulls: C1 scenes read
with the same neighbour templates. Rule fixed before any run: separation if every pair gain fraction exceeds the
95th percentile of the C1 null fractions on a development set, then a declared confirmation on `conf`. Synthetic
known-truth control first: pairs and singles built from neighbour templates themselves (the template is exact),
where pairs must beat every single.

## Owner decision (26 December 2026, 11:18 UTC, card "¿Cómo sigo con el brazo S, si con ondas reales no separa pares?")
Chose "P1 solo con el brazo D y probar D2": P1 is amended to run without arm S (the claim of separating pairs
hidden in a comparator detection is dropped from P1); D2 (neighbour templates) is explored in parallel, with the
minimal design above, synthetic control first, rule fixed before any run.

## D2, declared design (26 December 2026, after the owner's decision, before any run; development, `cal` only)
- Templates: for a source e, its template is the recorded window [t - 5, t + 35] s of the nearest other `cal`
  D-3 event (epicentre and depth distance) within 3 km, never e itself nor any source of the same scene;
  sources without such a neighbour are reported and left out. Domain as D1 (16 Hz front end before the matched
  filter, per-station noise sd from the first 50 s).
- Model per station: each source contributes its template shifted so that the template's predicted P time (its
  own location) falls on the source's predicted P time, +- 2 samples, with one free amplitude per component.
  H1: the scene's first source; H2: all sources of the hypothesis (pairs: both members; C1 null: the target and
  a second copy of its own template 0.375 s later, the D1 null rule). Gain fraction = (RSS1 - RSS2) / energy.
- Scenes: the smoke test's 20 C1 targets and 8 pairs (same noise windows and injections; seen before only by
  arm S, never by D2); day 2019-07-28.
- Synthetic known-truth control, first: the same scenes rebuilt with each source's signal replaced by its own
  template (so the model is exact) plus the same real noise. Pass: every pair fraction above the largest C1
  fraction. If it fails, the real scenes are not read.
- Rule, fixed now: D2 separates on these scenes if every pair fraction exceeds the 95th percentile of the 20 C1
  fractions; separation in at least 6 of 8 pairs is "near" (owner decides); fewer is a fail. A pass only earns a
  declared confirmation on new `cal` days (power on sources written before it), never a P1 claim by itself.
- Variants: one (rule 28); any later variant is declared before its run.
Script `diag/egf_d2.py`; outputs `diag/egf_d2_out.txt`.

### D2 changes after review addendum 6 (declared before any run)
- A: the C1 null's second source uses the template of the target's SECOND nearest neighbour (within 3 km, not the
  first neighbour, not the target, not in the scene), 0.375 s later; never a copy of the same template. Same in the
  synthetic control (C1 signal = first neighbour's template only). C1 targets without two neighbours are left out.
- B: P and S aligned separately: each template is cut at 0.3 s before its predicted S into a P part and an S part;
  each part is placed at the source's own predicted P or S time (+- 2 samples, searched separately) with its own
  per-component amplitudes.
- C: with 20 nulls and 8 pairs, the result holds only for these scenes; power and sample size go in the declared
  confirmation, written before it.

### D2 changes after review addendum 7 (declared before any run)
- E: the one-source hypothesis is the best single source, for pairs and nulls: RSS1 = min over the two H2 sources
  of the fit with that source alone.
- F: in the synthetic control each template is scaled per station to the front-end energy of the real EGF it
  stands for (the scene's source), so the control has the real scenes' amplitudes.
- Minimum usable nulls: 15 of 20; with fewer, no reading. Scenes left out for lack of neighbours are counted.

### D2 first run stopped (implementation, before any reading; `diag/egf_d2_out_v1.txt`)
The first run drew neighbour templates only from the `cal` sources of 2019-07-28, while the card declares the
pool as all `cal` D-3 events. With that narrower pool 8 of 20 C1 targets lacked two neighbours within 3 km (and
one pair a neighbour), so the 15-null minimum stopped it before the synthetic control; nothing was read. The code
now uses the declared pool (all 14 days, day files fetched for the neighbours only). Rerun unchanged otherwise.
Second stop (`diag/egf_d2_out_v2.txt`, again before the synthetic control; nothing read): with the full pool, the
nearest neighbour often falls on a day or station where a day file is missing (CLC on days 213-215, others), and
the code then gave up on the source instead of taking the next one. Fixed to the reading of the card that can be
applied: the nearest neighbours within 3 km that have complete data at the 8 stations (at most 50 tried).

### D2 result (run once; `diag/egf_d2_out.txt` unchanged)
No scene left out. Synthetic control (exact templates, real noise, real amplitudes): C1 null fractions n 20,
max 0.0275 (p95 0.0213); pair fractions 0.0010-0.4106, only 4 of 8 above the largest null. **The control FAILS as
written, so the real scenes were not read** (D2 as declared ends here).
Diagnosis (post hoc, descriptive; `diag/egf_d2_diag_out.txt`): the four failing pairs are those whose weaker member
carries 0.05 % to 11 % of the stronger one's front-end energy (magnitude gaps 0.5-1.45); the four passing pairs have
ratios 0.30-0.71. The statistic divides by the scene energy, so a weak second event can never reach the null's
level, even with exact templates. The failure is in the statistic's normalisation and in the uncontrolled
magnitude ratio of the smoke pairs, not in the templates (the passing pairs gain 0.13-0.41 against a null max of
0.03).
Possible D2b (proposal, NOT run; needs review): the same fit with the gain in noise units (the data are already
divided by the noise sd, so RSS1 - RSS2 is a chi-square-like quantity) against the C1 nulls in the same units, and
the pairs reported by energy-ratio stratum; or pairs drawn with a controlled magnitude gap. A weak member under a
strong one may be undetectable by any method: that is a limit to state, not a defect to tune away.

## D2b, declared design (26 December 2026, before any run; post hoc change after D2's control failed; the LAST attempt of this line: if its synthetic control fails, it is recorded and goes back to the owner)
- New scenes, never used: `cal` sources of 2019-07-26 (75 events), noise windows of that day (quiet as in the smoke
  test, catalogue not checked; seed 20270101). Templates and fit exactly as D2 (nearest usable neighbours within
  3 km from all `cal` events, P and S parts aligned separately, best single source in H1).
- Statistic: G = RSS1 - RSS2 in noise units (data divided by the per-station noise sd), not divided by energy.
- Pairs: drawn with the seed from the day's sources (strong, weak), dtau cycling 0.10/0.25/0.50/1.00 s, kept by the
  weak/strong front-end energy ratio into four strata until 8 each: [0.3, 1], [0.1, 0.3), [0.03, 0.1), [0, 0.03);
  each source in at most two pairs.
- Nulls: 40 C1 scenes (targets drawn with the seed among the day's sources, each once), H2 = second-nearest
  neighbour 0.375 s later (D2 rule). Because template residuals grow with the event's energy, nulls are split at
  the median of their scene energy in noise units into two SNR strata (20 each, strong events included); the
  threshold of a stratum is its null 95th percentile; a pair is read against the stratum of its own scene energy.
- Synthetic control (run first; exact templates, real noise, real amplitudes): pass if 8/8 pairs are detected in
  the [0.3, 1] stratum and at least 6/8 in [0.1, 0.3). The smallest ratio stratum with at least 6/8 detected is
  reported as the minimum detectable energy ratio even with exact templates (the bound on any claim).
- Real scenes, only if the control passes: thresholds from the real nulls; D2b separates if at least 6/8 pairs of
  the [0.3, 1] stratum are detected, "near" at 4-5, fails below 4; other strata reported. The false-split rate is
  5 % by construction on these nulls and is not an independent measure (it goes to a confirmation).
Script `diag/egf_d2b.py`; output `diag/egf_d2b_out.txt`.

### D2b changes after review addendum 9 (declared before any run)
- A: noise windows exclude every SCSN origin of the day (all phase files of 2019-07-26, any distance), within
  60 s of the window, not only the D-3 isolated origins.
- B: if a ratio stratum gets fewer than 8 pairs after 20,000 draws, its n is reported and the rules use fractions:
  synthetic control passes if every pair of [0.3, 1] is detected and at least 75 % of [0.1, 0.3); the real rule
  is >= 75 % in [0.3, 1] (separates), 50-74 % (near), below 50 % (fails). A stratum with fewer than 4 pairs is
  reported but not read; if [0.3, 1] or [0.1, 0.3) has fewer than 4, there is no reading.

### D2b changes after review addendum 10 (declared before any run)
- C: the energy used for the ratio strata is the signal energy only: per station, the front-end EGF window from
  0.5 s before the predicted P to 3 s after the predicted S, minus (number of samples) x (noise variance from the
  EGF window before predicted P - 0.5 s), clipped at 0, summed over stations.
- At least 72 quiet windows (40 nulls + 32 pairs) or the run stops; at least 15 usable nulls in each SNR stratum or
  no reading.
- (review addendum 11) Draws whose two signal energies are both 0 are skipped and counted. The synthetic
  control scales each template per station to the energy of the WHOLE front-end EGF window (as D2), not to the
  signal-only energy used for the strata.

### D2b run stopped by its own rule (`diag/egf_d2b_out.txt`; nothing fitted, nothing read)
2019-07-26 has 687 SCSN origins; excluding all of them leaves 65 quiet complete windows, fewer than the declared
72. Stopped as declared. Proposal (needs review before any change): take the first day, in the order 07-29, 07-30,
07-27, 07-25 (days with at least 40 `cal` sources, never used by arm S), that has at least 72 quiet windows, the
check made from the phase files and day-file completeness only.
Day choice approved (review addendum 13): the output logs usable sources and quiet windows of every day tried; if
none of the four meets both minimums, the run stops without relaxing 72 or 40.

### D2b result (run once; `diag/egf_d2b_out.txt` unchanged)
Day chosen: 2019-07-29 (43 usable `cal` sources, 159 quiet complete windows; 418 SCSN origins excluded). 32 pairs
drawn (8 per stratum, none skipped); 7 scenes left out for lack of neighbours (36 usable nulls, 18 per SNR
stratum; pairs 8 / 8 / 7 / 6).
- Synthetic control (exact templates): PASS. Thresholds 566 (low SNR) and 491 (high SNR); detected 8/8, 8/8, 7/7,
  6/6 down to the [0, 0.03) stratum. With exact templates, even a second event with under 3 % of the first one's
  signal energy is detectable on these scenes (minimum detectable ratio: the lowest stratum).
- Real scenes (neighbour templates): null thresholds 15,641 (low SNR) and 13,546,704 (high SNR), i.e. 28 to
  27,600 times the synthetic ones: the residual of an imperfect neighbour template grows with the event's energy,
  as review note 3 warned. Detected 2/8 in [0.3, 1], 0/8, 1/7, 0/6. **Rule: 0.25 in [0.3, 1] -> fails on these scenes** (see "D2b with co-located pairs" below).
Reading (development, n 32 + 36): the one-against-two idea works when the pulse is the event's own waveform, but a
neighbour's waveform within 3 km is not close enough: its misfit is as large as a second event. This was the
last attempt declared for this line; it goes back to the owner. Attempts on real waveforms, all recorded (rule 28):
arm S K2-null and K2-A2 (smoke), oracle audit, D1 (same-class Ricker), D2 (control failed), D2b (fails).

## Owner decision (26 December 2026, 12:02 UTC, card "¿Qué hago con el brazo S tras fallar también con plantillas de vecinos?")
Chose "Registrar el límite y pausar": the limit is recorded as above (own-waveform pulses separate down to < 3 %
energy ratio on 32 pairs; neighbour templates within 3 km do not, 2/8 in the [0.3, 1] stratum); arm S is paused
until P1's result. Not closed as negative; nothing more runs now. (Correction of 26 December, review addendum 19: "neighbour templates within 3 km" means templates from neighbours of each source; the pairs themselves were mostly 6-40 km apart, so this limit is descriptive until the co-located redo.)

## D2b with co-located pairs (26 December 2026, development; review addenda 19 and 21)
**Measured** (`diag/egf_pair_separation.py`, `diag/egf_pair_separation_out.txt`): the pairs of D2b's first run
were far apart, with a median separation of 6 to 23 km per stratum, a maximum of 40 km, and only 3 of 32 pairs
within 3 km. The project's target is co-located overlapping events. D2's scenes were not measured here.
- **Redo** with D2b's own script (`egf_d2b.py W near`, `diag/egf_d2b_near_out.txt`). Everything is as declared
  except the pair draw: pairs within 3 km over the first 20,000 draws, then within 5 km for strata still short.
  This gives 8, 7, 8 and 3 pairs per stratum, with median separations of 2.1 to 2.8 km and a maximum of 4.3 km.
  4 scenes are left out and 36 nulls remain.
- **Synthetic control:** PASS, 8/8, 7/7, 8/8 and 3/3.
- **Real neighbour templates:** 2/8, 1/7, 0/8 and 0/3 (thresholds 15,833 and 22,529,569). **Rule: 0.25 in
  [0.3, 1] -> fails**, the same as with the far pairs. Pair distance was not the cause.
- **Registered as a negative for the real neighbour template** (review addendum 21). The known-truth control
  passes, so the failure comes with the real templates. Measured (`diag/egf_d2b_null_energy.py`, output
  `diag/egf_d2b_null_energy_out.txt`): on the 36 real C1 nulls, the null gain rises with the scene energy
  (Spearman 0.877 [0.729, 0.940], bootstrap 95 %). The threshold therefore grows with SNR, from 15,833 at low SNR
  to 22,529,569 at high SNR. That an imperfect neighbour template leaves a residual proportional to the energy is
  the reading that this measure supports; the correlation itself does not prove it is the only cause.
- The later paths (the neighbour subspace D3, the echo D4, Kf with ADR-0015 D5, and S pre-calibration D6) are
  on branch `brazo-s/subespacio` and come in a separate PR.

## D3, neighbour subspace (declared 26 December 2026 before any run; owner rule 44: try every reasonable path at the same bar; arm S stays paused for P1, which runs with arm D only and does not wait for this)
Hypothesis: one neighbour's waveform is too far from the event's own (D2b), but the span of several neighbours'
waveforms may contain it closely enough, while a second event still adds energy outside that span.
- Templates: per source, the K nearest usable `cal` events within R km (never the event itself or another source
  of the scene). Each template split into P and S parts as D2; per station and part, the K parts are aligned on
  their predicted times, then by cross-correlation to the first within +-3 samples, normalised, and reduced by SVD
  to rank r (per station and part; components stacked).
- Model: per source, station and part, the rank-r basis with free coefficients per component, placed at the
  source's predicted time +- 2 samples (coordinate descent as D2). H1 = best single source; H2 = both. Null (C1):
  H2's second source = a subspace from the target's next K neighbours (disjoint from the first K), 0.375 s later.
- Statistic, strata, nulls and thresholds exactly as D2b: G = RSS1 - RSS2 in noise units; pairs in four
  weak/strong signal-energy strata; nulls split at their median energy, threshold = null 95th percentile per
  stratum; >= 15 nulls per stratum; >= 72 quiet windows (all SCSN origins excluded).
- Variants (rule 28), all reported: V1 K 5, r 1; V2 K 5, r 3; V3 K 10, r 3; V4 K 10, r 5; V5 K 10, r 3, R 5 km
  (R 3 km otherwise). Discarded, with reason: r = K (the full span also absorbs the second event; equals a free
  waveform), learned templates (no labelled training set), free per-station shape (D1: fits the coda).
- Controls on the development day 2019-07-29 (D2b's scenes, already spent in development), per variant, before
  any real scene: (+) each source's signal is one of its own K templates (exactly in the span only when r = K; for r < K it lies near the span, and its energy fraction outside the rank-r basis is reported per variant), pairs must beat the
  null as D2b's control (8/8 in [0.3, 1], >= 75 % in [0.1, 0.3)); (-) the null thresholds are read on single events
  with the same subspaces (5 % by construction, reported). Also reported, not a gate: (+held-out) signal = a
  neighbour outside the K (the realistic case without the event's own waveform). Scenes without such a neighbour are excluded from this read and counted; held-out templates whose energy outside the rank-r basis is below 1 % (in effect inside the subspace) are counted and reported (review addendum 16).
- Development read (07-29 real scenes) only for variants whose control passes; selection: the variant with the
  highest detected fraction in [0.3, 1], ties to the smaller r, then smaller K.
- Confirmation (once, new data): the selected variant on 2019-07-30 (or the next of 07-27, 07-25 with >= 40 sources
  and >= 72 quiet windows; never used by arm S), new seed 20270102, same rule as D2b: >= 75 % detected in [0.3, 1]
  separates, 50-74 % near, below 50 % fails. Power with 8 pairs: P(pass) 0.96 if the true rate is 0.90, 0.68 at
  0.75, 0.32 at 0.60. The bar is not lowered for any variant.
- Polarity hypothesis (signal-model thread): free coefficients absorb a reversed station polarity here and in D1,
  D2, D2b; the arm-S smoke and the oracle audit (lattice kernel) do not. If reversed polarities are confirmed, those
  two runs are repeated with the corrected polarities before any reading of them is reused.
Script `diag/egf_d3.py`; output `diag/egf_d3_out.txt`.

## D4-D6, the other untested paths of the rule-44 audit (declared 26 December 2026 before any run; coordinator note 18:49 UTC, /mnt/project-files/supervision/p1-multiconfiguracion-y-auditoria-regla-44-2026-12-26.md row 4 a-b and row 5)
All three are development only, on data already spent, with D2b's bar unchanged (synthetic control first; then D2b's
07-29 scenes, strata and per-stratum C1 p95 thresholds; "separates" needs >= 75 % detected in [0.3, 1]). New data
(a confirmation day) needs the owner's approval, as does returning arm S to P1. Every run is recorded (rule 28).

- **D4, the detection's own waveform, cross-validated by station** (row 4a; hypothesis: approaches D0 without the
  truth). Reading of "own template": the only own waveform available is the scene itself, so D4 tests a repeated
  waveform (an echo) inside it. Per station and part (P, S windows as D3), the normalised autocorrelation at lags
  tau in [0.1, 1.0] s; a second event from about the same place gives a side peak at nearly the same tau at every
  station, coda does not. Statistic: for each held-out station i, tau_i = the lag maximising the mean side peak of
  the OTHER stations (leave-one-station-out), then the score of station i at tau_i +- 2 samples; G = mean over
  stations of these held-out scores. Null: C1 single events (same strata, p95). Controls: (+) synthetic pair = the
  same real EGF twice at the scene's delay and energy ratio (must give 8/8 in [0.3, 1] and >= 75 % in [0.1, 0.3));
  (-) the C1 null itself. Limitation written now: pairs from sources a few km apart change tau across stations by
  up to the difference in travel time (~0.1-0.3 s at 3 km), so the +-2-sample window may be too narrow; one
  declared variant D4w uses +-0.25 s. Detections are also reported per delay tau (the four DTAUS), since short
  lags overlap the prewhitened wavelet. Discarded, with reason (review addendum 17 a): a template stacked from the
  other stations of the same event, because waveforms differ between stations by path and site (that is why
  arm S fits per-station amplitudes), so a cross-station stack is not the event's waveform at the held-out station
  and only the common delay tau transfers across stations. Script `diag/egf_d4.py`.
- **D5, Kf with the ADR-0015 null on D1's scenes** (row 4b). ARM-S-EGF's smoke ran only K2 (K2-null, K2-A2:
  `egf_smoke_out.txt`, pairs 0/8 in both); Kf was never run. Kf = Ricker at the median best-fit frequency measured on
  `cal` sources that are NOT in D1's scenes nor D2b's 07-29 scenes (other days of the `cal` list, up to 20 sources;
  no leakage, review addendum 17 b), rounded to 0.25 Hz, with `ArmSConfig(varpro=True,
  reacquire=6, polish=3, shape_null=True)` and without shape_null. Scenes: D2b's 07-29 scenes (pairs by energy-ratio
  stratum, C1 nulls), so that the thresholds are per SNR stratum with >= 15 nulls each, exactly as D2b (review
  addendum 17 c: a global threshold is not the same bar); D1's 8 pairs and the smoke's C1/C3 are also reported,
  descriptive. Known-truth check first: the same pairs
  noise-free (white noise at 1e-4 of the peak, because the M0 noise covariance is singular on exactly zero noise) with the Kf Ricker as the true pulse must split 8/8. Reading: below 6/8 pairs at the null threshold
  closes this path with numbers. Script: `egf_smoke.py --kf`.
- **D6, per-station pre-calibrated S splitting against the joint constraint (EST2)** (row 5; M6-SPLIT line,
  simulation). Arm (pc): the splitting of each station is estimated once from its 10 isolated events
  (`estimate_iso_split`) and then held FIXED in the fit of the scene, against arm (iii) (shared constraint inside
  the fit, M6-SPLIT2c) and (w). Same simulation and settings as M6-SPLIT2c, exploration seeds 980-989 only (its
  confirmation seeds are spent). Reported, descriptive: false splits C1/C3 with CP intervals, recall loss against
  (i), AUC. Caveat: (pc) uses the estimator whose step 1 failed in EST2 (17/100 above the truth start); the
  oracle splitting (truth) is run too, to separate estimator error from design. Script
  `experiments/exploratory/M6-SPLIT-PRECAL/run.py`, after #75 merges (it needs `reacquire_times`).

### D4 result (development, 26 December 2026; `diag/egf_d4_out.txt`, by delay `diag/egf_d4_tau_out.txt`)
**D4 fails its synthetic control, so the real scenes were not read.** With the same real EGF twice, the
[0.3, 1] stratum gave 6/8 (D4) and 5/8 (D4w), where the rule asks 8/8; [0.1, 0.3) gave 3/8 and 3/8.
- Known-truth audit (rule 39), descriptive: the stacked echo peak falls exactly on the true delay for tau = 0.5 s
  and 1.0 s, and all of those pairs are detected.
- The misses are the 0.1 s and 0.25 s pairs, where the echo sits inside the prewhitened wavelet (16 Hz sampling,
  AR(4) prewhitening). That is a resolution limit of the method, not a code defect.
- It fails as declared (rule 15). It is not a firm negative, because its pairs were the far-apart D2b pairs
  (correction below); the redo on co-located pairs runs its control again, and real scenes are read only if a
  variant passes.

### D5 first run (development, 26 December 2026; `diag/egf_d5_out.txt`, audit `diag/egf_d5_audit_out.txt`)
- Kf = 3.25 Hz, the median over 20 `cal` sources from other days (per-source medians 2.75 to 3.75 Hz;
  `diag/egf_d5_out_v1.txt`, which stopped at the singular M0 covariance).
- **The known-truth check failed, 0/8 for both arms, so the real scenes were not read.** The audit shows the
  check itself is faulty, so this is not evidence against Kf: K2 at 2 Hz, the arm's own kernel, also gives huge
  negative gains (about -8e10) on the same Ricker scenes, for pairs and singles alike.
- Causes (rule 39), all in my design of the check:
  - D2b's pairs are random sources of the day, 19 to 40 km apart, while the arm's window is seeded at the first
    member only.
  - The scene puts P on Z and S on the horizontals, which lies outside the arm's lattice model (radiation-pattern
    amplitudes per component).
  - Noise at 1e-4 makes the whitened scale enormous.
- **D5 is not recorded as a negative.** A corrected check is proposed for review before any rerun: pairs from
  the project's generator (`ttmt.synth`, the model class arm S was built for) with a Kf pulse, at the D-3 station
  geometry, co-located (<= 3 km), with real 07-29 noise, as ARM-S-CAL's control 3.

## Redo with co-located pairs (declared 26 December 2026 before any run; review of 26 Dec, rule 39)
**Measured** (`diag/egf_pair_separation_out.txt`): D2b's development pairs, reused by D3 and D4, are far apart.
Their median separation runs from 6 to 23 km depending on the stratum, up to 40 km, and only 3 of the 32 pairs
are within 3 km. The project's target is co-located overlapping events, so these scenes did not test it. The
D2b, D3 and D4 results on them stay recorded as descriptive, and none of them is registered as a negative before
this redo.
- **Scenes:** same day (07-29), seed, noise pool, nulls and per-stratum rule as D2b. The only change is the pair
  draw: pairs must be within 3 km over the first 20,000 draws, then within 5 km for strata still short of 8. The
  number per stratum and the maximum separation are printed. Candidate pairs within 3 km (before the two-use cap):
  14, 8, 7 and 7 per stratum; within 5 km: 38, 16, 21 and 13. Fewer than 8 in a stratum lowers its power, and that
  is reported.
- **D2b redone twice:** with its own script (`egf_d2b.py W near`, review addendum 19, to tell whether a change
  comes from the pairs or from the windows) and as D3's V0 (K 1, r 1).
- **D3's V0 (K 1, r 1).** One neighbour template, with free per-component coefficients for P and S
  and shifts of +-2. The difference from D2b's own script: D3's fixed windows (P -0.5 to +3 s, S -0.5 to +6 s)
  instead of D2b's split 0.3 s before S.
- **D3 (V0-V5) and D4 (D4, D4w)** use `egf_d3.py W dev near` and `egf_d4.py W near` (the flag only changes the
  pair draw).
- **D5 corrected check (approved):** `diag/egf_d5_check.py W near 3.25`.
  - Truth comes from arm S's own model (`m6.model`, lattice radiation x kernel response), with each source's energy
    set to its real EGF's whitened energy, on the near pairs, in real 07-29 noise.
  - K2 runs first as the reference: if it fails, the check does not work and Kf is not judged.
  - Then Kf-null and Kf-A2; the gate is 8/8 split in [0.3, 1].
  - Negative control (review addendum 19), with the limit written before the run: the first member of every
    near pair alone, in the same noise window, must split in at most 3 of up to 32 scenes (about 10 %). It
    applies to K2 too.
  - The real development scenes (`egf_d5.py`) are read only for arms that pass, on the near pairs, with
    per-stratum thresholds.

### Co-located redo, first results (26 December 2026, development; pairs <= 3 km, else <= 5 km)
- **D2b, own script** (`diag/egf_d2b_near_out.txt`): pairs 8, 7, 8 and 3 per stratum, 4 scenes left out, 36
  nulls.
  - Synthetic control: PASS, 8/8, 7/7, 8/8 and 3/3, with thresholds 567 and 476.
  - Real neighbour templates: 2/8, 1/7, 0/8 and 0/3, with thresholds 15,833 and 22,529,569. **Rule: 0.25 in
    [0.3, 1] -> fails.** It is the same result as with the far pairs (2/8). Pair distance was therefore not the
    cause: the imperfect-template residual still grows with the event's energy.
- **D4** (`diag/egf_d4_near_out.txt`): the control fails again, 5/8 in [0.3, 1] for both windows, so the real
  scenes were not read.
- **D5 corrected check** (`diag/egf_d5_check_out.txt`): the K2 reference passes the negative control (0/26
  single events split) but fails the positive one: 0/8 in [0.3, 1] (0/7, 4/8 and 2/3 in the other strata). So the
  check does not work, and Kf is not judged.
  - The gains are large and negative (-4e3 to -2e7). The one-event fit with free per-station pulses beats the
    two-atom lattice fit, even when the truth comes from the lattice model itself.
  - The scene energies are realistic (1e6 to 1e9 in whitened units, against SNR 12 in M6-CAL), and at that level
    any time misfit of the arm's search dominates.
  - Hypothesis (the clean-control failures of ARM-S-CAL point the same way): arm S's search does not reach the
    two-event optimum at real EGF SNRs. Test that would close it: the same scenes started at the true atoms
    (oracle start), where the gain must be >= 0.
- **D3, first near run stopped (defect found, rule 39)** (`diag/egf_d3_near_out_v1.txt`): V0's synthetic control
  gave 3/8 in [0.3, 1], while D2b's own script, with the same single template, gives 8/8.
  - Cause: D3's `synth_signal` placed the whole template on the source's predicted P, which mis-times S when
    template and source differ in S-P. D2b places P and S separately.
  - Fixed: the P and S windows are now placed separately at the source's own phase times, and scaled to the real
    EGF's whole-window energy.
  - D3 reruns from the start after review.
- **Review addendum 21.** D2b and D4 are registered as negatives on co-located pairs: D2b for the real neighbour
  template, D4 for its control.
  - D3 fix: the P window now ends 0.3 s before the predicted S, as D2b's `template16`; with S - P < 3.5 s the
    fixed window used to hold the S wave.
  - Test: `check_cut()` runs at the start of every D3 run and stops it if it fails.
  - D3 is repeated from the start on the near pairs (`diag/egf_d3_near_out.txt`).
  - D5: the oracle start is the rule-39 audit (`diag/egf_d5_oracle_out.txt`). If its gain is >= 0, the arm's
    search is fixed with a unit test and the check rerun.
  - The gain carries no penalty: gain = RSS(one event, free per-station P and S pulses) - RSS(two lattice atoms),
    split if gain > thr = 23.8 (`arm_s.split_one`), so the threshold is in absolute whitened units. At scene
    energies of 1e6-1e9 that threshold is tiny, and any misfit of the two-atom search shows as a huge negative
    gain.

### D5 audit (rule 39; `diag/egf_d5_oracle_out.txt`, `diag/egf_d5_atoms_out.txt`): a search defect of arm S
- **Oracle start** (K2, near pairs, model-class truth, real noise): the gain is >= 0 in 26/26 pairs (min 4.3e4).
  The single events give -9 to -1,704, the free one-event fit being the richer class. **The model separates
  every pair at the truth.** The arm's own search gives 0/8 in [0.3, 1], so the failure is in the search.
- **Where** (the 8 [0.3, 1] pairs): the first atom always lands on the true node, with times within 0-14.5
  samples. The second atom never does: it lands 9.5-12.4 km away, at the edge of the `near_km` 10 region, with
  times 54-82 samples off.
  - Hypothesis: the second atom is chosen by the arg-max of the detection statistic on the residual, and at real
    SNR the residual of the first atom's imperfect times dominates the score. The move step and the refits never
    get back to the true cell.
  - It matches the clean-control failures of ARM-S-CAL (seed block times), now with lattice-class truth.
- **Fix proposed, NOT run, waits review** (`ArmSConfig.second_topk`, default 0 = current behaviour).
  - The second atom is chosen among the k = 20 best-scoring cells of the region by the two-atom RSS after
    `joint_refit`, not by the score alone.
  - Unit test (`tests/test_p1_arm_s.py`): a noise-free lattice pair whose second source is not the arg-max cell
    must be found with the fix and missed without it.
  - Then the D5 check is rerun as declared, with the K2 reference first and the negative control.
- **Bearing on P1: none.** Arm S is out of P1, and arm D does not use this step.
- **Correction (same day, before any fix ran): the D5 audit reading above was wrong.** The defect is in my check,
  not in arm S's search.
  - `egf_d5_check.py`, and the first Ricker audit too, passed q = 0, meaning no onset evidence at all. The
    detection statistic is then 0 in every cell, and the arg-max returns an arbitrary cell. That is why the
    second atom fell at the edge of `near_km`.
  - Shown on a high-SNR lattice-class pair (unit noise, scale 3e3): with synthetic picks at both events' true
    onsets, the current search (`second_topk` 0) finds the second atom on its true node and splits it (gain
    9.7e6). With picks of the first event only, the split fails whether k is 0 or 20.
  - `second_topk` is withdrawn and the code reverted. The registered runs use PhaseNet through `ArmS.run` and are
    not affected.
  - What this shows (hypothesis, consistent with the earlier finding that the picker misses sub-1 s pairs): arm
    S needs onset evidence of the second event.
- **Proposed D5 check v3** (waits review): synthetic Gaussian picks, sd 1 sample, at the true onsets.
  - Reading A (gate): picks of both events; K2 first; the negative control uses the single event's picks; then
    Kf.
  - Reading B (descriptive): picks of the first event only.
- **Review addendum 23 (D5 check v3, approved).**
  - Readings: A (gate), with picks of both events, sd 1 sample. A2, the same with sd 2 samples. B, with picks of
    the first event only. C, a picker measure: on the real near-pair scenes, in how many station-phases PhaseNet
    has a pick peak (prob >= 0.3) within +-0.1 s of the first event's pick plus the predicted onset difference.
    Using the relative time cancels most of the path error. Onset differences <= 0.15 s count as not separable
    (script `diag/egf_d5_picker.py`).
  - If A passes and B fails, the main limit is that arm S needs the picker to see the second event. Then paths
    that do not depend on it are proposed (for example a second atom seeded from the residual), not a closure
    (rule 44).
  - The first D5 audit with Ricker scenes (`diag/egf_d5_audit_out.txt`) also used q = 0. Its conclusions about
    the scene construction stand, but its gains say nothing about arm S's search.

### D5 check v3, first readings (26 December 2026; `diag/egf_d5_check_v3A_out.txt`, `_v3B_out.txt`, `diag/egf_d5_picker_out.txt`)
- **A (gate; picks of both events, sd 1), K2 reference:** the negative control gives 1/26 single events split
  (limit 3), PASS. The positive gives 8/8 in [0.3, 1] (7/7, 8/8, 3/3 in the other strata), PASS. **The check
  works.** Kf (null and A2) is running.
- **B (descriptive; picks of the first event only), K2:** negative 1/26; positive 4/8 in [0.3, 1] (1/7, 5/8,
  2/3).
- **C (PhaseNet on the real near pairs):** the second event is seen in 8 of 326 separable station-phases (2 %),
  and 90 station-phases are not separable (onset difference <= 0.15 s).
- **Reading: arm S's main limit is the picker.** With picks of both events it separates every pair of its model
  class. With the real picker, the second event's onsets are almost never there.

## D7, a second-atom search that does not depend on the picker (declared 26 December 2026 before any run; rule 44, review addendum 23)
- **Change** (`ArmSConfig.unread_prior`, default False = the reviewed behaviour): in the second-atom search only,
  a cell without onset evidence is read at its predicted onsets instead of not at all. The atoms keep their own
  reads and bounds.
- **Unit test** (`tests/test_p1_arm_s.py::test_unread_prior_finds_the_second_atom_without_its_picks`): a high-SNR
  lattice pair with picks of the first event only. The second atom is found with the flag and missed without it.
  The test passes, and it fails without the change.
- **Gate (same bar as A):** the D5 check with picks of the first event only (`egf_d5_check.py W near 3.25 first
  prior`), K2 first. It must give 8/8 in [0.3, 1] with the negative control at <= 3/26.
- **If it passes:** the real development scenes with PhaseNet (`egf_d5.py`-style reading with unread_prior), with
  per-stratum thresholds. Development only; P1 is not touched (an amendment and the owner's approval would be
  needed).
- **D5 check v3, reading A with Kf 3.25 Hz** (`diag/egf_d5_check_v3A_out.txt`):
  - Kf-null: negative 0/26, positive 8/8 in [0.3, 1] (7/7, 8/8, 3/3). PASS.
  - Kf-A2: negative 0/26, positive 8/8 in [0.3, 1] (7/7, 7/8, 3/3). PASS.
  - Both arms are read on the real development scenes (`egf_d5.py W 3.25 near checked`,
    `diag/egf_d5_near_out.txt`).
- **D7 gate** (`diag/egf_d7_check_out.txt`, picks of the first event only, unread_prior on, thr 23.8 unchanged),
  K2: positive 8/8 in [0.3, 1] (7/7, 8/8, 3/3), but **10/26 single events split, against the limit of 3. D7
  fails as declared.** Reading cells with no picks recovers the second event, but at this threshold it also
  creates false second events. A threshold recalibrated for the flag would be a new declared variant (review
  addendum 24 asked for none). Recorded as a negative (rule 15).
- **D6 cost** (`../M6-SPLIT-PRECAL`, smoke run of 2 controls + 4 pairs per arm): fixfixed takes about 400 s per
  scene and process (the fixed estimator), fixoracle about 19 s. The full fixfixed run (360 scenes) would take
  about 10 h on 4 cores.
  - Order (rule 10), declared before the full run: **fixoracle first in full** (200 controls, 40 pairs per
    delay).
  - If fixoracle fails validity (> 12/200), pre-calibration fails by design whatever the estimator, and fixfixed
    and fixfixed0 are not run.
  - If it passes, fixfixed and fixfixed0 run on a declared subset (50 controls, 10 pairs per delay), with the
    full run left for the owner to decide.

## Review addendum 25 (26 December 2026, 23:12 UTC), declared before any further run

- **D6, assumption written down.** fixoracle fixes the true splitting, so it is an upper bound on the estimator:
  *if pre-calibration fails with the true splitting fixed, it fails with the estimated one.* This is an assumption
  (the estimated splitting could, in principle, absorb noise in the other direction and split less); it is the
  basis for not running fixfixed if fixoracle fails validity.
- **D6 subset, reduced power** (50 controls, 10 pairs per delay; validity limit scaled to <= 3/50, about 6 %):
  - The subset passes with probability 0.98, 0.94 or 0.76 if the true false-split rate is 2 %, 3 % or 5 %.
  - It still passes with probability 0.25 at 10 %, and 0.05 at 15 %.
  - Recall needs >= 8 of 10 per delay. That is met with probability 0.93, 0.68 or 0.38 if true recall is 0.9, 0.8
    or 0.7.
  - So the subset only screens: a pass justifies proposing the full run (10 h) to the coordinator, and it is not a
    result. A failure at <= 3/50 is reported with its interval.
- **Kf, picker vs arm.** New reading `truepicks` of `diag/egf_d5.py` on the same real development scenes and
  arms. PhaseNet's probabilities are replaced with Gaussian picks (sd DT) at the onsets of every true event,
  predicted by the 1-D model (Hadley-Kanamori) from its catalogue position and origin time.
  - Model onset error (~0.1 s) stays in, as it would for any picker.
  - The same thresholds as the PhaseNet reading are used, with no recalibration.
  - C1 nulls are read with the same picks (one event), so the false-split side is measured as well.
  - Reading, written before:
    - truepicks >= 75 % in [0.3, 1] with C1 false splits within the D2b bar, while PhaseNet is not: the limit is
      the picker.
    - Both fail: the limit is the arm on real waves.
- **D7** stays a negative (10/26 against 3). A threshold of its own would be a new variant, calibrated on other
  scenes at the same false-alarm bar. It is not declared now: D7's gain over the base arm exists only when the
  picker misses the second event, and the truepicks reading above says first whether that is the binding limit.
  If it is, D7 with its own threshold is declared next, calibrated on 07-28 development scenes.

- **Addendum 26 (23:14 UTC), applied before running truepicks.** Each true onset is the SCSN analyst pick of the
  injected source (its phase file: travel time after origin) plus the injection shift (the EGF origin is placed at
  the scene time t). The 1-D model arrival is used only where the analyst has no pick at that station and phase.
  The fraction of each kind is printed. With the 1-D model alone, its S error (0.41 s) would not let the picker be
  told apart from the arm.
  - Caveat: SCSN analyst S picks at TOW2 are known to be early (signal-model thread); they are used as they are, and the count of TOW2 S analyst onsets is reported with the fractions.
- **Addendum 27**: truepicks approved (73a6073). Sensitivity reading `truepicks notow2s`: no pick at all for TOW2 S, everything else the same. No figure from partial outputs is cited until they are replaced.

## Cut of 26-27 December (container restart, about 23:30-02:50 UTC)
- Every run in progress died with the container. Partial outputs are kept as `diag/*_cut1.txt` and are not cited
  (addendum 27). The killed runs were:
  - D5 PhaseNet (112 rows);
  - D5 truepicks and truepicks without TOW2 S (18 rows each);
  - D3 (V0 and V1 complete);
  - D6 fixoracle (header only).
- Resumed at 02:52 UTC with the same scripts, seeds and arguments, from the start (they are not resumable).
- D3 resumes at V2 (`D3_SKIP=V0,V1`). The V0 and V1 readings in `egf_d3_near_out_cut1.txt` are complete and are
  used as they are, so the selection line printed by the resumed run covers V2-V5 only. The final selection is
  applied by hand, with the declared rule, over V0-V5.
- **Addendum 28.** V0 and V1 of D3 ran with 8f5d5e9 (P window ends at S - 0.3 s). The cut output starts with
  "window check (P ends at S - 0.3 s): PASS", printed only from 8f5d5e9 on, and egf_d3.py did not change between
  8f5d5e9 and b99ae7c, so they are not repeated.
- The final selection over V0-V5 is made by `diag/egf_d3_select.py`. It parses both outputs and applies the declared
  rule unchanged, and it also prints the D2b zone.
- While runs are in progress, filtered copies of their outputs (`*_part.txt`) are committed and pushed every 30
  minutes. They are not cited.
- **Second cut (27 December, about 04:40 UTC; resumed 1 January 2027, 16:10 UTC).** Nothing had reached the branch:
  the 30-minute copies did not push. The runs restart from the beginning, and their partial outputs are not kept in
  the repo. To stop this from happening again, runs are now checkpointed:
  - `egf_d5.py` writes one record per scene and arm to `diag/ckpt/`, and a resumed run reuses them.
  - The D6 wrapper `M6-SPLIT-PRECAL/run.py` caches each control and pair scene in `ckpt/`.
  - The checkpoints are pushed every 20 minutes, with a log in `/mnt/project-files/brazo-s/sync.log`.
  - Results do not change, because scenes, seeds and code paths are the same; only reuse is added.
- **Addenda 30-31** (review approved af3a55f and the checkpoints).
  - A record cut mid-write ends the reading of the checkpoint, with the usual pickle errors caught.
  - `ckpt/` is deleted whenever the computing code changes.
  - D6 prints how many scenes it reuses.
  - The `.pkl` files are deleted from the branch when the runs close, because they are not citable output.
