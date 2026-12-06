# Experiment card: P1. End-to-end pilot on the tuning partition (task P-0)

Stage: S0, declared 6 December 2026, before any run of our arms on these records and before the runners of the arms
exist. Requested by the owner on 6 December 2026 ("siii", project chat, to the proposal "ficha y guion del piloto
P1"). Exploratory: a development number on the tuning partition, never a claim (ADR-0011 item 5, ADR-0013 item 3,
`docs/DATA_USE_LEDGER.md` open item 1).

## What P1 is, and what it is not

P1 is the first end-to-end number of the thesis detector on the partition where the comparators were tuned. It is
the **pilot** of the calendar (tasks P-0 to P-4). It is **not** the reading of the stop rule of ADR-0011: that
reading needs block M closed and one picker fine-tune with pairs given to every method (ADR-0011 item 1, T4.16),
and neither is done. The tables below are written so that the same script can serve that later reading unchanged.

## Data

- Tuning partition of ATLAS-0 amendment 1, item 4: hash `b60d99b3d0bbbbfa`, 50 records (Ridgecrest and Hi-net EGF
  sets `ss_ridgecrest_2019_egf_v1`, `ss_hinet_2012_egf_v1`, station subsets k = 4, 6, 8), n_T = 223, n_C = 305
  (C includes the isolated events). Waveforms through `ttmt.synth.sets.SetReader(set_id, "tune")`; truth and picker
  probabilities through the tuning manifests (`ttmt.associate.tune.load_manifest`).
- The read partition and every reserved window are not touched. P1 is a re-read of a development set already seen by
  the comparators' tuning; it is recorded as such in the data-use ledger (rule 28).
- Runs on the owner's laptop, from the main checkout, outputs committed from there (rule 42).

## Methods

**Comparators (frozen, nothing re-tuned).** PyOcto a6 and GaMMA a6, with Ridgecrest station terms
(`COMPARATORS/frozen/phasenet+pyocto_a6.json`, objective 0.2814; `phasenet+gamma_a6.json`, 0.2838). HARPA: a6 if its
60 trials with terms are frozen before P1 runs, otherwise a5 (`phasenet+harpa_a5.json`, 0.188), stated with the
number. EQNet2 only if its stage 1 is frozen before P1 runs (today it is stopped: no Ridgecrest noise window longer
than 30 s; the owner decides). "Best comparator" is the one with the highest recall in T among those present
(ADR-0011 item 2); if amendment 5 is not anchored, HARPA is reported but left out of "best", as ADR-0011 says.

**Our arms (configuration fixed now; code to be written, tasks B2 and B3 of the pre-P1 checklist).**
- **Arm S (separator):** the detections of the best comparator, unchanged, plus the M6 "one against two" test on each
  detection; a detection whose test passes is replaced by its two atoms. Nothing else is added or removed.
- **Arm D (full detector):** M0 + M1 reader with the onset prior + M6 joint refit and test.
- Common to both: weighted operator of ADR-0012 (`weights = 1 / sd`), band unchanged (owner, 18 November 2026), the
  1-D velocity model of each record's manifest, the same station terms as the comparators (amendment 6 item 1),
  the gate score min(s, gain) of M6.
- Operator G: straight-ray homogeneous (registered) **unless the owner adopts the 1-D ray operator (RAY1D) before P1
  runs**. The choice is written in this card by commit before the first run of an arm and never after.
- S splitting: M6 base, without splitting, **unless M6-SPLIT-EST2 passes and the arm-(iii) run of the M6 thread passes
  its validity gate before P1 runs**; then a third arm, D-split, is added and reported next to D. The primary arm D
  stays the base model either way.

## Endpoint and reading (fixed now)

Hit rule LOC+T-V (`ttmt.stats.label_voronoi` through `ttmt.atlas.froc`), operating point at 30 false detections per
hour set on the pooled tuning records, events weighted as in the endpoint (`ttmt.associate.tune.objective`, the
function that produced the frozen objectives). Primary: Δ_T = recall in T of the better of our two arms minus recall
in T of the best comparator, point estimate (ADR-0011 item 3). Reported with n_T, the paired counts and the stratified
block-bootstrap 95 % interval (ADR-0008 item 5; `froc.describe`, 10 000 draws, seed 20261206). Secondary: Δ_C and
the objective (mean of the two recalls).

Reading, in the four zones of ADR-0013 item 2 (ambition targets, rule 36; no row chooses a branch by itself):

| Result (better arm) | Reading | Proposal to the owner |
|:--|:--|:--|
| Δ_T ≥ 0.05 and Δ_C ≥ −0.05 | target met | branch 1: consolidate, freeze, then block F |
| 0.02 < Δ_T < 0.05 and Δ_C ≥ −0.05 | director's minimum met, target not met | the line continues (ADR-0013 item 6); the claim is stated at the size measured |
| 0 < Δ_T ≤ 0.02, interval excludes 0 | real effect below the minimum | owner decides with the numbers |
| Δ_T ≤ 0.02 and interval includes 0, or Δ_T ≤ 0 | clear failure of this pilot | stage-loss table of our arms (P-3, the STAGE-LOSS script) before any decision; pivots by stage (resolution: block M; reading: T4.16; proposal: M3) |
| any Δ_T, Δ_C < −0.05 | C drops below the comparator by more than the margin | validity of ADR-0008 H2 at risk; reported first; arm S kept for C |

The +0.05 and +0.02 are ambition targets. The validity conditions are: the budget of 30 per hour, the hit rule, the
frozen comparators reproducing their numbers, and this card committed before the run. If one fails, nothing is read.

## Power (rule 30; an estimate, not measured)

With n_T = 223 and about 30 % discordant targets, the standard error of Δ_T is near 0.037 before block inflation
(ADR-0011 item 3). A true gain of 0.10 lands at or above 0.05 about 91 % of the time; a true 0.05 lands above 0.02
about 79 % of the time (ADR-0013 item 5); 0.02 cannot be told from 0 here. The interval excludes zero only for
Δ_T above about 0.073. P-2 reports the measured discordance and design effect, and the SAP sample size is re-run with
them (SAP v0.3 §9).

## Controls (rule 40), read before the endpoint

1. **Positive, comparators:** each frozen comparator re-run through the P1 script reproduces its frozen objective,
   recall_T and recall_C exactly (STAGE-LOSS reproduced PyOcto and GaMMA to the last digit). If not, stop (rule 26).
2. **Negative, arm S:** with the M6 test switched off, arm S equals the best comparator bit for bit (same detections,
   same objective).
3. **Positive, arm D, known truth:** on the isolated targets of the 5 smoke records, recall in C of arm D is at least
   the best comparator's minus 0.05. If it fails, the reader or the engine is diagnosed with known truth before any T
   number is read (rule 39); the failure is recorded, not tuned away.
4. **Negative, atlas:** the duplicator of the best comparator (ADR-0008 item 3) is scored; it must not reach the
   comparator's recall in T. If it does, the hit rule is rewarding duplication and nothing is read.
5. **Negative, noise:** our arms' false-detection rate at the operating point equals the budget by construction; the
   count of detections above the operating point on the event-free blocks is reported per arm.

## Procedure

1. P-0: this card, reviewed (independent review of its commit) before any run.
2. Runners of arm D and arm S (pre-P1 checklist B2, B3), each with its own known-truth test on generator records
   in the cloud, reviewed and merged.
3. P-1 smoke: 5 records fixed now, the first five of the manifest order with k = 8 (`run_name` sort); controls 1-3
   must pass.
4. P-2: the 50 records, once. P-3: stage-loss table of our arms. P-4: reading by the table above, written with its
   numbers and intervals; the owner chooses the branch.

Cost (hypothesis): the comparators take seconds to minutes per record (STAGE-LOSS); our arms are dominated by M6 and
are measured in the smoke run before the full run is launched.

## Rules
14 (criteria before data), 15 and 36 (zones; nothing relaxed), 26 (reproduce before reading), 27 (one hit rule),
28 (ledger row), 30 (power), 39 (known-truth audit before any negative), 40 (controls above), 41 (CHANGELOG is shared),
42 (laptop checkout), 43 (closing report names the rules).
