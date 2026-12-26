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
  the comparators' tuning. Ledger row (rule 28), added to `docs/DATA_USE_LEDGER.md` by the commit that records the
  run: "P1 | tuning partition b60d99b3 (50 records) | read by our arms for the first time; comparators re-run frozen |
  development number, not a claim | `experiments/exploratory/P1/card.md`".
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
- Common to both: weighted operator of ADR-0012 in its general form (M0 full 3x3 noise covariance per station, its
  inverse square root applied to the data and to the operator alike; with a diagonal covariance it is the
  `weights = 1 / sd` rule of ADR-0012), band unchanged (owner, 18 November 2026), the 1-D velocity model of each
  record's manifest, the same station terms as the comparators (amendment 6 item 1),
  the gate score min(s, gain) of M6.
- Arm D configuration: the values of `ArmDConfig` (`src/ttmt/p1/arm_d.py`, PR #88) as merged are frozen, except
  `operator`, which follows the operator bullet below (fixed by commit before the first run of an arm); the smoke
  run (P-1) and the full run (P-2) use the same values, unchanged. Changing one is a new card.
- Operator G: straight-ray homogeneous (registered) **unless the owner adopts the 1-D ray operator (RAY1D) before P1
  runs**. The choice is written in this card by commit before the first run of an arm and never after.
- S splitting: M6 base, without splitting. A third arm, D-split, is added **only if, before P1 runs, the M6 thread's
  10-event re-declaration of the estimator checks (owner's choice of 6 December 2026, after M6-SPLIT-EST part 3 failed
  its three one-event checks) passes all its checks, and the arm-(iii) run that follows passes its validity gate**.
  D-split is descriptive only: it never enters Δ_T or "the better of our two arms", so the selection optimism stays the
  two-arm one that ADR-0011 item 3 declares.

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
| Δ_T ≥ 0.05 | target met | branch 1: consolidate, freeze, then block F |
| 0.02 < Δ_T < 0.05 | director's minimum met, target not met | the line continues (ADR-0013 item 6); the claim is stated at the size measured |
| 0 < Δ_T ≤ 0.02, interval excludes 0 | real effect below the minimum | owner decides with the numbers |
| Δ_T ≤ 0.02 and interval includes 0, or Δ_T ≤ 0 | clear failure of this pilot | stage-loss table of our arms (P-3, the STAGE-LOSS script) before any decision; pivots by stage (resolution: block M; reading: T4.16; proposal: M3) |

The +0.05 and +0.02 are ambition targets (rule 36). No further model variant is tried to lift Δ_T before the owner's
decision (ADR-0011 item 4).

**Validity conditions** (rule 36; not negotiated after the data; if one fails, nothing is read and the failure is
reported first): the budget of 30 false detections per hour; the hit rule; the frozen comparators reproducing their
numbers (control 1); this card committed before the run; the duplicator control (control 4); and **non-inferiority in
C** of the better arm against the best comparator with the margin 0.05 of ADR-0008, read in this pilot on the point
estimate (Δ_C ≥ −0.05), with the one-sided ADR-0008 test at 0.025 reported next to it as descriptive (n_C = 305 has
little power for it). The non-inferiority condition is a pilot screen, not the ADR-0008 H2 test, which is decided only
on data not used for tuning.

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
3. **Positive, arm S, known truth:** on generator pairs at 0.1-1 s with known truth (the runner's test, B3), the M6
   test switched on splits, per separation, at least the M6 pair recall of M6-CAL step 3 (near stratum, thr 23.8,
   `experiments/exploratory/M6-CAL/card.md`; the runner's test uses that step's configuration: fixed thr 23.8,
   near_km 10, near stratum, SNR 12, mismatched pulses) minus 0.10: dtau 0.10 s ≥ 0.55 (0.65 − 0.10), 0.25 s ≥ 0.70 (0.80 − 0.10),
   0.50 s ≥ 0.90 (1.00 − 0.10), 1.00 s ≥ 0.90 (1.00 − 0.10). On the smoke records, arm S splits at least one detection
   that the comparator merged over a true T pair; if the comparator merges no T pair in the 5 smoke records, that part
   is not applicable, is stated as such, and the generator part alone decides. If a part fails, the runner is
   diagnosed before any T number is read.
4. **Positive, arm D, known truth:** on the isolated targets of the 5 smoke records, recall in C of arm D is at least
   the best comparator's minus 0.05. If it fails, the reader or the engine is diagnosed with known truth before any T
   number is read (rule 39); the failure is recorded, not tuned away.
5. **Negative, atlas:** the duplicator of the best comparator is scored with the criterion of ADR-0008 item 3: the
   metric fails if the duplicator gains recall in T over the comparator by the one-sided test of ADR-0008 item 5 at
   0.025. If it fails, the hit rule rewards duplication and nothing is read.
6. **Negative, noise (descriptive):** the operating point sets the false-detection rate to the budget by construction,
   and the partition holds only one 300 s noise block per set, too little for a test; the count of detections above
   the operating point in event-free stretches is reported per arm and per comparator, with no pass criterion.
7. **Saturation of arm D (descriptive):** in the smoke run and in P-2, per record, the number of windows that fill
   kmax atoms and whose lowest gate score (over all the window's atoms, pads included) is at or above the
   operating-point threshold (with thr = −inf every window fills kmax, so the raw count says nothing). The runner
   keeps the gate scores of every atom of each window for this. No pass criterion; a high count is reported next to
   the endpoint.

## Procedure

1. P-0: this card, reviewed (independent review of its commit) before any run.
2. Runners of arm D and arm S (pre-P1 checklist B2, B3), each with its own known-truth test on generator records
   in the cloud, reviewed and merged.
3. P-1 smoke: 5 records fixed now, the first five of the manifest order with k = 8 (`run_name` sort); controls 1-4
   must pass.
4. P-2: the 50 records, once. P-3: stage-loss table of our arms. P-4: reading by the table above, written with its
   numbers and intervals; the owner chooses the branch.

Cost (hypothesis): the comparators take seconds to minutes per record (STAGE-LOSS); our arms are dominated by M6 and
are measured in the smoke run before the full run is launched.

## Rules
14 (criteria before data), 15 and 36 (zones; nothing relaxed), 26 (reproduce before reading), 27 (one hit rule),
28 (ledger row), 30 (power), 39 (known-truth audit before any negative), 40 (controls above), 41 (CHANGELOG is shared),
42 (laptop checkout), 43 (closing report names the rules).

## Amendment 1: arm S withdrawn (declared 26 December 2026, before any run of any P1 arm)

Owner's decision, 26 December 2026, 11:18 UTC (card "¿Cómo sigo con el brazo S, si con ondas reales no separa
pares?"): "P1 solo con el brazo D y probar D2". Reason (development, not a P1 number; `ARM-S-EGF` card and outputs
`/mnt/project-files/brazo-s/egf_card.md`, to be committed with the arm S record): on real-EGF scenes the M6 lattice-kernel test has a negative gain even when seeded
at the truth (5 of 8 pairs with the plain null, 7 of 8 with the shape null), and a same-class Ricker test does not
separate pairs from single events (pair gain fractions 0.008-0.156 against 0.015-0.366 for the C1 null; n 8 + 8).
No P1 number exists; this amendment is made before any run of any arm (rule 14).

What changes (each item replaces the text it names; everything else in this card is unchanged):

1. Arms. Arm S is withdrawn from P1. P1 has one arm of ours, arm D, as declared ("Arm D (full detector)" bullet),
   and the optional descriptive D-split arm under its unchanged condition. "Common to both" reads "Arm D".
2. Endpoint. Δ_T = recall in T of arm D minus recall in T of the best comparator. Δ_C and the objective likewise.
   Every "better arm" or "better of our two arms" in this card reads "arm D", and every "our arms" (Data: "read by our
   arms for the first time"; reading table, last row, and Procedure step 4: "stage-loss table of our arms") reads
   "arm D (and D-split, descriptive, if it runs)". The four-zone table, the validity conditions (including
   non-inferiority in C, Δ_C ≥ −0.05 on the point estimate) and the 30 per hour budget are unchanged.
3. Selection optimism. With one arm there is no choice of the better of two arms on the same partition; the upward
   bias that ADR-0011 item 3 declares for that choice is absent from this pilot. Nothing is relaxed: the change can
   only lower Δ_T relative to the two-arm reading. In the "S splitting" bullet, the sentence "D-split is descriptive
   only: it never enters Δ_T or "the better of our two arms", so the selection optimism stays the two-arm one that
   ADR-0011 item 3 declares." is replaced by "D-split is descriptive only: it never enters Δ_T, so P1 has no
   selection optimism (one arm)."
4. Controls. Controls 2 (negative, arm S) and 3 (positive, arm S, known truth) are withdrawn. Controls 1 and 4 to 7
   are unchanged and keep their numbers; controls added by later amendments are numbered from 8. Procedure step 3,
   "controls 1-4 must pass", is replaced by "controls 1, 4 and 5 must pass (5 by the criterion stated in it)".
5. Power. The estimate is unchanged: it was computed for one difference (standard error near 0.037 with n_T = 223 and
   about 30 % discordant targets, ADR-0011 item 3, ADR-0013 item 5) and never included a two-arm maximum.
6. Procedure. Step 2 reads "Runner of arm D (pre-P1 checklist B2), with its known-truth test on generator records in
   the cloud, reviewed and merged". The arm S runner (PR #90) is not used by P1 and stays as a record.
7. Claims withdrawn. P1 makes no statement about arm S: not that our method separates pairs hidden in a comparator
   detection, nor that the M6 test adds detections when applied after a frozen associator. Any later return of arm S
   (for example after the D2 line with neighbour templates) is a new amendment, declared before its run, with its own
   known-truth controls.
8. Relation to ADR-0011. ADR-0011 defines P1 with two arms (Context, item 1) and declares the two-arm selection
   bias (Decision, item 3). Its amendment 1, approved by the owner together with this one, makes it say the same as
   this card (text in `docs/decisions/ADR-0011-line-abandonment-criterion.md`, section "Amendment 1").
9. Status line in `experiments/exploratory/M6-CAL/card.md` (historical card, not rewritten): after the bullet "An
   AUC is not the endpoint ... (arm S), on the tuning partition", add "Status (26 December 2026): arm S was withdrawn from P1
   by P1 card amendment 1 (owner, 26 December 2026); this ranking has no end-to-end measurement path until arm S
   returns by a new amendment (D2 line)."

Operator: unaffected. The "Operator G" bullet and the `ArmDConfig` sentence are changed, if at all, only by the
separate operator amendment (ADR-0014), which is not decided.

Rules: 14, 15, 19, 20, 26, 28, 36, 40, 43.

Owner's approval of this text: pending (decision card of 26 December 2026 in the project thread).
