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
pares?"): "P1 solo con el brazo D y probar D2". Reason (development on real-EGF scenes, not a P1 number; card ARM-S-EGF of the arm S thread): the M6 test did not
separate pairs from single events on real waveforms. Its figures are cited here only once that card and its outputs
are in `main` (rule 17); this amendment does not rest on them, it records the owner's decision.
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

Owner's approval of this text: 26 December 2026, 11:25 UTC, decision card in the project thread "¿Apruebas las dos
enmiendas para correr P1 solo con el brazo D?", option "Aprobar las dos" (this amendment and ADR-0011 amendment 1).

## Amendment 2: reading lag per network and phase, and the arm D operator (approved by the owner, 2 January 2027, before any run of any P1 arm)

Status: **approved by the owner in full, 2 January 2027** (parts A, E, F earlier; H and G option 1 at 03:16 UTC;
the rest at 03:18 UTC; see the last two sections). The arm D code is in `main` (PR #109, merged 2027-01-02).
P-1 waits for `p1/lectura-contenido` (content reading) to be in `main`.
It supersedes `enmienda-P1-operador-borrador.md` for the operator part.

### Why it is a new version of the card's arm-D configuration

The P1 card says: "the values of `ArmDConfig` ... as merged are frozen, except `operator` ... Changing one is a new
card." Part A changes `lag_s`, which is not the operator. So this amendment is declared as **P1 card version 2 of
the arm-D configuration**: it states each changed field, why, the evidence and the owner's approval. It is written
before any P1 number exists (no P1 arm has run), so no result could have informed it.

### Part A. Reading lag per network and phase (owner, 2026-12-26 11:53 Bogotá: "Uno por red y fase")

- New fields: `ArmDConfig.lag_ps = (P, S)` and `lag_fc` (the filter frequency at which the lags were measured; arm D
  refuses any other frequency). Values per network:
  - Hi-net: (0.25, 0.25) s, as registered (R1, measured from PhaseNet onsets: 0.272 / 0.244 s).
  - Ridgecrest: (0.125, 0.19) s, with the 2 Hz filter.
- Evidence (GCAL `p1_cal_card.md`):
  - fixed on 550 confirmation events that are not P1 targets (§11.1);
  - confirmed once on 150 new events: P 0.119 s [0.115, 0.140], S 0.211 s [0.168, 0.233]; passes the §12.2 rule;
    controls pass (§12.5). **S passes with little margin:** the upper end of its CI (0.233 s) is 0.007 s from the
    limit (0.24 s).
  - Arm D known-truth controls repeated with these lags (`tests/test_p1_arm_d.py`, every test in both worlds,
    commit b1f28e0): 14/14 pass. In the Ridgecrest-lag world the lowest true hit scores 216, against at most 4.5 for
    picks without waveforms. In the registered 0.25 s world: 241, against 4.3, as before.
  - Lag sensitivity (`GCAL/diag/armd_lag_sensitivity.py`, `.json`): the Ridgecrest-lag record read at the true
    lags, and at ±0.06 s from them. All three reads hit 3/3, so it passes. The lowest true hit drops from 216 to 86
    (−0.06 s) and 99 (+0.06 s). The detection score depends strongly on the lag, which is why it is set per network.
  - Default equivalence (`GCAL/diag/armd_default_equivalence.py`, `.json`): with `lag_ps=()` the arm-D known-truth
    record gives identical output to `main` at c5f4f9d (12 detections, times, positions and scores equal).
- **If part B adopts a filter other than 2 Hz (C4t uses 4.5 Hz), these lags do not apply.** The lag must be
  re-measured at that frequency, for both networks, with the same §11-§12 method on non-P1 events, before the card
  is final. The code enforces this with `lag_fc`. At 4.5 Hz the Ridgecrest S lag cannot be confirmed with the
  §12.2 rule (power ≈ 0.01: station medians spread from 0.07 to 1.26 s; p1_cal_card §15.1). So the recommended
  pairing is C4t at 2 Hz with these confirmed lags. On the same 550 events that costs about 5 points of margin:
  +68.3 % against +73.3 % (§15.2).

### Risk

A lag error of ±0.06 s lowers the score of true hits by 54-60 % (216 → 99 / 86 in the sensitivity control).
The per-network lag therefore matters more than the filter's gain in margin, so the recommended pairing uses the
filter whose lags are confirmed (2 Hz).

### Part B. Operator (ADR-0014 adopted by the owner, 2027-01-02 03:16 UTC)

As in `enmienda-P1-operador-borrador.md`: `operator="gcal_c4t"`, `matched_fc` 2.0 (owner, "2 Hz").

**Frozen calibration file: V4x.** Path `experiments/exploratory/GCAL/diag/s176/V4x.cal.json` (branch
`p1/operador-senal`, commit 6f4a7a4), sha256 `13c4394902da25ec84afdcac19b4e04b048027916779e1ddc8d3a9a0aae0181c`.
- Contents: 11 Ridgecrest stations; TOW2 S excluded (wrong analyst S picks, p1_cal_card §9); SRT S delay exempt from
  the 1.0 s bound up to a cap of 1.5 s (real slow S, delay 1.03 s, §17.7).
- Calibration events: GCAL confirmation events, not P1 targets (`not_p1_targets: true`, rule 16).
- How it was chosen (p1_cal_card §17.6-17.10):
  - the original rule was kept, with no relaxation;
  - 26 attempts are recorded;
  - three variants passed on already-used data (V4x, V2i, V5);
  - the owner chose "Las tres, con corrección Holm" (card tap, 2026-12-26 18:02 Bogotá);
  - one confirmation on 150 new events, seed 20261232: all three pass, V4x +55.5 % [+29.4, +100.3];
  - V4x was taken by the order declared before reading.
- Caveat: the attenuation law sits at grid edges (bP 1.6, r 16). The fit is empirical; it is not a physical
  attenuation estimate.
- Hi-net: no calibration file exists. P1 does not start with mixed operators (Hi-net records with another
  operator) unless the owner decides so after the Hi-net confirmation (GCAL card §16-19).

### Controls before P-1 (rules 39-40)

- Known-truth tests in CI: `tests/test_p1_arm_d.py`, and `tests/test_p1_arm_d_gcal.py` including
  `test_lag_per_phase` (equivalence with 0.25/0.25, refusals, known-truth positive with lags 0.125 / 0.19), and
  the V4x tests (`test_v4x_*`, made and read with V4x, lags 0.125 / 0.19). Results:
  - positive: 3/3 sources hit;
  - noise only, picker silent: no score at a hit's level;
  - (a2) noise with the picks kept: top 5.4 against a lowest hit of 73.9;
  - (b) mirrored geometry: 0/3 hit.
  All four are in tests/ (they run in CI once the branch has a PR; passed locally at 192a3c2, 175 s).
- Default equivalence: with `lag_ps=()` the arm-D record output is byte-identical to `main`.
- P1 card controls 1-7 (and 8-9 if part B is adopted), read before the endpoint.

### Code

Branch `p1/operador-senal`, PR #109 (reviewed; squash merge): `src/ttmt/p1/arm_d.py` (`lag_ps`, `lag_fc`, off by
default; `load_gcal(path, ns, codes)` for station subsets). The runner chooses `lag_ps` by the record's dataset from a table written in the card, not in code.

Owner decision on the filter (2026-12-26 12:45 Bogotá, card): "2 Hz". C4t enters P1 with the 2 Hz LEGACY
filter and the confirmed lags of part A; the Hi-net confirmation tests that pairing (GCAL card §19.2). Evidence for the P1 file V4x in Ridgecrest:
+55.5 % [+29.4, +100.3] on 150 new events (p1_cal_card §17.10). The confirm_ext row at 2 Hz, +68.3 % [+57.4, +90.7]
(n 550), measures the tune-fitted C4t, not V4x.

Owner approval of this text: see the status line and the last section.

### Part C. Every reasonable arm D configuration, with no selection bias (owner rule 44, 2026-12-26 13:44 Bogotá)

Source: /mnt/project-files/supervision/p1-multiconfiguracion-y-auditoria-regla-44-2026-12-26.md, part 1. Approved by the owner
(2027-01-02 03:18 UTC).

- **Six arm D cells, all at 2 Hz** (the only filter whose lags are confirmed):

  | Cell | Operator | Lag |
  |:--|:--|:--|
  | D-rec | straight ray (registered) | 0.25 s |
  | D-rec-L | straight ray | per network and phase |
  | D-ray | 1-D ray | 0.25 s |
  | D-ray-L | 1-D ray | per network and phase |
  | D-c4t | C4t | 0.25 s |
  | D-c4t-L | C4t | per network and phase |

  A C4t cell runs only if its calibration file passes its rule (p1_cal_card §17.4). Otherwise it is reported as "not
  run", with the reason.
- **One primary, declared before P-1:** D-c4t-L (ADR-0014 adopted, 2027-01-02), read on the Ridgecrest records
  only (part G option 1); the Hi-net records are read in the other cells, descriptive. ADR-0011 /
  ADR-0013 zones and the validity conditions are read on the primary only.
- **Five descriptive cells**, each with Δ_T, Δ_C, n_T, paired counts and CI, at the same operating point, hit rule and
  frozen comparators. All of them are reported (rule 28).
- **Best of six**, reported with the bootstrap maximum over the cells, recomputed in every replicate, and its
  measured optimism. It never replaces the primary.
- **Paired contrasts** (descriptive): operator at a fixed lag, and lag at a fixed operator.
- **Also descriptive, on the same records:**
  - the primary on the generator's fk sets (the control V-3 asks for: same records without the template defect);
  - D-split (M6), labelled "M6 not validated" unless EST2 passes.
- **Controls per cell in the smoke run:** controls 4 and 7 for every cell; controls 1 and 5 once. A cell that fails
  control 4 is reported as failed, with its known-truth diagnosis (rule 39), and is left out of the best of six.
- **Cost:** the P-1 smoke with the 6 cells on 5 records measures t_rec per cell. From timings only, and before any Δ_T
  is seen, it is decided whether P-2 runs all six in full or the primary in full and the rest on a declared
  subsample.
- **Not done:** choosing the operator or the lag by looking at P1, or re-running the primary with another cell.

### Part D. Generator validity at low SNR (from the generator validation thread, 2026-12-26; plan v2.24 risks)

- **Measured.** With the record SNR (signal plus noise), the generator fails for SNR ≤ 5. The injected pick rate is
  below the real one by 0.215 for P and 0.233 for S.
- **Condition:** while this stays open, no P1 figure in the SNR ≤ 5 band rests on the generator. In P1, that
  band is reported descriptively, labelled "generator not validated at SNR ≤ 5". It counts toward no zone of
  ADR-0011 / ADR-0013.
- **Definition of the band (rule 27):** the band by label is not the same as by record. Resolved by part E (the
  record SNR, owner 2026-12-26 23:35 UTC).
- Point 8 of the six-cell design (part C) refers here.
- **Current state (2027-01-02, generator thread):** the single confirmation of variant D+ on Ridgecrest
  2019-09-19..10-02 **passed** (0ddeea2; review `supervision/revision-v5-coverage-a4a8e04.md`, addendum). It holds
  only for Ridgecrest, with the record SNR and all stations; with the analyst's picks at SNR ≤ 5 the generator is
  still far off (−0.21 in P). Hi-net in V6 stays "not valid".
- **The condition above stays for P1, in both networks.** D+ is a generator variant that is off in the frozen sets.
  P1 reads the frozen tuning partition, built without D+, so the D+ result does not validate the records P1 reads.
  (The review's addendum suggests lifting the condition for Ridgecrest; this text keeps it, for that reason, and
  flags it to the review.)
- **Band definition:** settled by part E (owner, 2026-12-26 23:35 UTC: one SNR definition, the record SNR).

### Part E. SNR definition in P1 readings (owner approval 2026-12-26 23:35 UTC, generator thread, #95 330c4d6)

- There is one SNR definition, SNR_rec (record SNR). SNR_lab is used only to read the frozen sets.
- Every P1 reading by SNR band says which definition it uses and, where possible, also gives the band recomputed
  with SNR_rec.
- Affected:
  - the SNR_med cells;
  - the FE-FIX population (snr_med ≥ 5);
  - the generator's snr_range (3, 60).
  The list is in V4-GEN-FIX/card.md, "Cambio de criterio declarado".
- The GCAL usability rule (§12, snr_med ≥ 5) uses the Ridgecrest catalogue snr_med and the V-3 list's SNR_med. In
  P1 it is a calibration-event filter, not a reading by SNR band.

### Part F. Owner decision on the filter (2027-01-01 22:23 UTC, card "¿Con qué filtro entra el modelo de señal nuevo en el piloto P1?")

Owner's choice: "Las dos celdas; preparar 4.5 Hz".
- **Primary:** C4t at 2 Hz, with file V4x and lags P 0.125 s / S 0.19 s.
- **Descriptive cell:** C4t at 4.5 Hz. It runs only once its reading lag is confirmed. Today its file carries
  `lag_confirmed: false` and arm D refuses it. The paths to confirm it are in p1_cal_card §17.13-17.14, and choosing
  one is a separate owner decision.
- **The 4.5 Hz cell stays outside the best-of-six of part C.** It has another filter and an unconfirmed lag, so it is
  reported apart, with its own label. The best-of-six stays six.
- **Resolved:** the dead-station guard is not needed for P1. All 50 tuning records are clean (p1_cal_card
  §17.17.3). The guard becomes its own amendment, before any real continuous data and before the reserved windows.
- **Still open, not blocking:** the per-station lag risk at 2 Hz (§17.16-17.18). The recall test is running
  (about 230 of 424 events) and has not been read; its result goes to the owner as its own decision.

### Part G. Reading, station subsets, station terms and Hi-net (2027-01-02, before any P1 run)

- **Reading mode.** P1 reads the tuning sets with `SetReader(set_id, "tune", verify="content")` (branch
  `p1/lectura-contenido`, reviewed). The byte sha256 of the manifests is not reproducible on any machine, although
  the content agrees. Laptop and cloud agree on 68/68 fields, and the Ridgecrest truths were rebuilt from their
  seeds (p1_cal_card §17.17.4-17.17.5). The Hi-net content reference is written on the laptop before P-1.
- **Station subsets.** Records use k = 4, 6 or 8 of the 11 stations. Arm D takes V4x's rows for the record's
  stations, in the record's order, without renormalising the gains (`load_gcal(path, ns, codes)`, PR #109, with a
  test). TOW2 S stays excluded when TOW2 is in the record.
- **Station terms (change to the P1 card, declared).** The card says "the same station terms as the comparators
  (amendment 6 item 1)". The C4t cell uses V4x's own station delays instead, with the onset terms at zero, because
  arm D refuses both at once (no double count). Cells without C4t keep the a6 terms: Ridgecrest `ST-RETUNE/terms_ridgecrest_2019.json`
  (a6 env `terms:ridgecrest:1ba1719e07a6`), Hi-net zero, as for the comparators.
- **Picker weights.** "original", as the a6 comparators.
- **Smoke run P-1 includes one Hi-net record (path check only).** Procedure step 3: the smoke run also reads one
  Hi-net record, the first in `run_name` order with the largest k of the Hi-net set (k = 6; the Hi-net subsets are
  k = 4 and 6). It is a descriptive check of arm D's path: units, station subset, lag and terms. It is reported
  apart (detections, hits at the operating point set on the five registered records, control 7) and enters no
  control and no zone. Controls 1, 4 and 5 are read on the five registered records, as before. This record is one
  of the 50 tuning records of P-2 and is seen before P-2, so any later change of arm D, the cells or the runner
  that rests on what it shows must be declared as such, with the reason, before P-2. Runner option
  `--smoke-hinet`, off unless this card includes it.
- **Owner decision needed: Hi-net records in the C4t cell.** No Hi-net calibration file exists. Part B says that P1
  does not mix operators unless the owner decides. Options:
  1. **Primary cell read on the Ridgecrest records only.** The Hi-net records are read in the straight and 1-D ray
     cells, descriptive. The primary n_T is then the Ridgecrest part of T, and its power is lower: to be computed and
     written before P-1.
  2. **Mixed cell, declared.** The Hi-net records use the straight ray with lag 0.25 s inside the "C4t" cell; the
     cell is labelled mixed.
  3. **A Hi-net calibration file**, built on Hi-net events that are not P1 targets and confirmed once on new events
     (gcal half of the Hi-net extension 2012-09-17..10-01, allocated to GCAL, not downloaded). It delays P1 by the
     download and two laptop runs.
  Rule 44: options 1 and 3 can both go ahead, with 1 for P1 now and 3 prepared in parallel as a descriptive cell.
  Option 2 confounds the operator with the network and is not recommended.
  - With option 1, the primary rests on **one network**. Rule 35 asks for more than one region or network for any
    final result. P1 is a pilot on the tuning partition, so this is acceptable, but it is written as a limitation.
  - Counts from the partition's truth (`experiments/exploratory/P1/count_power_out.json`, branch
    `p1/programa-piloto` 0cc59c4, no method run): Ridgecrest n_T 165, n_C 189, 30 records; Hi-net n_T 58, n_C 116,
    20 records (indicative intervals only); total 223 / 305.
  - Planning power with the card's rule (one-sided 0.025, power 80 %, deff 1; discordance 0.2 / 0.3 / 0.4), minimum
    detectable paired difference: **Ridgecrest only 9.8 / 12.0 / 13.8 points; both networks 8.4 / 10.3 / 11.9
    points**. Option 1 costs about 1.4-1.9 points of detectable difference. These are planning figures.

### Part H. Adoption of ADR-0014 (owner decision, explicit; rule 36)

Part C says the primary is D-c4t-L only if ADR-0014 is adopted after Hi-net. Hi-net did not pass at 2 Hz, so the
adoption is not automatic. Evidence for C4t at 2 Hz against the best 1-D ray:
- Ridgecrest, the P1 file V4x: **+55.5 % [+29.4, +100.3] on 150 new events** (p1_cal_card §17.10,
  `confirm_calfile_out.txt`). V4x was calibrated on the 550 confirm_ext events, so those 550 are not evidence for it.
- Ridgecrest, the tune-fitted C4t at 2 Hz: +68.3 % [+57.4, +90.7], n 550 (descriptive row of confirm_ext, GCAL card
  §18, `confirm_ext_out.txt`; events new for that operator).
- Hi-net: **near**, +15.6 % [+1.8, +42.2], n 66. It depends on the noise reference and on three stations.
- At 4.5 Hz C4t passes in both networks (+73.3 % and +37.5 %), but its lags are not confirmed.
- C4t is empirical: gains and law fitted, law at grid edges. The gain is a ratio of margins, not a detection gain.
Options:
1. **Adopt ADR-0014:** the primary is D-c4t-L (C4t at 2 Hz, V4x, lags 0.125 / 0.19), with Hi-net per part G.
2. **Do not adopt:** the primary is D-rec-L (the registered straight ray, lag per network and phase), and C4t goes
   in as a descriptive cell of part C.
Either way, all six cells are run and reported (part C).


### Owner decision (2027-01-02 03:16 UTC, card "¿Adoptas el operador C4t a 2 Hz para la celda principal de P1?")

Owner's choice: **"Sí, y primaria solo en Ridgecrest"**.
- Part H: **ADR-0014 adopted.** The primary is D-c4t-L: C4t at 2 Hz, file V4x, lags P 0.125 s / S 0.19 s.
- Part G, option 1: the primary cell is read on the **Ridgecrest records only** (n_T 165, n_C 189; planning MDE
  9.8-13.8 points). The Hi-net records are read in the straight-ray and 1-D-ray cells, descriptive. A Hi-net
  calibration file (option 3) is prepared in parallel as a descriptive cell. The primary resting on one network is
  recorded as a limitation (rule 35).
- This card asked about the operator and the Hi-net reading only. The rest of the amendment was approved by the
  owner's separate card at 03:18 UTC (next section).

### Owner approval of the rest (2027-01-02 03:18 UTC, card "¿Apruebas el resto de la enmienda 2 de P1?")

Owner's choice: **"Aprobar el resto de la enmienda"**. That covers parts C, D and G and the Controls section: the six
arm-D cells with one primary; the SNR ≤ 5 band descriptive only; V4x's own delays instead of the a6 terms in the C4t
cell; the content reading; and one Hi-net record in the smoke run. With the earlier approvals (A, E, F, H and G
option 1), the whole amendment is approved. It enters `main` by commit to `experiments/exploratory/P1/card.md`,
together with ADR-0014, with the owner's words and dates.

## Amendment 3: who "best comparator" is (approved by the owner, 2 January 2027 16:37 UTC, before any run of any P1 arm)

Replaces, for P1, the card's sentence in Methods, "Comparators" (""Best comparator" is the one with the highest
recall in T among those present (ADR-0011 item 2); if amendment 5 is not anchored, HARPA is reported but left out of
"best", as ADR-0011 says."), and ADR-0011 item 2 (ADR-0011, amendment 2).

1. **Comparators of P1:** PyOcto a6, GaMMA a6 and HARPA a6 (Ridgecrest station terms
   `terms:ridgecrest:1ba1719e07a6`) and EQNet2 a5 (no station terms). Each is run frozen and must pass control 1.
2. **"Best comparator"** = the one of the four with the highest recall in T on the primary's records (the 30
   Ridgecrest records, n_T 165, the paired base of Δ_T), at the operating point fixed on those records, the same one
   used for Δ_T [clarification added after the owner's approval, 2 January 2027 17:12 UTC, at the independent
   review's request; it states what the runner already did and changes no choice; the owner was told at 17:16 UTC].
   Ties go to the higher tuning objective. HARPA and EQNet2 enter "best" whether or not amendment 5 is anchored.
3. **Fixed, not re-chosen in the bootstrap.** The best comparator is chosen once on the point estimates; the interval
   of Δ_T resamples blocks with it fixed. Δ_T against the comparator re-chosen in every replicate is reported as
   descriptive (`primary_vs_best_reselected`).
4. **Reported for all four:** recall_T, recall_C and the objective on the primary's records and per network, and Δ_T
   of the primary against each, with its interval (descriptive).

Why: it is the stricter bar (rules 26, 37); adding rivals can only lower Δ_T. EQNet2 a5 is level with the best
registered rivals on the whole partition (objective 0.286 vs GaMMA a6 0.284, PyOcto a6 0.281, HARPA a6 0.213).

EQNet2 without station terms (rule 26): by design, as registered. Amendment 6 subtracts terms from picks before
association and names a6 only for PyOcto, GaMMA and HARPA; EQNet2 uses no picks and predicts travel times itself
(`eqnet2_assoc.py`, `tt = hyp[0]`). A term would be a new method (another amendment). Judgement, not a measurement:
it is not disadvantaged by lacking a correction that does not apply to it; Ridgecrest is its own test set (ATLAS-0
card, amendment 5 item 4; arXiv 2610.17404 §3.2). Its tuning budget equals the others': 60 trials, all valid, over its
two stage-2 parameters (`frozen/eqnet2_a5.json`).

Known when the rule was fixed: the whole-partition numbers above. Not known: the per-network breakdown
(`comparadores/desglose-por-red` 6173ec4, received after the approval, appended below without changing the rule). No
arm of P1 had run.

Power: with "best" fixed the paired test is one difference; the planning power of `count_power_out.json` holds
(Ridgecrest n_T 165: 9.8 / 12.0 / 13.8 points at discordance 0.2 / 0.3 / 0.4). Hypotheses, not quantified: choosing
the highest observed recall of four biases the best's recall up and Δ_T down (conservative); the discordance with a
stronger rival may differ from 0.3. P-2 reports the measured discordance.

Appendix, received 2 January 2027 17:10 UTC (joint operating point of both networks; intervals conditional on the
frozen configuration; reviewed at 6173ec4, `supervision/revision-desglose-por-red-6173ec4.md`). n: Ridgecrest T 165, C 189; Hi-net T 58, C 116.

| Comparator | RC recall_T | RC recall_C | HN recall_T | HN recall_C |
|:--|:--|:--|:--|:--|
| EQNet2 a5 | 0.248 [0.189, 0.310] | 0.513 [0.456, 0.566] | 0.069 [0.017, 0.125] | 0.138 [0.059, 0.204] |
| GaMMA a6 | 0.291 [0.236, 0.341] | 0.476 [0.446, 0.511] | 0.069 [0.000, 0.121] | 0.103 [0.030, 0.171] |
| PyOcto a6 | 0.267 [0.205, 0.323] | 0.497 [0.452, 0.539] | 0.069 [0.017, 0.125] | 0.103 [0.043, 0.156] |
| HARPA a6 | 0.188 [0.143, 0.251] | 0.360 [0.308, 0.409] | 0.069 [0.017, 0.125] | 0.121 [0.057, 0.204] |

At the Ridgecrest-only operating point (the rule's), `PER_NETWORK.md` gives recall_T PyOcto 0.267 > EQNet2 0.248 >
GaMMA 0.242, so PyOcto a6 would be "best" if P1's own comparator runs reproduce these numbers; the P1 run chooses on
its recomputed numbers.

Owner's approval: 2 January 2027, 16:37 UTC, decision card "¿Con quién se compara la celda principal de P1: el mejor
de los cuatro rivales o solo de dos?", option "El mejor de los cuatro". Review: independent review thread,
`supervision/revision-p1-programa-7e723bb-enmienda3.md` and `supervision/revision-desglose-por-red-6173ec4.md`.

## Corrections before P-1 (2 January 2027; auditor council and independent review; no registered criterion changes)

The auditor council (`/mnt/project-files/auditoria/consejo-p1-2027-01-02/informe-consejo-P1.md`, parts A and B)
found points where the runner or this card did not match what the card already requires, or a declaration was
missing. Each was checked in the repository. The two points that would change a criterion (A1, A5) go to
amendment 4, which the owner decides.

- **A2. Control 4 gates P-2.** Procedure step 3 already asks controls 1-4 of P-1 to pass (after amendment 1, controls 1
  and 4; 2 and 3 are withdrawn), and the duplicator control 5 is a validity condition; the runner did not enforce
  it. Now `run_p1.py --run full` needs `--smoke-report`, the P-1 report, and stops unless it passed (control 1, and
  controls 4 and 5 of the primary) with the same code, cells file, partition, comparator files and probability set
  (`pilot.check_smoke_report`). **If control 4 fails:** P-2 does not run. Arm D's reader and engine are diagnosed
  with known truth (rule 39) and the failure is recorded as such. A fix is a new version of the arm D configuration,
  declared with its reason and approved by the owner before P-1 is repeated; nothing is tuned on the P-1 numbers.
- **A3. Comparators fixed.** `cells_enmienda2.json` now lists the four comparator files of amendment 3 with their
  sha256. The run stops if one is missing or differs, or if `--not-eligible` is given (`pilot.check_comparators`).
  The files of HARPA a6 and EQNet2 a5 reach `main` with their pull requests, which go before this runner's (rule 21).
- **A4. What arm D already used of the tuning partition (rule 28).** The Data line "read by our arms for the first
  time" is not exact. Arm D's end-to-end detector has not read these records, but the partition's EGF sources and
  targets already served arm D's design: the RAY1D measure (straight ray vs 1-D ray), GCAL's diagnosis, `select`
  (family C1-C4), `select2` (C4 variants C4/C4g/C4e/C4t/C5, which froze C4t) and the pulse-frequency exploration
  (GCAL card §17; 2 Hz vs 4.5 Hz). So the operator family and the matched-filter frequency were chosen on data that
  P1 reinjects as targets. V4x's parameters (gains, attenuation law, delays) were fitted on other events (`p1_cal.py`
  stops if a tune source appears), and the lags were confirmed on new events. The leak is of design choices, not of
  fitted values; it is in the same direction as the comparators' tuning on this partition (60 trials each). P1
  stays a development number, as the card says. The ledger row (`pilot.LEDGER_ROW`) and the tuning-partition row
  of `docs/DATA_USE_LEDGER.md` now say so.
- **B7. The fk-set control (part C).** The primary on the generator's fk sets (`ss_ridgecrest_2019_fk_v1`) is not in
  the runner. It runs after P-2 and before P-4 reads any zone, with the same runner, cells and comparators on the fk
  set's tuning partition. Written criterion (descriptive, it changes no zone): the sign of the primary's Δ_T on the fk
  set is reported next to the EGF one; if the EGF Δ_T is positive and the fk Δ_T is negative with its interval below
  zero, P-4 writes that the gain may rest on the template defect and the owner reads the zone with that flag.
- **B9. Power section.** The Power section above uses n_T 223 and the two-arm endpoint. For the primary (Ridgecrest,
  n_T 165, p_d 0.3, deff 1): se ≈ 0.043; smallest detectable gain 9.8 / 12.0 / 13.8 points at p_d 0.2 / 0.3 / 0.4
  (`count_power_out.json`). Zone errors with a normal estimate (planning, not measured): with no true gain,
  P(estimate > 0.02, "director's minimum met") ≈ 0.32; with a true gain of 0.05, P(estimate ≤ 0.02) ≈ 0.24. P-4
  writes these probabilities next to the zone.
- **Erratum.** The validity conditions call the duplicator control "control 4"; it is control 5.

## Amendment 4: the SNR band outside the primary Δ_T, and the EGF source as the interval's unit (2 January 2027, before any run of any P1 arm)

Full text and counts: `/mnt/project-files/p1/enmienda-4-P1-borrador.md`; counts `count_amend4.py` at 30a6292, output
`count_amend4_out.json` (cloud, no method run). The primary's Ridgecrest T targets are 165, from 57 distinct events
(each reinjected in the k = 4, 6 and 8 records) of 12 EGF sources.

1. **SNR band (part D applied, no owner choice).** The primary Δ_T, the zones and the validity conditions are read
   on the events with SNR_rec > 5 (part E definition; n_T 102 of 165, 63 in the band). The best comparator is chosen
   on the same events (amendment 3: the same paired base). All events are reported as descriptive, and the band
   apart, labelled "generator not validated at SNR ≤ 5". Runner: `pilot.record_snr`, `records_snr_rec`, `score(...,
   snr_rec=)`.
2. **Interval (owner, 2 January 2027 19:29 UTC, card "¿El intervalo agrupado por fuente EGF decide una zona de P1, o
   solo se describe?", option "Que decida (agrupado por fuente)").** The interval that decides the "real effect
   below the minimum" zone treats the EGF source as the unit. The block interval and each source's
   leave-one-out Δ_T are reported next to it.
3. **Coverage check (declared in the amendment before it was run: ≥ 0.93 at nominal 0.95 over 1,000 simulated
   pilots with known truth).** Simulation: the 11 source sizes with SNR_rec > 5, paired hits with a common difficulty
   per event, a difficulty and a gain per source with sd 0, 0.5, 1.0, 1.5 on the logit scale (`tests/test_p1_pilot.py`,
   `_coverage`). Results:
   - the jackknife with t(G − 1), the method named in the amendment: 0.942 / 0.917 / 0.907 / 0.926. **It fails** at
     sd 0.5 and 1.0;
   - CR2 (bias-reduced cluster-robust) standard error with Imbens-Kolesár degrees of freedom under an estimated
     intra-source correlation: 0.950 / 0.940 / 0.948 / 0.954 (seed 20270102) and 0.941 / 0.945 / 0.965 / 0.960 (seed
     91, a second check after it was chosen). It passes;
   - negative control, events as the unit (sources ignored): 0.936 / 0.768 / 0.636 / 0.567.
   Two variants were tried (rule 28). By the amendment's own rule the jackknife cannot decide. **Pending owner
   approval:** the CR2 interval with Imbens-Kolesár df decides the zone, in place of the jackknife (which is reported).
   Until the owner approves, the source interval is descriptive and the block interval decides, as registered.
4. **Sensitivities, descriptive:** the TOW2 S term at 0 in the pick-based rivals; Δ_T against GaMMA a6 at the joint
   operating point; P-2 without the smoke records (amendment text, points 6, 8, 10).
