# Changelog

Dated record of changes to the project's process, code and documents. Results are recorded in the sealed log
(`preregistration/`), errors in `docs/artifact_manifest_and_error_log.md`.

## 2027-01-02

- P1 card amendment 4 (owner 2 January 2027 19:29 UTC): primary Δ_T on SNR_rec > 5 (part D; `record_snr`, n_T 102),
  best comparator on the same events, source-clustered interval (`cr2_ik_diff`, `jackknife_diff`, `source_interval`)
  with its coverage check on known truth: the jackknife with t(G - 1) fails (0.907), CR2 with Imbens-Kolesar df
  passes (>= 0.940); replacing the jackknife waits for the owner.
- P1 corrections before P-1 (auditor council A2-A4, B7, B9; no criterion changes; card section "Corrections before
  P-1"): P-2 needs the passing P-1 report (`check_smoke_report`), the four comparators fixed with their sha256 in
  `cells_enmienda2.json` (`check_comparators`), the data-use rows say what arm D already used of the tuning partition,
  the fk-set control is scheduled with a written criterion, power for n_T 165 with zone error probabilities.
  `count_amend4.py` and its cloud output (SNR_rec band, EGF sources, clustered power; no method run).
- P1 card amendment 3 and ADR-0011 amendment 2 (owner approval 2 January 2027 16:37 UTC, before any P1 run):
  "best comparator" = highest recall in T among PyOcto a6, GaMMA a6, HARPA a6 and EQNet2 a5 on the primary's
  Ridgecrest records, ties to the higher tuning objective (runner `best_comparator`), fixed at the point estimate.
- P1 card amendment 2 (`experiments/exploratory/P1/card.md`) and ADR-0014 (`docs/decisions/ADR-0014-calibrated-signal-operator.md`),
  approved by the owner before any P1 run: reading lag per network and phase (2026-12-26), C4t at 2 Hz with file V4x
  as the primary, read on Ridgecrest only (2027-01-02 03:16 UTC), and the rest of the amendment (03:18 UTC): six
  arm-D cells with one primary, SNR <= 5 band descriptive, V4x delays instead of a6 terms in the C4t cell, content
  reading, one Hi-net record in the smoke run. Code in PR #109 and `p1/lectura-contenido`.
- Arm D of P1, signal operator and reading lag (PR #109; ADR-0014 and amendment 2 approved by the owner 2027-01-02, entry above;
  owner decisions recorded in `experiments/exploratory/GCAL/p1_cal_card.md`):
  - `ArmDConfig.lag_ps` (reading lag per phase, Ridgecrest P 0.125 s / S 0.19 s, owner 2026-12-26 "Uno por red y
    fase") and `lag_fc` (off by default). Defaults give identical detections to main
    (`diag/armd_default_equivalence.json`).
  - P1 calibration file V4x (2 Hz, sha256 13c43949…0181c), built by `p1_cal.py` and confirmed once on 150 new events
    (§17.10). `load_gcal` refuses a file for a filter other than 2 Hz unless it carries `lag_confirmed: true`, so the
    4.5 Hz file V4x45i is refused until its lags are confirmed (owner 2027-01-01: "Las dos celdas; preparar 4.5 Hz").
  - Station subsets: `ArmD(..., codes=...)` and `load_gcal(path, ns, codes)` take the file's rows for the record's
    stations, in its order, without renormalising the gains; `run_tuning_record` passes the codes.
  - Known-truth tests in `tests/test_p1_arm_d_gcal.py` (added to CI).
  - Diagnostics on data already used (descriptive): lag per station at 2 Hz and 4.5 Hz (§17.12-17.15); closing test
    of a per-station lag table with arm D's own score (§17.16, inconclusive); recall test §17.18 (running, not read).
  - StationXML extracts in `diag/stationxml_extract.json`. The full XML files were removed from the tree but remain in
    the branch history, so this branch is merged with "Squash and merge".

## 2027-01-01

- DRIFT-0 (exploratory, `experiments/exploratory/DRIFT-0/`): drift of station timing terms between two weeks of
  the D-3 Ridgecrest sequence, metadata only; rule before the run, one declared addendum (positive control), rows in
  `docs/DATA_USE_LEDGER.md`. No cell flagged; power limited (see card). Nothing enters P1.
- P1 runner (task P-0 to P-3; `experiments/exploratory/P1/runner.md`), declared before any run on tuning records:
  `ttmt.p1.pilot` (loop over the 50 records, resumable store keyed by configuration, frozen comparators re-run with
  their terms, one scoring pool through `ttmt.atlas.froc`, controls 1 and 4-7 of the card as amended, stage-loss
  table of the primary cell, data-use ledger row), `experiments/exploratory/P1/run_p1.py`,
  `experiments/exploratory/P1/cells_registered.json` (the registered configuration), `froc.paired_describe`
  (paired difference with its block-bootstrap interval; seed stream "bootstrap" 3) and `tests/test_p1_pilot.py`
  (in CI). Nothing was run on tuning records.
- P1 amendment 2 in the runner (owner approval 2 January 2027): `cells_enmienda2.json` (six arm D cells, primary
  D-c4t-L on Ridgecrest), cells per dataset, comparison of all cells on the primary's records, per-network tables,
  `froc.paired_max_describe` (best of cells with its optimism; seed stream "bootstrap" 4), declared contrasts, SNR
  band <= 5 descriptive, timings per cell, Hi-net smoke record (`--smoke-hinet`), picker probabilities checked
  against the registered manifest, `count_power.py` with its cloud output (n_T 165 Ridgecrest, 58 Hi-net).
- P1 runner: EQNet2 a5 as a comparator (stage 2 on CPU from its stored stage-1 scores, `--eqnet2-manifest`; their
  sha256 in the key in place of the picker probabilities; no station terms, as registered) and a descriptive row of
  the primary against the best comparator re-chosen in every bootstrap replicate. `--low-priority` (BelowNormal on
  Windows, nice +10 elsewhere; written in the log) for the shared laptop.

## 2026-12-26

- M7-TIMESLIDE (exploratory; code of PR #49 moved onto main): `ttmt.v2.m7` (time-slide null, theory D.3) with
  `tests/test_m7.py`; card addendum 1 before any analysed read of real noise: decision rule unchanged, detector
  unchanged (ADR-0012 does not apply to 2M), noise rebuilt in the cloud bit-identical to the 2M freeze, controls C1
  (i.i.d. fake day, must hold), C2 (fake day with a common burst, must break), C3 (catalogue windows, power) and
  diagnostic D1 (station-decoupled real noise); `run_ts.py --decouple`, coherent `fake`, printed verdict. Two rows in
  `docs/DATA_USE_LEDGER.md`.
- M7-TIMESLIDE result (run once in the cloud, 26-27 December 2026): the time-slide null HOLDS on 101231 by the card
  rule (P(p <= 0.05) = 0.042 [0.036, 0.050], n 4,038); D1 and the 3141 contrast hold; C3 passes. Scope limited to the
  correlation of E19 (constant, same sign, zero lag); spectral surrogate; size to bound the 1e-3 tail (about 37,000
  windows), not run.
- Arm S record (branch `registro/brazo-s`, development only, nothing enters P1): ARM-S-CAL
  (`experiments/exploratory/P1-ARM-S/cal_card.md`; simulation stage A, clean known-truth checks, pulse-mismatch
  robustness, real R0 pulse mismatch: 2 Hz kernel misfit 0.83) and ARM-S-EGF (`egf_card.md`; real-EGF smoke,
  oracle audit, D1, D2 and D2b with neighbour templates; D2b's first pairs were 6-23 km apart (median), so it was repeated on
  co-located pairs (<= 3 km, else <= 5 km): 2/8 in [0.3, 1] again, registered as a negative for the real neighbour
  template; `diag/egf_pair_separation.py`), with every script and output;
  `m6._free_station_shape` (draft ADR-0015 null, default off), `arm_s.reacquire_seeds` pair step and polish
  (`tests/test_arm_s_reacquire.py`); data use in `docs/DATA_USE_LEDGER.md`. Owner decisions of 26 December 2026
  recorded in the card with their words. Merge resolution with #75: `_free_station(return_times=True)` returns the
  two times as floats (main's form); its two callers here adapted.
- EQNet2 amendment 7b attempt 4 (group counterfactual, run at afd4168, output ba864ef): controls hold; main PASSES in
  both sets, Ridgecrest median d 0.549 [0.530, 0.578] n 113, Hi-net 0.133 [0.049, 0.376] n 55; original 0.10 rule
  passes too. Hi-net covers 55 of 111 targets (those away from catalogued events). Reading in the ATLAS-0 card;
  data-use ledger row updated.

- Rule 44 (owner, 26 December 2026): two paths set aside are declared, nothing run. (1) Amendment 7b attempt 4,
  group counterfactual (`eqnet2_same_context.py --group`, every injected event within +-3 s removed; rule, goal and
  controls as registered; test in `tests/test_associate.py`); about 10 min of laptop GPU. (2) Retune of PyOcto and
  GaMMA with the corrected TOW2 S term (`ST-RETUNE/tow2_retune.py`, `tow2_retune_card.md`): the 60 trials of
  amendment 6 per method, positive control on the frozen a6 trial, reading with GAIN 0.01; laptop CPU about 9 h.
- Thesis §10: the sentence "almost every commit of the repository is co-authored by it" is replaced by the measured
  counts, keeping the statement on the use of AI tools. Before 8 November 2026, 00:00 UTC, 127 of the 129 non-merge
  commits of `main` name Claude as author or co-author (89 as author); every commit from then on names only the owner.
  Reproduce with `git log --no-merges --until='2026-11-08T00:00:00Z' --format='%x02%an%n%B' main` (full history, not a
  shallow clone), counting entries whose author is "Claude" or whose message has a Co-Authored-By, Claude-Session or
  "Generated with" line. The cut-off carries its time zone: without a time, `--until` uses the current time of day.
- P1 card amendment 1 (`experiments/exploratory/P1/card.md`) and ADR-0011 amendment 1: arm S withdrawn from P1 by the
  owner's decision of 26 December 2026, 11:18 UTC ("P1 solo con el brazo D y probar D2"), before any run of any P1 arm.
  Δ_T is arm D minus the best comparator; controls 2 and 3 withdrawn (numbers kept); smoke run needs controls 1, 4
  and 5; the two-arm selection bias no longer applies. Zones, validity conditions, budget and power unchanged. P1 no
  longer supports the claim that the method separates pairs hidden in a comparator detection. Status line added to
  the M6-CAL card. Approved by the owner on 26 December 2026, 11:25 UTC (decision card, "Aprobar las dos").
- ATLAS-0 amendment 7 (approved by the owner 7 December 2026, 01:37 UTC): EQNet2 signal check with the largest score
  of the tune noise block as the noise reference; script `COMPARATORS/eqnet2_signal_noiseblock.py`. Run: **fails in
  both sets** (Ridgecrest near 0.940 against block maximum 0.957, Hi-net 0.904 against 0.938, 30 windows each).
  Rule-39 audit: the noise blocks hold catalogued events (8 and 14) and EQNet2 scores depend on context
  (`eqnet2_noiseblock_audit.py`, `eqnet2_context_control.py`, outputs committed); "scoring is consistent" withdrawn.
- ATLAS-0 amendment 7b (approved by the owner 25 December 2026, 21:55 UTC, his words in the card; near -> EQNet2
  read as fed correctly with the goal reported as not met; nothing run yet but the wiring check of the rebuild):
  counterfactual same-context reference per target (`COMPARATORS/eqnet2_same_context.py`). After the review of
  33a4bcc: three outcomes of rule 36 (validity = bootstrap bound > 1e-4, goal = median d >= 0.10, near -> owner);
  0.10 moved from pass rule to goal because the context control, already seen, gives d about +0.031 / -0.048 with a
  score ceiling near 0.96 (declared under rule 14); per-record target counts printed by `--only-wiring`, run on the
  laptop at 3a46f3a (`eqnet2_same_context_counts_out.txt`: 5/118 and 56/111, every record contributes); known-truth check of the rule code (`eqnet2_same_context_rule_check.py`, 5 of 5 as expected).
- Amendment 7b run at f46d9d0 (laptop): stopped by wiring control (ii), max |diff| 1.15e-4 > 1e-4, not repeated.
  Implementation fix: `eqnet2_same_context.py` scores with the stage-1 cast order (float32, then scale); diagnostic
  `eqnet2_score_repro.py` (input rounding against GPU non-determinism, reading fixed before the run) decides whether
  the run may go on.
- Amendment 7b attempt 2 at 116e414 (laptop): diagnostic R-a, wiring (ii) 0 on 20 records; positive control fails
  (Ridgecrest -0.0012, Hi-net +0.078), so nothing is read and stage 2 does not start. Rule-39 audit: the checks read
  EQNet2's station-time score at the origin instead of at origin + travel time (hypothesis, supported by the stored
  rows); `eqnet2_frame_check.py` (reading fixed before the run) measures it.
- EQNet2 frame check (laptop, adaed33): H supported. Station-time reading 0.053 / 0.542, origin-frame reading 0.948 /
  0.737 (Ridgecrest / Hi-net, single targets on Gaussian noise), peak lag +7.7 / +6.0 s, tt origin error 0.10 / 1.24 s.
  The first signal check and amendment 7 read the wrong frame too (Hi-net pass withdrawn as evidence); stage 2 and
  tuning are not affected (no EQNet2 trial run). Fix: `eqnet2_assoc.near_origin_max`, used by
  `eqnet2_same_context.py`; new test fails with the old reading. Attempt 3 of 7b declared, awaiting the owner.
- Amendment 7b attempt 3 (laptop, 0a45b12; owner's go-ahead 26 December): positive control fails (Ridgecrest +0.0024,
  Hi-net -0.0016), nothing read. Probable cause, a hypothesis (descriptive, `eqnet2_attempt3_strata.py`): most targets have a partner within
  3 s, which the single-event counterfactual leaves in place; with no other target within 6 s the positive control gives
  +0.858 / +0.557. Design defect of the statistic, not a negative about EQNet2.
- Owner's decision (26 December 2026; attempt 4, run later under rule 44, passes, see above): the EQNet2 signal check is closed without a pass (declared change of a
  registered prerequisite, rule 14); the frame check stands for input validity; stage 2 (60 trials) runs when HARPA
  frees the laptop; risk recorded: weak response on Hi-net real noise (hypothesis).
- Arm S of P1 brought to main: PR #90 (arm S runner `ttmt.p1.arm_s`, control 3, P1-ARM-S-AUDIT steps 1-3) was
  merged into its base branch `claude/p1-arm-d-1796589551` (09dfc5b) instead of main; this change carries that
  content to main unchanged, with main brought in (CHANGELOG conflict resolved keeping both entries).
- TOW2 S station term (exploratory, `experiments/exploratory/ST-RETUNE/tow2_s_card.md`, card written before any run):
  the registered amendment-6 file rebuilds from the SCSN picks of days 190-196 (22 terms within 6e-4 s, the E65
  travel-time change; same pick counts). TOW2 S from plausible S picks only (S - P within 0.8-1.6 of the model's):
  -0.3289 -> +0.7585 s (202 of 677 picks kept); other stations move <= 0.055 s (controls pass). Corrected file
  `terms_ridgecrest_2019_tow2fix.json` (not registered). Re-scoring of the frozen a6 PyOcto and GaMMA (laptop, both
  frozen numbers reproduced): objective change PyOcto -0.0133 [-0.0340, +0.0056], GaMMA -0.0079 [-0.0245, +0.0142];
  not resolved by the card's rule, never in the comparators' favour. Recommendation: keep the registered file with a
  note.

## 2026-12-25

- HARPA wrapper (`ttmt.associate.harpa_assoc`): a merged catalog with no event is now "no detections" instead of an
  error. HARPA 0.1.0 (7adf666) `utils.reindex_picks_and_events` fails in that case (`min()` of no event index, or
  indexing a `None` catalog when no slice was associated); the wrapper already meant an empty catalog to give an empty
  result. Only that failure, read from the failing frame's own catalog, is mapped; any other error is raised. It cost
  trial 2 of the a5 ledger and of the a6 smoke (same configuration, `as_min_picks` 7, `pk_threshold` 0.27). Tests:
  random picks with no event behind them give no detection and, without the mapping, reproduce the library error
  (positive control); errors elsewhere, other types or a non-empty catalog are still raised (negative control). The
  path taken when HARPA returns events is unchanged. HARPA a6 trials 3-59 run at 0d49579, declared in the ATLAS-0 card; trial 2 stays an error in the ledger, and its configuration rerun under the fix into a separate check ledger (ATLAS-0/harpa_a6_trial2_check.csv) gives objective 0.0098, below the best of a5 (0.188), so the defect changed no choice.
- Cohesion audit (rule 5) of the thesis, README, executive summary and OSF draft against `main`; no result, threshold or
  criterion changes. Thesis: error count E1 to E66 (E65, E66 described in Section 9); draft note dated with the state of
  the whitening defect (E66, ADR-0012, PR #68 merged as a record, R1 not re-run, so the marks stay); Section 4 cites the
  Lean check of Proposition AB.C.1 (sharp constant and `E f_s ≤ √6`, formal bound 14.59) with the director's review
  pending (rule 31); Section 8 adds the amendment-6 comparators (PyOcto 0.2814, GaMMA 0.2838, optimistic best of 60),
  HARPA a5 and the declared, not run, pilot P1. README: register E1-E66 and the R0/R1 whitening-review note. Executive
  summary: the register now reaches E66 (its breakdown still covers E1 to E62). OSF draft: SAP v0.3 items approved by
  the owner on 21 November (ADR-0013 zones descriptive, 2-hour blocks rule, 37-hour condition), ATLAS-0 amendments 5
  and 6 with the a5 and a6 ledger hashes, ADR-0013 attached; the commit of the optional registration is a gap again.
- D-3 and V-3 (rules 24, 35): isolated real events of Ridgecrest 2019 (07-25 to 08-08, CI, the 11 stations of the
  semi-synthetic set, analyst picks of SCEDC) with SNR_med >= 8: 2,491 (card `data/cards/ridgecrest_2019_isolated_d3.md`,
  checksums in `data/manifests/d3_ridgecrest_2019/`, script `tools/data/ridgecrest_isolated.py`). V-3 runner with
  positive and negative controls (`experiments/exploratory/V3-GEN-REALISM/`), criterion copied from the supervision
  note of 20 November without change. Hi-net script for the laptop (`tools/data/hinet_isolated_fetch.py`; the JMA
  record layout must be checked by eye on the real file before use).
- V-3 Ridgecrest result (`experiments/exploratory/V3-GEN-REALISM/result.md`): 1,752 events; the positive control
  fails on the P residual spread (pick read on the 0.01 s grid; with a sub-sample peak it passes, post hoc), so the run
  has no valid verdict as registered. Injected pick rate is lower in the low SNR bands (P <= 5: -0.27); the injected
  record's own SNR is 0.69 of the real one (the EGF keeps its own noise under the new noise). Injected timing and
  f_an_w agree. Owner decides on the declared sub-sample change and the generator fix.
- D-3 split for the third GCAL confirmation (26 December): analyst-pick list and a declared gcal/v3 split of the
  2,491 events (sha256 of the id with salt `d3-split-v1` < 0.5 -> gcal, 1,266; v3, 1,225), made by
  `tools/data/d3_split.py`; ledger line in `docs/DATA_USE_LEDGER.md`.
- GCAL card (`experiments/exploratory/GCAL/card.md`, declared before any measure): search for a signal operator better
  than the straight and 1-D rays. Exploratory diagnosis on the 19 tune EGF sources (leave one event out, `diag/`):
  the 1-D ray directions are not the bottleneck (polarisation ceiling 0.76 / 0.67), amplitudes are (S/P, decay with
  distance, site); free surface helps uncalibrated; station-phase gains learnt on other events double f in Ridgecrest
  with the same 6 dimensions. Candidates C1-C4 (`src/ttmt/gcal.py`, tests `tests/test_gcal.py`, in CI); cloud
  known-truth controls pass (`controls.json`). Laptop stages `count`, `select` (tune, leave one source out) and
  `confirm` (new catalogued events, never read blocks). Cloud code check of the Ridgecrest half of `select`
  (`select_cloud_ridgecrest_out.txt`): C4 +28.1 % [+2.2, +47.8] over the 1-D ray on 61 tune targets, C1-C3 within
  ±10 %; no candidate is chosen until both sets run. Not used by the model unless an ADR adopts it.
- Arm D of P1: GCAL operator option, OFF by default and not adopted (draft ADR-0014): `operator="gcal_c4t"` with a
  frozen calibration file (`load_gcal`, must declare `not_p1_targets`), C4t = diag(c4 a(x)) G_ray_fs plus station
  delays in the node travel times, `matched_fc` for the matched filter / deflation kernel (2.0 = LEGACY object).
  Defaults give identical detections to main on the arm-D known-truth record
  (`experiments/exploratory/GCAL/diag/armd_default_equivalence.json`); tests `tests/test_p1_arm_d_gcal.py`.
- GCAL Hi-net reading (card §16.1, declared before any Hi-net download is read): `confirm_ext --set hinet` on the
  V-3 isolated list (gcal half), each method with its filter chosen on Hi-net tune; shared core `_ext_measure`
  (Ridgecrest smoke identical before/after); unit test `test_hinet_sample_and_window`; laptop smoke script.
  §16.2: new windows are nm/s (win2sac_32) and get the tune's 2-8 Hz zero-phase band (`hinet_match_tune`); unit check
  on every file; incomplete stations zeroed.
- GCAL laptop run (commit 9059cda, outputs 4f8bee9): `select` chose C4 (Hi-net +70.6 % [+9.5, +175.2], Ridgecrest
  +28.1 % [+2.2, +47.8] over the 1-D ray, tune). Confirmation on new catalogued events: Hi-net n = 1 (below n 15, not
  read); Ridgecrest n = 15, C4 +34.4 % [-7.6, +91.5], controls pass. Zone "near" (card §6): the owner decides.
- GCAL widened confirmation (owner, 2026-12-25): card §13 C4 variants chosen on tune only (`select2`), judged
  against the best 1-D ray reading; card §15 declares, before reading, 150 events of the gcal half of the D-3 isolated
  Ridgecrest list (seed 20261229, detectable +12 % log mean); new stage `confirm_ext` with stops and +/- controls.
- GCAL `select2` (laptop, tune only, outputs 6151914): C4t frozen (score 0.3917 vs C4 0.2806; Hi-net +44.0 %
  [+4.2, +82.9], Ridgecrest +39.2 % [+9.4, +60.6] vs the best 1-D ray reading). Selection among 8 operators, not a
  confirmed result.
- GCAL confirmation of C4t (card §15-§19; owner decisions with their words and dates in the card):
  - Ridgecrest, n 550 new gcal-half events (cloud, 6b22a6a): C4t at 4.5 Hz vs the best 1-D ray at 4 Hz gives
    +73.3 % [+56.1, +91.1], and the controls pass. It is a ratio of median margins, not a detection gain.
  - Hi-net, 66 usable of 80 gcal-half events (laptop, 8ceede9; fallback procedure of §19.9):
    - 2 Hz: +15.6 % [+1.8, +42.2], near.
    - 4.5 Hz: +37.5 % [+21.5, +69.7], passes.
    - The zone depends on the noise reference (§19.8, §19.13), and almost no event clears the threshold.
    - Dropping one station at a time: 4.5 Hz holds; 2 Hz depends on ATKH, ONIH and YNZH (§19.15, exploratory).
  - Owner, 2027-01-01: C4t enters P1 at 2 Hz as the primary cell and at 4.5 Hz as a descriptive cell. The
    calibration file and arm D wiring are on branch `p1/operador-senal`.
- P1 arm S, control 3 of the P1 card (`experiments/exploratory/P1-ARM-S/`), run once as declared (the start of
  7 December left no output): pair recall passes (0.60 / 0.80 / 0.95 / 1.00); the false-split criterion fails
  (C1 14/200, 95 % CP [0.039, 0.115]; C3 27/200 [0.091, 0.190]; C1s 14/200 [0.039, 0.115]; target upper bound
  <= 0.10). Arm S does not enter P1 at thr 23.8 as it stands.
- P1-ARM-S-AUDIT (rule 39), steps 1-3, each declared before its run, on control 3's spent seed (descriptive):
  C1 false splits need the mismatched pulse and the move step (matched pulses 0/200; without moves 5/200 but pair
  recall about 0); the noise-free C3 control splits 11/40; seeds started at their true block times remove every
  clean false split (35 to 0 of 40 with sources on nodes) but at SNR 12 take C3 only from 27 to 18 of 200 and C1
  not at all. The declared reading of step 3 is not met; the seed block-time defect explains 9 of 27 realistic C3
  false splits and the rest is still under diagnosis. `ArmSConfig.reacquire` / `reacquire_seeds` added as a draft,
  default off, not adopted (a wide search moves weak P blocks onto other events' arrivals).
- ARM-S-CAL card drafted (`P1-ARM-S/cal_card.md`), not approved, nothing run.

## 2026-12-07

- RAY1D side by side (`experiments/exploratory/RAY1D/side_by_side.py`, `_out.txt`; descriptive, from the recorded
  `measure.json`, bootstrap by realisation, seed 20261207): median m (CAP6) straight / G_ray, Hi-net 0.260 [0.126,
  0.365] / 0.296 [0.146, 0.517], share of targets with G_ray > straight 0.898 [0.840, 0.959] (n 49); Ridgecrest
  0.524 [0.469, 0.645] / 0.610 [0.525, 0.756], share 0.639 [0.529, 0.746] (n 61).
- P1 arm S runner (pre-P1 checklist B3), `ttmt.p1.arm_s`: the comparator's detections plus the M6 "one against
  two" test on each (seeds at the detections, second atom near the tested one, ADCG move step, thr 23.8 of M6-CAL
  step 3, continuous relocation of split atoms). Known-truth tests (merged pairs split, isolated not split, test off
  = comparator bit for bit); control 3 of the P1 card declared in `experiments/exploratory/P1-ARM-S/card.md`.
- M6-SPLIT-EST3 declared (`experiments/exploratory/M6-SPLIT-EST3/`): known-truth audit of the 17/100 remainder of
  M6-SPLIT-EST2 step 1 on its spent seeds (convergence / splitting / nuisance readings). Controls run: negative
  passes; positive fails as written (tmax 37.2 against a mark of 38 that ignored the truth-start bound), so part 1
  is descriptive only. EST2 step 1 stays failed; no criterion changed.

## 2026-12-06

- M6-SPLIT-EST (exploratory, simulation): the splitting estimator had a search defect; the joint search of
  splitting and S times (JOINT_TS) fails the three declared 1-event checks (positive 0.571, negative 0.100, recovery
  0.323) and recovers 0.946 with 10 events. Search fix for gross onset misreads (`m6split.estimate_iso_split`,
  `adcg_loop(joint_ts=True)`, default off) with a unit test that fails without it. M6-SPLIT-EST2 declared: step-1
  search criterion, then recovery and both controls with 10 events on new seeds, before any arm iii run.
- M6-SPLIT-AUDIT (exploratory, simulation; rules 39 and 40): known-truth audit of the S-splitting constraint.
  Recovery of a known splitting fails (0.209 of stations within 0.02 s and 15 degrees, pass mark 0.80; worse with
  10 isolated events); oracle negative control 7 of 200 (the model with the true splitting does not invent pairs);
  oracle positive control loses 8 of 160 near pairs (0.050, fails at the edge). Reading: the remaining failures lie in
  the estimator of the splitting; it is to be diagnosed before any negative is recorded.
- Formal proofs in Lean 4, sixth set (`formal/`, 182 results, standard axioms only): the second-moment bound
  `E f_s ≤ √6` of Propositions AB.C.1 and AA.9.5 (`GaussSecondMoment.lean`). The transformed components are
  uncorrelated by a sign-flip symmetry of the white noise, each has second moment `≤ 1`, so `E f_s² ≤ dim F` and
  `E f_s ≤ √(dim F)`. The AB.C.1 tail now needs no mean hypothesis (`abc1_tail_six`, `dim F ≤ 6`). Controls in
  `formal/TTMT/Controls6.lean`, including tightness of the second-moment bound.
- P1 arm D runner (pre-P1 checklist B2), `ttmt.p1.arm_d`: raw waveforms and picker probabilities of one record to
  `Detections`. Registered front end and matched filter, M0 whitening of data and operators with the same matrices
  (ADR-0012 in general form), onset engine on the record's 1-D model, M1 prior reader, M6 joint refit and test
  (thr -inf, near 10 km), gate score min(s, pair gain), windows of 6 s origin-time core with 3 s pads.
  `run_tuning_record` reads a tuning-manifest record through `SetReader(set_id, "tune")`. Known-truth tests on
  generated records (`tests/test_p1_arm_d.py`, in CI): the positive control hits 3 of 3 isolated sources (scores 241-305,
  false detections at most 11), noise only gives no detection, picks of the sources over noise-only waveforms score at
  most 4.3 (lowest true hit 241), mirrored station coordinates hit none of the sources whose mirror image is farther than
  5 km (the one source 1.1 km from the axis is excluded), and the default `ArmDConfig` hits 3 of 3 (64 s). The
  `ArmDConfig` values are frozen from this entry; `meta` reports atoms per window, windows at kmax and the gate scores of every atom of each window (pads included). Not run on any
  tuning record; the P1 card (PR #86) governs the configuration.
- P1 card (`experiments/exploratory/P1/card.md`, task P-0), declared before any run and before the runners of our
  arms exist: arms S and D, frozen comparators, endpoint and four-zone reading of ADR-0011/ADR-0013, power estimate,
  six controls (rule 40), validity conditions incl. non-inferiority in C, what depends on the RAY1D and S-splitting decisions. Nothing has been run.
- Formal proofs in Lean 4, fifth set (`formal/`, 147 results, standard axioms only): Gaussian concentration with the
  sharp constant, `P(F ≥ E F + t) ≤ e^{−t²/2}` for 1-Lipschitz `F` (`gaussian_concentration_sharp`), proved through
  Stein's identity (`GaussStein.lean`) and the covariance inequality `Cov(e^{λF}, F) ≤ λ E e^{λF}` obtained by rotation
  (`GaussSharp.lean`), without the Ornstein–Uhlenbeck semigroup. The tail of Proposition AB.C.1 now holds as written,
  without the factor `π/2` (`abc1_tail_sharp`, `GaussMaxSharp.lean`; `E f_s ≤ μ₀` is still a hypothesis). The
  `2/π²` results of 2026-11-27 are kept. Controls in `formal/TTMT/Controls5.lean`, including tightness of the MGF constant `1/2`.
- RAY1D measure stage run on the laptop (`experiments/exploratory/RAY1D/measure.json`, `measure_out.txt`; commit
  d908bf6, env `ttmt`, Python 3.12, 2 min CPU). Controls of rules 39-40 pass in both sets. Gain of the median of m
  (CAP6), G_ray over straight G: Hi-net +13.8 % [95 % -4.3, +53.0] (n 49 targets, 10 realisations), Ridgecrest
  +16.5 % [+2.8, +37.4] (n 61, 10). f_g difference: Hi-net +0.089 [+0.081, +0.099], Ridgecrest -0.010 [-0.038,
  +0.033]. The zone is read by the supervisor.
- EQNet2 stage 1 run on the laptop (checkpoint `eqnet_base_noprompt_v0`, sha 1547df1b, EQNet clone 40a48ed1;
  scales ridgecrest 1e6, hinet 1e-3; 10 + 10 tune records, about 1.5 s each). Wiring controls and the negative
  control (no `--scale` for Hi-net is refused) pass. Signal check (`COMPARATORS/eqnet2_signal_check_out.json`):
  Hi-net passes (median near 0.904 against noise 0.167, n 10 records); Ridgecrest is not evaluable (0 noise windows:
  no 10 s window lies more than 30 s from every true origin: largest gap between origins 38.5-43.3 s, edge stretches
  1.6 / 10.1 s; `COMPARATORS/eqnet2_signal_gaps.py` and `_out.txt`). In Hi-net the one noise window per record is the
  record's last 10 s (45.5-46.7 s after the last origin), so its pass rests on 10 edge windows only and is weaker
  evidence than the near side. Wiring controls in `COMPARATORS/eqnet2_stage1_controls_out.txt`. By
  the declared stop rule stage 2 is not run; another noise window needs an owner-approved amendment (rule 14).

## 2026-11-27

- WHITEN-REVIEW re-run with the ADR-0012 code (`WHITEN_Q=adr0012`, `ttmt.radiation.node_operators` with weights
  1 / scale): the four per-subnet outputs and `out_analyse.txt` are identical to the recorded ones; no number changes.
- Formal proofs in Lean 4, fourth set (`formal/`, 111 results, standard axioms only): Gaussian concentration for
  1-Lipschitz functions on any finite-dimensional inner product space by the Maurey–Pisier rotation argument
  (`gaussian_concentration`, constant `2/π²` instead of the sharp `1/2`), the maximal inequality for sub-Gaussian
  variables, and the full tail of Proposition AB.C.1 (`abc1_tail`, factor `π/2` in both terms; `E f_s ≤ μ₀` is a
  hypothesis). Controls in `formal/TTMT/Controls4.lean`.

## 2026-11-24

- M6-SPLIT2c (exploratory, simulation): the S-splitting constraint after the audit of 23 November, which found that
  `m6split.free_one_event` mis-fitted the one-event alternative under splitting (fix `atom_start`, default off,
  test in `tests/test_m6split.py`) and a linear-interpolation delay in the split generator (exact delay in
  `gen_fix.py`). Window-only arm: 5 of 200 control scenes split (passes), recall 123 against 145 of 160, AUC 0.870
  (fails). Arm shared with isolated events: 16 of 200 (fails), 134 of 160, AUC 0.927. M6-SPLIT2, M6-SPLIT3 and
  M6-SPLIT2b (21-22 November) stay recorded as run.
- AUDIT-NEG (`experiments/exploratory/AUDIT-NEG/`): retroactive audit of the recorded negatives under rule 39, with
  known-truth positive and negative controls (9 controls, 13 criteria, all pass) and a classification table. N-1 is
  contaminated by the whitening defect of PR #68. R0, R1 and the G-M5b reading of ACAP are contaminated too, and C18a
  was already withdrawn (E50). M5-ACAP (G-M5a), the M5 product e-value and M2-GP stand. N-2 and the S_avg step of M5
  are not audited yet: N-2 lacks its known-truth control (laptop), and the S_avg excess on fake noise does not
  reproduce outside the `run_c.py` pipeline. Re-runs are proposed in order.
- Formal proofs in Lean 4, third set (`formal/`, 82 results, standard axioms only): the Gaussian tail of Proposition
  E.2. Laurent–Massart upper and lower tails for weighted chi-square sums (`LaurentMassart.lean`), rotation
  invariance of i.i.d. `N(0,1)` and the spectral form of a quadratic form (`GaussianRotation.lean`), and the full
  bound `P(RSS₁ − RSS₂ ≥ tr((P₂−P₁)C) + 2√(v⁺τ) + 2aτ + 2√(v⁻τ)) ≤ 2e^{−τ}` for noise `ε = L X`
  (`gain_null_tail_rss`). Controls in `formal/TTMT/Controls3.lean`. Docstring of `score_sub_le_blocks` corrected
  (general form, not AA.9.5(c)).
- Formal proofs in Lean 4, second set (`formal/`, 40 results, standard axioms only, `formal/axioms_out.txt`):
  - AB.C.1, deterministic part, complete in Euclidean spaces: the reading is 1-Lipschitz from the white noise
    (`readingMap_lipschitz`, the bridge noted in the review of PR #77), the radial maps (identity, cap, logarithmic)
    are 1-Lipschitz, and `F = max_s ‖Q† φ(A_s z)‖` is 1-Lipschitz.
  - Lemma AA.9.1 from orthonormal-or-zero columns; AA.9.2 (influence), AA.9.3 (saturation bound) and AA.9.5(c)
    (contamination, `2c√m`).
  - AB.A.2 margin zero; E.2 mean `E[gain] = tr((P₂−P₁)Cᵀ)` and `tr(C P) = λ_r dim P`.
  - Controls in `formal/TTMT/Controls2.lean`; AB.A.9 positive control now computed directly.
- Formal proofs in Lean 4 (`formal/`, Lean and Mathlib v4.35.0) of the deterministic cores of four results, with no
  `sorry` and only the standard axioms (`formal/axioms_out.txt`): Proposition AB.A.9 (zero cross product of P
  amplitudes), Proposition E.2 of the M6 test at fixed times (the null gain is the noise form `εᵀ(P₂−P₁)ε` and does not
  depend on the event), Proposition AB.C.1 (the reading is a contraction, so κ becomes 1; Lipschitz composition and
  finite maximum) and Proposition AB.A.2 (superposition). Each theorem has a positive control, and negative controls show that the hypotheses named in
  `formal/TTMT/Controls.lean` are needed (counterexample when one is dropped).
  What each formal statement leaves out is listed in `formal/README.md`. New CI job `lean`.

## 2026-11-23

- ATLAS-0 card: Hi-net amplitude factor of amendment 5, erratum 2, item (c): the Hi-net sets are velocity in nm/s
  (raw minute and channel table of 2012-09-02 checked on the device), so `--scale hinet_2012=1e-3`; declared: the
  SAC are band-limited to about 2-8 Hz, their times are JST, and the borehole stations have frame depth 0. EQNet2
  trials may start after it is merged.
- ATLAS-0 amendment 5: phasenet+harpa, 60 trials without terms in `tuning_ledger_a5.csv` (59 ok; trial 2 failed
  inside HARPA) and the frozen best `frozen/phasenet+harpa_a5.json` (trial 44, objective 0.188142).

## 2026-11-21

- SAP v0.3 (`docs/protocol/PHASE6_SAP.md`, Section 11 lists every change): ADR-0013 levels are descriptive zones of
  the point estimate, not tests; +0.05 in T planned for R3 only (about 1 000 targets in T, between about 6 000 and
  70 000 catalogued events); R2 serial-dependence rule (lag-1 autocorrelation > 0.2 -> 2-hour blocks); deployable
  hypothesis not tested with fewer than 37 hours; ledger path. Items 2, 4 and 6 approved by the owner on 21 November
  2026, 01:51 UTC ("Apruebo los tres"). Conformance checklist items 25-27 added. No R2 or R3 data read.
- WHITEN-REVIEW: owner's decision recorded, M5 `--local` not re-run.
- Appendix AB, revision of 21 November (no proof of the first version changes):
  - Conjecture AB.A.8 refuted numerically and replaced by numerical result AB.A.8 (smallest Fisher eigenvalue of a
    co-located pair of order dtau^4 and dtau^6; information on dtau of order dtau^2 and dtau^4).
  - New Propositions AB.A.9 (P arrivals carry no first-order term) and AB.A.10 (S splitting with a free fast axis
    lowers the S residual to fourth order), both in review.
  - New Proposition AB.D.6 (background-window null that keeps the dependence between stations) and Remark AB.D.4'
    (misspecified operator).
  - Limits stated for AB.B.3, AB.B.5, AB.C.2 (independent blocks, a reading rule blind to directions, multiplicity),
    AB.D.2 (dependence; what e-BH covers) and AB.D.3 (liberal under correlated noise), and a pulse per arrival in AB.A.6.
  - New scripts `check_rederive_bcd.py`, `check_assumptions.py` and `check_fisher.py` in
    `experiments/exploratory/THEORY-5/`, all synthetic, each with its output.
- Thesis: the Appendix AB paragraphs of Section 4 carry these limits and results; evidence rows E17 to E20 added.
- Appendix AB, after independent review of 7a9e75d:
  - A.3(a) uses inf/sup. The two-pulse residual is not continuous on the diagonal t_P = t_S, so the minimum need not
    be attained, and the one-pulse value there is a convention, not a limit.
  - A.9 is stated with the take-off and receiver directions.
  - A.10 swaps the axis when the delay comes out negative.
  - D.4': all 8 stations are beyond the SV critical angle.
  - D.6: the test window is chosen blind to content too, and a scan needs a multiplicity correction. Masking must drop
    whole windows; the segment-zeroing masks of N1-STACK and FE-FIX make the p-value liberal.

## 2026-11-20

- M6-SPLIT (exploratory, simulation; director's request of 20 November): S-wave splitting as a constraint inside
  the M6 joint fit, per station (phi_i, delta_i <= 0.2 s, common to all atoms, in both hypotheses;
  `src/ttmt/v2/m6split.py`). Declared before the run, run once. Validity fails: 24 of 200 single-source control
  scenes split (limit 12); near-pair recall 0.744 against 0.894 without splitting (cost 0.150, the boundary of the
  "useful" zone); AUC 0.885 (< 0.90). Split data without the constraint: 39 of 200, 0.613, 0.740. G-M6a does not
  run with this model.
- ADR-0013 (accepted by the owner on 20 November, 12:41 Bogotá): minimum acceptable gain in T of more than 2 points (Δ_T > 0.02,
  point estimate), from the thesis director as relayed by the owner on 20 November. The 5-point target of ADR-0011
  stays. The ADR-0011 zone below the target is split at 0.02, and between 0.02 and 0.05 the line continues without an
  owner decision. Validity thresholds and ADR-0008 are unchanged. Nothing has been run.
- WHITEN-REVIEW (`experiments/exploratory/WHITEN-REVIEW`, card declared before running, commit 1c9f0ef): code audit
  of every result the whitening mismatch of PR #68 could touch. Affected: R0, R1, C18 b-j, G-M5b Ridgecrest. Not
  affected: C18a and G-M1a (per-station readings, no subspace), the M6 simulations (equal noise sd), Task 2M.
  M5 `--local`: median per-station level ratio on i.i.d. noise 1.085 / 1.106 / 1.120 for 4 / 6 / 8 stations; the
  M5 networks have at least 8 stations, so by the rule written before running (> 1.10) it is affected and listed for a
  re-run. Post hoc: f loss < 0.005; the owner decides whether to re-run. C18b re-run on the Ridgecrest calibration segment with Q from diag(1/scale) G (data fetched from GitHub at
  the data card's commit, checksums match): frozen REG and NOCAP reproduced exactly; for the uncapped score
  (primary) the defect does not explain the failure (AUC +0.011 [+0.001, +0.025]); for the registered capped score
  it explains part of it (+0.079 [+0.027, +0.136], from below chance to about chance); after the fix neither score
  separates real events. Thesis draft note updated; the "[whitening review]" markers stay.
- M6-SPURIOUS (calendar M-2, card and amendment 1 declared before reading): cause of the ~5 % positive spurious pair
  gains of M6-CAL. Positive scenes of 600: one source 28 mismatched / 0 exact; with neighbours 26 / 11 (McNemar p
  8.3e-3). Reading of the rule: no clear cause; the tail is a declared limit of M6 in simulation. Descriptive: with
  one source the tail is entirely pulse mismatch; with neighbours a part remains with exact pulses.
- `docs/GLOSSARY.md` (rule 27): one definition per term; three SNR meanings in use named apart (SNR_blk, SNR_net,
  SNR_med); the two scoring modules (`ttmt.stats`, `ttmt.scoring`) described with an open item.
- `docs/DATA_USE_LEDGER.md` (rule 28, calendar T-4): every read of a held-out or evaluation set so far, and the
  attempts per line of work as the cards state them.
- ADR-0012 (owner's decision of 18 November, "Arreglar pesos y correr el piloto"): operator weighted like the data,
  Q of diag(1/sd) G. `ttmt.radiation.node_operators(..., weights)`, `station_weights`; `ttmt.r1.Net(..., weighted_q)`
  and `ttmt.r1 p1 --weighted-q`. Off by default: the registered R1 path is unchanged. Band unchanged. Tests in
  `tests/test_adr0012.py`. Error E66.

## 2026-11-18

- ATLAS-0 card: hash line of amendment 5, erratum 2 (PR #66 merged as 5880ff1), which also states that no EQNet2
  trial starts before the Hi-net amplitude-factor line, since every trial reads the whole tuning partition.

## 2026-11-17

- `FE-FIX` (owner's choice of 17 November "Arreglar antes del piloto"): card and script. Step 1 (geometry only): no
  block with S-P < 0.75 s, P/S overlap is not the cause of the chain loss. Step 2 declared (chain element by element;
  supervisor's check of Q from diag(1/sd) G); cloud part: real geometry and model with sd = 1 give 0.999 / 0.998.
  Step 2 on the laptop (24b2e4a): only the per-station sd normalisation with an unweighted Q lowers f (0.705 / 0.771);
  with Q of diag(1/sd) G, f is 0.999 in both sets.
  Step 3 on the laptop (7f1cc44): band chosen by detection margin, 0.5-6 Hz at 100 Hz without Ricker; against the
  weighted R1 reference, Hi-net +112 % [-9 %, +261 %] (passes by the rule), Ridgecrest -17 % [-48 %, +9 %] (no gain;
  reading check 0.18 < 0.4, flagged). gdiagw (N-1 with weights): f_emp 0.078 / 0.060.
  Merged as a record (owner, 6 December): its conclusion entered the model through ADR-0012 (PR #73); the band is
  unchanged and nothing else runs in FE-FIX.
- EQNet2 stage 1 on the tuning partition: `experiments/exploratory/COMPARATORS/eqnet2_stage1.py scores` writes the
  network scores of every tuning record and `tune_eqnet2.json` with the inputs of EQNet2's published continuous run
  (E, N, Z at 100 Hz; amplitude in um/s through a required per-dataset `--scale`; station longitude and latitude by
  inverting `Dataset.to_xy`; published `--sort` order); `eqnet2_stage1.py run` is the tuning of stage 2 into
  `tuning_ledger_a5.csv`, so `tune_cli.py` and `pipeline.py` (frozen at the amendment-6 tag) do not change. ATLAS-0
  card: "Amendment 5, erratum 2" records these inputs and the 4096-sample windows. No record read yet.
- Thesis: every figure of the thesis detector on real seismicity (R0, R1, the Ridgecrest explorations C18, gate G-M5b)
  marked **[whitening review]**, with a draft note, after the whitening mismatch found in PR #68; Task 2M, C18f and
  G-M5c divide by one deviation per window and are not marked. Nothing deleted or changed.
- ST-RETUNE run under ATLAS-0 amendment 6 (60 trials per method, cloud CPU): PyOcto 0.2589 -> 0.2814, GaMMA a4
  0.2356 -> 0.2838 in the tuning objective; H holds for both, pivot not triggered; paired sign test over the 60
  shared parameter sets p = 4e-4 (PyOcto) and 1e-6 (GaMMA). Frozen `_a6` configurations chosen under item 3 and
  recorded in the ATLAS-0 card. Machine check: the frozen configurations without terms reproduce their ledger values
  exactly in the cloud.
- ATLAS-0 card: the amendment-5 erratum line, which the revert and reapply of PR #53 left after amendment 6, moved
  back to the end of amendment 5 and labelled "Amendment 5, erratum". Wording unchanged (one line rejoined); the
  amendment-6 text is byte-identical to the tag `reg/ATLAS-0/amendment-6`.

## 2026-11-16

- `N1-STACK` (exploratory, owner's choice of 16 November "Priorizar eventos débiles"): card and script of the
  pre-test of the signed stack for weak events, declared before running. Card = the supervisor's design, plus a
  design revision made before any run: the tuning partition has one 300 s noise block per set, so the threshold at
  30 false per hour comes from 100 time slides (catalogued arrivals masked per station) and the main threshold is the
  larger of the slide and unslid ones. Nothing has run on project data.
- `N1-STACK` attempt 1 (laptop, uncapped S_mt, 1950aeb): baseline reproduced; stopped at the positive control
  (Hi-net 0 of 6, Ridgecrest 20 of 30, needed 0.90); no R computed. Supervisor's decision (owner's approval
  requested): rerun with the registered cap 6, strongest-station diagnostic of the noise maxima, pooled control;
  R printed only with `--read` after the approval.
- `N1-STACK` attempt 2 (CAP6, owner's approval of 16 November, 061d8d8): pooled positive control 0 of 36 ->
  instrument not valid by the declared rule; no R computed. Diagnostic: the slide-null maxima come from one station
  (median share 0.99 Hi-net, 0.79 Ridgecrest). Measured after the run: only about a fifth of the read energy of
  detected EGF events falls in the analytic moment-tensor subspace (0.26 Hi-net, 0.21 Ridgecrest).
- `N1-STACK` diagnostics (owner's approval of 16 November, 028aa3f): empirical-G fraction f_emp 0.29 (Hi-net, n 6)
  and 0.03 (Ridgecrest) -> by the declared rule the cause is the vector reading (band not separated); the
  analytic-G chain control gives 0.69 and 0.77, middle zone, no conclusion.
- `N1-STACK` band check (owner's approval of 17 November, 2508ddf): f_emp read at 2-20 Hz 0.569 (Hi-net, n 6)
  and 0.597 (Ridgecrest) -> does not separate by the declared rule; review checks: station order matches in all
  36 hits, block-norm rank correlation positive (+0.42 to +0.72), gcheck noise-free f 0.705 / 0.771 (descriptive).
  Supervisor reading: two causes at once (band, large effect; reading-chain loss ~0.25, cause open). N-1 closed.
- ATLAS-0 amendment 6 written into the card (`append_amendment.py`, text of `ST-RETUNE/amendment-6-draft.md`, dated
  16 November 2026), after amendment 5 was anchored (`reg/ATLAS-0/amendment-5`, 351695c). Station terms as a fixed
  preprocessing step where an independent calibration set exists; 60 trials per method in `tuning_ledger_a6.csv`.
  No trial with terms has run. Tag `reg/ATLAS-0/amendment-6` follows the merge of PR #53.
- ST-RETUNE, point of the independent review of PR #53: amendment 6 draft, item 2, and `ledger.require_ledger`
  now say that a comparator of amendment 5 (HARPA) takes station terms only in `tuning_ledger_a6.csv` and only after
  its 60 trials without terms are in `tuning_ledger_a5.csv`.
- ATLAS-0 amendment 5, erratum line (second freeze stage): the EQNet2 commit is merge a080a66 (PR #62); one
  declared difference, the adapter's top-K cap uses the record length instead of the span of candidate and pick
  times. No EQNet2 trial has run.
- `ttmt.associate.eqnet2_assoc`: EQNet2 (AI4EPS/EQNet develop 40a48ed1, weights EQNet2-v0 base, no prompt) as a
  waveform comparator in two stages: network scores stored once per record (GPU), threshold and EQNet2's "time"
  clustering per trial (CPU), following `metrics_continuous.py` (max-pool peaks, top K, overwrite, medians). Space
  `EQNET2` (wf_threshold, wf_min_interevent: per-station peak distance and clustering DT) for ledger a5. Tests use synthetic
  scores and a stub network only; no partition read. Entered as merge a080a66, recorded in the amendment-5 erratum.
- `N2-REPICK` run on the laptop (140 s, GPU). Declared reading: LOW zone (net S - K = -8 of 120, 95 % interval
  [-23, 7]); the target is not met. With the partner removed exactly, 88 of 120 targets still have fewer than 6
  picked arrivals (50 have none). The card records a defect of its own control below 0.5 s and the ceiling S = 32
  of 120 as effect size. No registered number changes.
- `N2-REPICK` after the independent review: same-machine control added and rerun (K_local = K = 40 in all rows; net
  -8 again). Step 2, declared before running: AUC of the per-channel peak ratio between recovered and not recovered
  targets 0.718 [0.593, 0.865], low-signal hypothesis partly supported; Hi-net recovers 5 of 54 against 27 of 66 at
  Ridgecrest at the same signal level, unexplained.

## 2026-11-15

- `N2-REPICK` (exploratory, approved by the owner on 15 November): card and script of the ideal "pick, subtract,
  pick again" test on the tuning partition, declared before the subtraction is run. The baseline stage shows that
  40 of the 120 T targets lost at the picker reach 6 picks once the partner's arrivals leave the truth (assignment
  effect, no subtraction). Target on the net count in three zones (>= 40, 15-39, < 15).
- ATLAS-0 amendment 5 written into the card (owner approval 15 November): EQNet2 (develop 40a48ed1, weights
  `eqnet_base_noprompt_v0.pth`, SHA-256 1547df1b...55a1) and PhaseNet+HARPA (7adf666) join the core set, 60 trials
  each in `tuning_ledger_a5.csv`, EQNet2's event-grouping interval log-uniform in [0.1, 5] s (amendment 1 rule). No
  trial of either method has run. Tag `reg/ATLAS-0/amendment-5` follows the merge.

## 2026-11-15

- ADR-0011: stop rule for the overlap line, approved by the owner on 15 November. After block M and one picker
  fine-tune given to every method, P1 is re-run on the tuning partition; if the better of our two arms does not beat
  the best frozen comparator by at least 0.05 in recall in T (point estimate, LOC+T-V, 30 false detections per hour),
  the result is reported as "does not meet the registered target", with its size and interval. The + 0.05 is an
  ambition target (rule 36): a real smaller effect (interval excluding zero) or a clear failure goes to an owner
  decision with the numbers in view, not to automatic abandonment. Validity thresholds are unchanged.
  No registered criterion changes.
- ST-RETUNE, before the run: `run_retune.py` (check, smoke, full, read; refuses any trial without the tag
  `reg/ATLAS-0/amendment-6`) and `append_amendment.py` (amendment 6 into the card, after amendment 5). The card
  states what the run can show: the 0.01 of the rule is below the sampling and search noise, and a paired comparison
  over the 60 shared parameter sets is fixed as the secondary reading. No trial has been run.
- `M6A-REALNOISE/run.py` and card brought to criterion 2 of G-M6a (exploratory; nothing run but smoke tests with fake
  noise; G-M6a not run or read). No threshold calibration: m6 keeps every candidate, all scenes of an arm (200 fresh
  controls + 240 pairs) are pooled and the exact-FROC operating point at 30 false/h sets the threshold (8.1 s of
  origin times per scene). Gate score of a tested atom min(s, pair gain), chosen by the owner on 15 November 2026,
  14:05 UTC (gain alone printed as secondary). Bootstrap by scene, stratified, with operating points re-chosen in
  each replicate (ADR-0008 item 5; found by the independent review of PR #58). False splits at thr 23.8 descriptive.

- CR-16 flags: `ttmt.qc.teleseism_windows` (rule fixed before any flag: ComCat M >= 5.5 anywhere, iasp91 first P
  - 30 s to distance / 2.5 km/s + 600 s; test in `tests/test_registry.py`) and `tools/data/teleseism_flags.py` for
  the development spans used by time-slide nulls (2M noise days of Alto Tiberina, R0, R1).
- Reservation amendment (sealed SHA-256 996f70ad... -> c0deacc5...): Antelope Valley 2021 and Bodie 2020 fail
  criterion 4 (6 and 6 three-component stations within 50 km on the sampled day; GM.AE01-06 have no archived data)
  and are withdrawn but kept sealed. By the replacement rule written before the search (same criteria, ComCat
  regional catalogues 2020-2026), `conf_kilauea_2024` (HV, 36 stations) is confirmatory and `conf_magna_2020` (UU) the
  spare. New `tools/data/criterion4_stations.py`; `scan_catalogue.py --types`.
- CR-04 measured on Ridgecrest 2019 with the QTM catalogue (`experiments/exploratory/CR04-PREVALENCE/ridgecrest_qtm/`,
  laptop run, pre-run decisions written first): Y = 1.50 %, 1.67 % and 1.42 % for k = 4, 6 and 8 (95 % intervals of
  about +-0.1 points; 111,918 events, 21 days; epochs only), against a Poisson reference of 17-19 %, so the claim
  states both values; Y is a lower bound. Fix: `traveltime.first_arrival` gave infinite times for sources at or above
  the surface (217 QTM events), now the surface direct wave (test in `tests/test_prevalence.py`); `run.py` writes LF
  so the recorded SHA-256 matches the file on Windows. First run kept in `run1_before_fix/`.
- Real data: checksums of the laptop downloads (NN StationXML for the Antelope Valley and Bodie discs, ComCat
  M >= 5.5 2010-2026, QTM Ridgecrest) in `data/manifests/laptop_meta_2026-11-15.tsv`; download scripts
  `tools/data/laptop_fetch.py` and `tools/data/hinet_jma_fetch.py` (JMA phase readings; the NIED account is active).
- Thesis: the [pending #45] mark and the draft note removed after PR #45 merged. The G-M5c sentence now says it
  failed on the noise of both 2M seeds (three days: 101231; 100210-11), not on one day.
- Comparators added after registration 1 (T4.17, PR #51; no registered number changes). HARPA (Nat. Commun.
  17:8140, 2026; phase_association 7adf666) wrapped as an associator (`harpa_assoc.py`: common 1-D model as a
  differentiable table, P and S, serial and seeded; space of three associator parameters on ranges the card already
  uses; own ledger `tuning_ledger_a5.csv`, proposed amendment 5, no trial before it is anchored). EQNet2 status and
  provenance only: code AI4EPS/EQNet develop 40a48ed1, weights EQNet2-v0 with sha256 (`gpu_weights.sha256`),
  training data CEED NCEDC subset through 2022 (`provenance.py`). E65: `traveltime.first_arrival` fixed for sources
  on a layer top; the registered R1 path keeps the pre-fix times (`traveltime.frozen`, bit-identical), declared in E65.

## 2026-11-14

- CR-04, catalogue bound (exploratory, `experiments/exploratory/CR04-PREVALENCE/origin_pairs/`): in the SCSN
  catalogue of Ridgecrest (30 days, 28,060 events) 1.89 % of events have another origin within 1 s, against 3.7 % for
  a Poisson process at the local rate (ratio 0.41-0.70 across rate windows, magnitude cuts and start days,
  `sensitivity.py`); the reading "the catalogue misses between about a third and a half" is a hypothesis. The registered
  CR-04 measurement is unchanged.
- Follow-up of the independent review of PR #46 (exploratory; no registered number changes). M6-CAL card: step 3 no
  longer reads "PASSES" (fresh seeds: 25 of 300, above the 0.10 bound); step 4 declared before running (fixed level
  with margin against the gain used as a ranking score; sets and seeds new), `M6-CAL/run_step4.py`.
- G-M6a false-split gate derived from a declared rate and its power: at most 12 of 200 fresh control scenes
  (one-sided test of rate >= 0.10 at level 0.032, power 0.796 at 0.05). The earlier change from "<= 2" to "<= 4 of 40" was an
  undeclared relaxation and is withdrawn; `M6A-REALNOISE/run.py` now counts scenes, not atoms. Nothing run.
- M6-CAL steps 4 and 5: a fixed threshold does not bring false splits to the target (14 to 19 of 300 across the
  grid); the gain as a ranking score is adopted by the rule declared beforehand (AUC 0.977, confirmed on the unread
  set B at 0.980, 0.967 at SNR 8). G-M6a: the two changes of declared criteria (false splits at most 12 of 200
  scenes; main criterion recall at the registered budget with the gain as score) approved by the owner on
  15 November 2026 and recorded in `M6A-REALNOISE/card.md`.
- `STAGE-LOSS-B1`: scripts and outputs of the duplicator control at the registered operating point and of the oracle
  runs of PyOcto and GaMMA on the tuning partition. Reading 1 of `STAGE-LOSS/README.md` (the pair merge is
  structural) retracted for PyOcto: it is travel-time misfit (T 0.60-0.67 with picks at its own model times).
- M6 cards: "SNR 12" in the M6 simulations is the per-block peak over the robust noise sd, not the network
  sqrt(E) of Appendix AB (a factor of about 2.7 apart).
- Phase-6 analysis plan v0.2 and OSF draft (plan v2.11, points 1 to 3, approved by the owner on 14 November): the
  e-value guarantee is dropped after G-M5c (PR #45) from `PHASE6_SAP.md` 7.6, the R3 registration draft and the OSF
  draft; false detections near events are a measured rate with no guarantee, cause pending T4.27. The OSF draft also
  fixes the model's order-statistic arm (cap 6 or NOCAP) through T4.26 before the freeze and lists the stopped
  amendment-3 ledger as kept and not used. Point 4 (duplicator at U[0.05, 0.5] s) is withdrawn; ADR-0008 item 3 is
  unchanged. Nothing was submitted to OSF.
- T4.20 / T4.22 / T4.24 / T4.25 run (cloud, CPU, read-only copy of the tuning partition; both frozen objectives
  reproduced exactly). Ceiling in C: the ideal moment-tensor detector would recover 0.75 of the C targets PyOcto
  misses (0.77 Hi-net, 0.73 Ridgecrest; 0.76 for GaMMA a4) and no comparator hit lies below detection probability
  0.5, so by the rule fixed before the run C is recommended as a secondary superiority hypothesis (power computation
  and amendment still to do). Station terms: the acceptance criterion fails (Hi-net isolated recall with oracle picks
  0.54, needed 0.85). The registered cross-fitting leaves Hi-net with no term (7 sources, 5-7 per realisation), and
  in-sample terms reach only 0.65: the Hi-net misfit is not static. With PhaseNet picks no estimate of the terms and
  no tolerance tried raises PyOcto above its frozen T of 0.206, and GaMMA falls; with oracle picks PyOcto gains
  (T 0.17 to 0.30-0.33). New `station_terms.fill_missing` (tested) and `T420-CEILING/terms_variants.py`. Results in
  the card and in `results/t420_ceiling/`.
- ST-RETUNE (design and pilot, no retuning run): card `experiments/exploratory/ST-RETUNE/README.md` with the
  hypothesis, reading rule, risks, pivot criterion and a draft of ATLAS-0 amendment 6 (not anchored). New
  `station_terms.from_catalogue` (tested) and `catalogue_terms.py`. Pilot on Ridgecrest with SCSN analyst picks of
  9 July 2019 (720 events, independent of every target): terms for 11 of 11 stations, correlation 0.91 with the
  injected ones, median residual of the injected arrivals 0.172 to 0.093 s; frozen PyOcto with PhaseNet picks
  unchanged (T 0.202 against 0.206, C 0.328 against 0.311), with oracle picks T 0.17 to 0.31. Hi-net has no
  independent set.
- ST-RETUNE after the independent review: registered terms from days 190-196 (`terms_ridgecrest_2019.json`, 3133
  events; within 0.028 s of the one-day terms), amendment 6 rewritten (`amendment-6-draft.md`: single configuration
  for the model, Hi-net without terms for every method and the fairness caveat, pivot inside the text, fuller
  disclosure, TOW2 S flagged as not static). Runner hook `run_pipeline(terms=)`, `tune_cli.py run --terms` and
  `ledger.require_ledger` with `tuning_ledger_a6.csv` (tests). No tuning trial run.
- Supervision review of the open work (exploratory; no registered number changes). M6-CAL rerun on fresh seeds with
  the step-3 settings frozen: 25 of 300 scenes with neighbours split ([0.055, 0.121]), so the 5 % of step 3 does not
  hold out of sample (7 % over both runs); card updated, `M6-CAL/run_fresh.py`. The duplicator column of pair-only
  cells is declared descriptive: the control of ADR-0008 item 3 holds at the registered operating point (duplicator
  of frozen PyOcto on the tuning partition: T 0.07-0.12 against 0.206) and stays as written.
- `M6A-REALNOISE/run.py` brought to the M6-CAL settings before any real run (kmax 4, `near_km` 10, operating-loop
  threshold, LOC+T-V through `hits_loctv`); it still scored with the plain LOC+T `hits()` of M6-JOINT (CR-29). Card
  updated; G-M6a is not read until split S is handled and the threshold is calibrated on real isolated events.
- M2-GP card: note that the 30 % gate sat at the measured noise floor (reducible share 0.31-0.33).

## 2026-11-09

- T4.20 / T4.24 / T4.25 (exploratory, tuning partition, card `experiments/exploratory/T420-CEILING/README.md` written
  before the run): `ttmt.detectability` (detection probability of the ideal network subspace detector, p = 1, 6, K,
  union-bound threshold at the objective's 30 false detections per hour, energy bounded below by the card SNR) and
  `ttmt.associate.station_terms` (static per-station, per-phase terms from the injected sources, cross-fitted by
  realisation, applied to picks before association). Script `ceiling_c.py`; decision rule of T4.22 fixed in the card.
  Tests `tests/test_detectability.py` (in CI). Run on 14 Nov, see above.
- Thesis: the [pending #43] marks and the draft note removed after PR #43 merged.
- Thesis, critique pass 2: CR-32, "ACAP with c in {3, 5} failed" instead of "retired", and the cap of 6 kept although
  it ranks below chance on held-out Ridgecrest (Table 2 row "new", future-work item 3); CR-33, Appendix AB.D summary
  says the e-value was not calibrated on real noise (pending PR #45), so no universal threshold or guaranteed
  false-detection control is claimed; CR-34, EQNet2 sentence corrected (temporal event stacking, polarity to SKHASH,
  no MT consistency in its loss) and false-detection control not used as a difference from it.
- Thesis, Section 2: HARPA (Nat. Commun. 17:8140, 2026), VORA (arXiv 2607.10450) and EQNet2 (arXiv 2610.17404) cited;
  the novelty is stated as a common moment tensor imposed across stations during detection and deflation, not the use
  of polarity, which EQNet2 also predicts per station.
- M2, first version (plan T4.8, exploratory): `ttmt.v2.m2`, per-(station, phase) Gaussian-process term (Matern 3/2,
  GLS mean, marginal likelihood, optional white level per reading-quality group) on a 1-D medium, `TravelTimeModel`,
  `fit_station_gp`, `time_blocks`; tests `tests/test_m2.py`. `tools/fetch_scedc_phases.py` fetches SCSN analyst picks
  of the Ridgecrest 2019 sequence from the public SCEDC bucket. Exploration M2-GP (gate G-M2): FAILS. Held-out MSE
  drop against the constant term 0.150 (days 190-196) and 0.191 on the confirmation days 197-203 of the declared
  second step (gate 0.30); coverage of +-2 sigma 0.94 passes. The robust spread falls 28-36 % and the best picks reach
  0.25-0.30: the mean square is held by the heavy-tailed pick noise (drop bound 0.31-0.33).
- M6 after the theory review T5.2 and the adversarial pass 2 (CR-29, CR-30, CR-37): the one-event alternative of the
  resolvability test is now fitted jointly (P and S together, +-1 s, neighbours refitted; `free="joint"`, default),
  z_e^2 no longer justifies the threshold, `hits_loctv` and `duplicate_atoms` score M6 with LOC+T-V and the duplicator.
  M6-BIAS: with neighbours the old alternative inflated the false-split gain (p95 161 against -23). M6-CAL
  (simulation, kmax 4, mismatched pulses): a threshold calibrated on controls split 15 % of the scenes with
  neighbours; calibrated on the operating loop, 10.5 %, half from atoms outside the test radius; with the radius at
  10 km and thr 23.8, 5 % [2.4 %, 9.0 %]. Near-pair recall (LOC+T-V) +0.30 to +0.50 over the greedy loop with the
  5 km exclusion. The duplicator control fails in 4 cells because it uses the true dtau (diagnosed by the review;
  fix pending the owner).
- M6A-REALNOISE (gate G-M6a with real noise, provisional until the review of A.1/A.3, T5.2, and the M6 test theory,
  T5.6): card and script declared before the run.

## 2026-11-08

- M5 decision step (exploratory, ADR-0010 pivot): `ttmt.v2.m5` with the mixture e-value S_mix (theory D.2) and
  Student t, gaussian and radial (kernel bulk + Pareto tail) backgrounds; tests `tests/test_m5.py` (in CI).
  Exploration M5-EVALUE, gate G-M5c, on Task 2M real noise (owner's laptop, CPU): FAILS on both seeds at p = 1e-3
  (radial background 5.8e-3 on 101231, 1.2e-3 on 100210-11; passes at 1e-2); the gaussian background fails by two
  orders of magnitude on the transient day, as D.1(a) predicts. The declared second step found the cause in
  dependence between blocks (simultaneous tails across stations, 1.7x the independent rate), not in the marginal,
  and pivoted to M7 by its rule; the held-out confirmation day stays unused. A third attempt, the average of
  per-station e-values (valid under any dependence across stations), already misses the level on a fake i.i.d. null
  (1.4e-3 at 1e-3), so it was not run on real data. Negative result recorded; the decision rests on M7.
- Thesis (pending PR #43): the ACAP result in Table 2 (row "new") and future-work item 3: G-M5a fails on both 2M seeds,
  G-M5b passes on CAL and fails on the held-out Ridgecrest EVAL (N4 0.616); cap-6 saturation confirmed (0.39-0.42);
  ACAP retired, cap 6 kept.
- Thesis: Section 8 reports the amendment-4 GaMMA tuning (60 of 60 valid, best 0.2356 against PyOcto 0.2589); with one
  search per method and no intervals neither is ordered above the other.
- M5-ACAP closed: ACAPF = ACAP(3, floor 6) is identical to ACAP3 (the floor never binds; the read-vector median in
  noise is above 2, so the earlier diagnosis of a cap tighter than 6 was wrong). ACAP fails G-M5a on seed 2718
  (-0.020 [-0.041, +0.009]) and seed 3141 (-0.013 [-0.053, +0.028]) and G-M5b on the held-out Ridgecrest EVAL segment
  (N4 0.616); it passes G-M5b on CAL. The cap 6's saturation is confirmed on EVAL (0.39-0.42). Plan §8.1 pivot
  proposed to the owner: keep the cap 6 for ranking, retire ACAP, move robustness to the e-value (G-M5c).
- M5-ACAP full run (laptop, CPU): G-M5b passes (ACAP3 AUC 0.663-0.700 on N4/N6/N8/U8, cap 6 0.39-0.49; CAP6 and NOCAP
  reproduce c18c). G-M5a fails (ACAP@S0 - MT@S0 = -0.020 [-0.041, +0.009], margin -0.03; MT@S0 identical to the
  registered 2M parts in 72/72). Diagnosis: in quiet records 3 x median is about 4.6 < 6, tighter than the cap.
  New variant `ACAP(c, floor)` (cap max(floor, c median), default unchanged) with a unit test; ACAPF = ACAP(3, 6) is
  tested on seed 2718 and 3141 (G-M5a) and on Ridgecrest CAL and EVAL (G-M5b), the conditions fixed in the card.
- M5-ACAP scripts for gates G-M5a and G-M5b (plan T4.13, exploratory, not run yet):
  `experiments/exploratory/M5-ACAP/run_a.py` runs the registered Task 2M pipeline (seed 2718, transient day) with cap
  6, ACAP and no cap, and tests ACAP@S0 - MT@S0 at DENSE LOC+T @0.25 (lower bound > -0.03). `run_b.py` runs the C18c
  Ridgecrest oracle with ACAP (c = 2, 3, 5); its CAP6 and NOCAP rows must reproduce `c18c_*.json` exactly; the gate
  is AUC >= 0.65 on N4, N6, N8 and U8. Gates and costs are fixed in the card before the run.
- M6, first version (plan T4.19, exploratory): `ttmt.v2.m6.adcg_loop`, joint refit of all accepted atoms (closed-form
  tensors, bounded block times, re-assignment among onset maxima) with the one-against-two resolvability test in
  place of the 5 km exclusion; tests `tests/test_m6.py` (in CI). Exploration M6-JOINT (simulation, SNR 12): pair
  recall of near pairs (1.5-5 km) at 0.1-1 s rises from 0.35-0.85 (greedy, 5 km exclusion) to 0.75-1.00; the greedy
  loop without the exclusion recovers the same pairs (0.70-1.00) but splits 40 of 40 single events, M6 0 of 40: the
  gain is the exclusion removed, made admissible by the resolvability test. Far pairs unchanged. Real G-M6a
  (semi-synthetic, real noise) not measured yet.
- Model v2, first components (exploratory, plan T4.1, T4.13, T4.15): subpackage `ttmt.v2` with M0 (`m0`: Tyler noise
  covariance per station, whitening of traces and of radiation operators, orientation audit), M1 (`m1`: onset
  evidence, isotonic calibration, `OnsetEngine` on OnsetDelay terms, `OnsetReader`, sub-sample vector reading,
  onset-to-peak lag), M4 (`m4.joint_read`) and the v2 loop (`loop.v2_loop`: onset or joint reading, ACAP ranking,
  deflation at the waveform-refined time with the tensor refitted). `ttmt.detector`: `Engine.terms_type` and
  `tpred`, `greedy_loop(return_residual=)`, `subsample_delay(half=)`, deflation convention `"refit"`; defaults and
  registered numbers unchanged. Tests `tests/test_v2.py` (in CI).
- Exploration M6C-SUBSAMPLE (gate G-M6c): passes for isolated events (median peak residual 0.035 v2, 0.043 E62
  fractional, 0.197 grid), fails with two overlapping sources (0.06-0.12) for every deflation that keeps the other
  event; the fix is the joint refit of M6.
- Exploration M1A-ONSET (gate G-M1a, owner's laptop, CPU): the first step FAILED on CAL (onset reading, P 0.87
  within 0.25 s < 0.90; energy peak 0.55). A second step declared in the card before running (diagnosis, one fixed
  "prior" variant, confirmation on the held-out EVAL events) PASSED on EVAL: P 0.92 for the reader as registered,
  0.97 for the prior variant, energy peak 0.52 on the same gated blocks. The 0.92 is over the 61 of 103 gated P
  blocks that have an onset maximum; counting the 42 unread blocks as misses it is 0.54 against 0.52: the gain is
  in precision, not in coverage (coverage is the C-regime picker loss, step G-M1b). The prior reading is now the
  default reader of the v2 loops (`ttmt.v2.loop.default_reader`, `OnsetReader(sigma=)`).
- GaMMA re-tuned under ATLAS-0 amendment 4 (DBSCAN in the search space): 60 of 60 trials valid, best objective
  0.2356 (trial 53), frozen in `frozen/phasenet+gamma_a4.json`; it replaces the registered and amendment-3 GaMMA
  configurations. The stopped amendment-3 ledger (3 trials) is kept and not used.
- Thesis: Section 8 status paragraph updated for gate G3a passed (2 of 2: PyOcto on Puente 9/9, QuakeMigrate on
  Rutford exact; GaMMA 0/8 and ETHZ not passed; four declared deviations of the QuakeMigrate run) and amendment 4
  (449d39b); GaMMA stays provisional until the a4 run ends; no claim over GaMMA.

## 2026-11-04

- ATLAS-0 amendment 4 (draft): GaMMA's DBSCAN (`dbscan_eps` [3, 20] s, `dbscan_min_samples` {3..20}) joins its search space, four associator parameters as PyOcto; 60 trials into `tuning_ledger_a4.csv` (`ledger.require_a4`); the amendment-3 run was stopped on the owner's decision and is not used.
- GaMMA's gate failure (target 1, 0/8) diagnosed: the DBSCAN pre-clustering of Table S3 (min_samples 20) against the station density, not E63 and not the travel-time grid depth (`experiments/exploratory/COMPARATORS/README.md`); `gamma_assoc` gains `eikonal_zmax` (default None, registered behaviour), `repro_puente.py` gains `fetch-stations --all-networks` and `run --post-hoc`, which gate.py never counts.

## 2026-11-03

- Thesis: the [pending #33] marks and the draft note removed after PR #33 merged.
- Thesis (pending PR #33, decision D10): E52 nearest-sample re-run of 2C and 2D (no verdict changes; 2C-a and 2D-b
  strong 2 of 3 cells on seed 7331, still met); 2C and 2D rescored with repeats as false and 2L one to one (LOC+T and
  LOC), every verdict stands; 2E not regenerated; E64 (deployable R1 threshold, 41.8 false/h against 30) cited in
  Sections 6.6 and 7.4; error count 64.

## 2026-11-02

- Thesis: Section 8 gains a provisional status paragraph of the doctoral line (gate G3a: PyOcto 9 of 9 and GaMMA 0 of
  8 on Puente, ETHZ not reproduced, QuakeMigrate running; tuning: phasenet+pyocto 0.2589 frozen, phasenet+gamma
  provisional by E63; amendment 3 anchored at 83c66e4), with no claim over GaMMA; error count 63.

## 2026-11-01

- E63: GaMMA 80394dd cannot run method GMM (`gamma/_base.py:140` reads `covariance_prior`, which only the Bayesian mixture has), the cause of the 37 failed GMM tuning trials. Repair prepared as ATLAS-0 amendment 3 (draft, not anchored): method pinned to BGMM keeping the registered draws, the GaMMA wrapper refuses GMM, tests; 60 BGMM trials to run on the device into `tuning_ledger_a3.csv`.
- Atlas noise-block sensitivity: the plan carries the set's `dataset`, and the sensitivity bootstrap keys the noise
  block by dataset and draws together the set strata that share one (the EGF and known-tensor sets of a network use
  the same noise, PR #26). Noted in `experiments/exploratory/ATLAS-0/run_log.md`.
- CR-04 prevalence rule (`docs/protocol/CR04_PREVALENCE.md`): ATLAS-0, G4 and tuning keep weights 1, as the anchored
  card states; R2 and R3 take the measured stratum shares (separation, station subset, distance) of the densest
  reviewed catalogues, with a block-bootstrap interval, reported as a lower bound with a Poisson reference. The
  measurement runs on the author's machine; the R2 and R3 drafts point their weight tables to the rule.
- `ttmt.atlas.prevalence` and `experiments/exploratory/CR04-PREVALENCE/run.py` compute that table from a catalogue
  and a station list (windowed `cells.separation`, 1-hour block bootstrap, Poisson reference, dead time);
  `tests/test_prevalence.py` joins the CI test list.

## 2026-11-04

- Reproduction gate G3a passes, 2 of 2 required targets: PyOcto on Puente et al. (2025), 9/9 conditions within 5 %
  of Table S10, and QuakeMigrate 1.2.2 on the Rutford example of Winder et al. (2026), 49,249 / 47,354 / 20,015
  events, equal to Section 4.1. Not passed: GaMMA on Puente (0/8) and PhaseNet on ETHZ (better than published).
  Evidence in `experiments/exploratory/COMPARATORS/g3a/`; deviations of the QuakeMigrate run (newer dependencies,
  one waveform file re-fetched, `locate` resumed at event 48,454 with the same settings) in the comparators README.

## 2026-10-31

- Registered ATLAS-0 tuning of phasenet+pyocto (best objective 0.2589, 60 of 60 trials valid) and phasenet+gamma (0.2338, 23 of 60 valid: the 37 GMM trials fail in GaMMA 80394dd, a declared budget inequality, CR-07), with the frozen configurations; the owner kept these rows as registered (31 October); the comparison is provisional, and repairing GaMMA and repeating 60 BGMM trials in a new ledger is to be decided before any claim that a method beats GaMMA (`experiments/exploratory/COMPARATORS/README.md`).
- Reproduction gate (G3a, Puente et al. 2025): the 100-station floor of `gate.py` (added in PR #22, unsourced, not in
  the card) is replaced by the fixed station query of `repro_puente.py fetch-stations` (SCEDC, CI, HH?/BH?,
  2020-01-01, scenario box plus 50 km), checked from the provenance file and checksum of the list. The query, the
  5 % tolerance and the targets are unchanged; the SCEDC list has 54 stations. When the floor was changed, no
  Puente run on that list had finished.
- Reproduction gate, target 2 (ETHZ): the device run gives every P-pick metric better than published (MAE 0.086 s
  against 0.12, RMS 0.290 s against 0.42), outside the two-sided 5 % tolerance; not passed, tolerance unchanged. The
  ETHZ report cites the commit that verified the published values (e5be9cf).
- Reproduction gate, target 3: `repro_quakemigrate.py`, QuakeMigrate 1.2.2 on the Rutford icequake example of Winder
  et al. (2026), against the counts of Section 4.1 (49,249 triggered, 47,354 located, 20,015 filtered), fixed in
  `published_quakemigrate.json` before the run. Chosen by the owner as the second target after ETHZ failed.

## 2026-10-30

- Atlas run harness: `ttmt.atlas.plan` (the run plan of a set manifest: station subsets k = 4, 6, 8, 12 by
  `cells.station_subset`, contamination variants on the 4-station subset, CR-24) and `ttmt.atlas.run` (pools the
  reading runs by realisation, reports regimes, H-ATLAS loss and the duplicator control per scope: all sets, each set,
  correlation < 0.5 (CR-06) and each contamination variant). The run refuses the tuning partition and needs
  `experiments/exploratory/ATLAS-0/gate.json` with at least two passed reproduction targets.
- Atlas sensitivity to the bootstrap unit (review of PR #21): every scope also reports the number of distinct noise
  blocks and a sensitivity row that resamples whole noise blocks (`froc.describe` / `pooled_loss` with `cluster`),
  with H-ATLAS read against both; the registered unit stays the realisation. Noted in
  `experiments/exploratory/ATLAS-0/run_log.md`.

## 2026-10-25

- Generator v2 and semi-synthetic sets for ATLAS-0 (CR-05, CR-06, CR-09, CR-14, CR-24): `ttmt.synth` (full-wave
  layered engine with free surface, Q and borehole receivers; no operator shared with the detector, checked by
  `tests/test_synth.py`), injection of recorded events (EGF) and of full-wave events with known tensors into the real
  noise of Ridgecrest and Hi-net, with the `ttmt.atlas.schema.Truth` of every record, the card SNR, pair ids, K_mec/E,
  the largest correlation with the atom library and the 4-station contamination variants. Seeds `ttmt.atlas.seeds.realisation_rng`
  and `library_rng` (ADR-0009 item 5; helpers ported from #19). Tuning/reading partition by a hash of the 300 s noise block (the records are one hour
  or less, so a hash of the hour cannot split them). Data card `data/cards/synth_v2.md`; validation
  `tools/validate_synth.py`, report `results/synth_v2/README.md`. `SetReader` refuses a set not seeded from the anchor
  (`pre_anchor`) unless `allow_pre_anchor=True`.

## 2026-10-24

- ATLAS-0 amendment 1 (ADR-0009), before any tuning trial: REAL `tint` and PyOcto `min_interevent_time` log-uniform
  in [0.1, 5] s; tuning objective is the mean of the development recalls in T and C (isolated events in C);
  PhaseNet `instance` overlap with Alto Tiberina 2010 declared and reported separately (CR-22); tuning/reading split
  by 300 s noise block (`realdata.tune_read`, fallback both ways); one seed rule for realisations and the event
  library from the anchored master (`seeds.realisation_rng`, `seeds.library_rng`). Anchor
  `reg/ATLAS-0/amendment-1` is the owner's step.
- ATLAS-0 anchored (tag `reg/ATLAS-0/registration-1` on 7bafb7a, Release `created_at` 2026-10-24T22:37:39Z). Seeds
  derived after the anchor (ADR-0004 item 4) by `ttmt.atlas.seeds`: master `8e1a8d5630dc0d52`, named child streams
  (tuning, inject, subset, bootstrap, signflip) and the 60-trial tuning seed list, stored in
  `experiments/exploratory/ATLAS-0/seeds.json` (`python -m ttmt.atlas.seeds --check`). `froc.describe`, `froc.pooled_loss`
  and the Monte Carlo signs of `froc.gate` draw from the bootstrap and signflip streams by default.
- Atlas follow-up to PR #13: the ATLAS-0 card quotes the amended item 7 of ADR-0008 (H2 by the clustered score
  test at the level of the design check, at least 30 blocks; Holm threshold of non-inferiority at 0.03 scaled by that
  level); real-data pairs closer than 9 sigma_t are excluded from T (`ttmt.atlas.froc.truth_precision_targets`,
  `score_record(..., sigma_t=...)`).
- Atlas (phase 3; K1, K6, K9, CR-02, CR-03, CR-05, CR-14, CR-24): ATLAS-0 card final draft, ready to be anchored. It
  copies ADR-0008 (regimes T and C, LOC+T-V with the duplicator control, H1 then H2, G4 primary on semi-synthetic
  data), keeps the 240 cells as descriptive strata, restates H-ATLAS on the pooled regime T, fixes the 60-trial tuning
  budget with its ledger, names `prototype-v1` as the internal baseline, and adds the fine-tuned-picker comparator, the
  domain gate per generator, the K_mec/E scope and the 4-station contamination stratum. Harness `ttmt.atlas` (schema,
  cells, scoring on `ttmt.stats`, pick and event diagnostics) with `tests/test_atlas.py`, run in CI.
- Statistics (reviews of PR #11 and #13): H2 of ADR-0008 runs a clustered score test (`ttmt.stats.ni_score_pvalue`)
  instead of the margin sign-flip test: variance under the restricted null (cluster-robust, floored at Tango's 1998
  multinomial variance, so no discordance on few targets is not non-inferior) and a Student t reference with
  Satterthwaite degrees of freedom. Its level is fixed by a design check (`sample_size.py calibrate`) over a range of
  recall, correlations and targets per block taken from development data (`sample_size.py estimate`); the earlier
  forms had size up to 0.033 (sign-flip) and 0.06 to 0.11 (design-effect variance, large unequal blocks) at the least
  favourable configuration of the intersection-union test. H2 needs at least 30 blocks, as H1. `froc.gate` takes the
  H2 level. `tau` in the sample-size model no longer moves the marginal recall. R2 tests the target regime only for
  pairs at least nine times the truth's origin-time error apart (SAP 3.4).

- Statistics (K1, K2, K9, CR-02, CR-07, CR-08): ADR-0008 (accepted by the author on 24 October), one rule for "the model beats the comparators"
  (pooled regimes instead of counted cells, LOC+T-V hit rule with a duplicator control, block sign-flip tests,
  intersection-union over comparators, fixed sequence H1 -> H2, equal tuning budget, G4 on semi-synthetic data first).
  Analysis plan `docs/protocol/PHASE6_SAP.md`, conformance checklist, drafts of R2 and R3, `ttmt.stats` with its tests
  and the sample-size tool `experiments/exploratory/P6-SAP/`.

## 2026-10-23

- Thesis: Sections 5.2, 6.2, 7.3, 7.4 and Table 2 updated for the 2I, 2A, 2B, R0 and R1 rescoring (rule 2I-a not met
  under one-to-one LOC+T for seed 6262, +0.019 against 0.03; the other verdicts unchanged); the coverage gap of 2C, 2D,
  2E and 2L (records not stored, not rescored) stated; Table 1 gains row E6b.
- Executive summary: Task 2I gains the post hoc LOC+T reading (2I-a not met on seed 6262); thesis wording on 2A-e
  (differences move by at most 0.08) and on the cause of the 2I-a failure (the origin-time test) corrected per review.
- Scoring (E58, CR-21): the 2I primary arm regenerated with the frozen code and rescored under the registered and
  one-to-one rules, with and without origin time; 2A and 2B rescored with repeats as false (`rescore/rescore_2a2b.py`);
  R0 and R1 rescored with `--match one_to_one`. Regenerated 2F and 2I parts archived with checksums in
  `results/task2f/records/` and `results/task2i/records/`; regression tests (d) and (e) reproduce the registered 2F and
  2I analyses from them. Coverage table in `results/rescore_duplicates/README.md`.

## 2026-10-19 (thesis integration)

- Thesis: title page with the director; Section 4 corrected (AA.9.5(b) with Lipschitz constant 1: bound 14.59 instead of 28.50) and extended with a
  summary of Appendix AB; Sections 5.2, 6.2, 6.3, 7.1, 7.3, 7.4 rewritten for the one-to-one LOC+T rescoring of 2F
  and 2M (E58); C18j out of sample and the R1 analysis defects (E59 to E61) and the deflation on the sample grid (E62) added; exploration C19 added to the threats to validity; scope stated per ADR-0006; Table 1 gains rows
  E5b, E5c, E8b, E8c and a corrected E16.
- Appendix AB (`docs/proposal/Supplementary_Evidence_Appendix_AB.md`): identifiability of overlapping events, greedy
  recovery with timing error, the adaptive robust statistic, theory for the components of the new model; scripts and
  outputs in `experiments/exploratory/THEORY-5/`.
- AA.9.5 corrected with an erratum; Doctoral Proposal (8b) and (20) given their missing assumptions.
- Error register: the E57 entry, lost when E58 was merged, restored; entries in order E57, E58, E59 to E61, E62; count 62.

## 2026-10-18 (phase 1: repository and core package)

- Line endings: `.gitattributes` `* -text`, so that every file is checked out byte for byte. With `core.autocrlf=true`
  (the Windows default of many installations), git had rewritten 1014 text files to CRLF, and every freeze list
  (`code/r1/FREEZE_R1.sha256`, `data/checksums/*`) failed to verify. After a re-checkout the freeze lists of R0, R1
  and 2M match every file present.
- `code/` declared frozen and hash-indexed (`code/LEGACY_INDEX.sha256`; checked by `tests/test_legacy_index.py`). Its
  bytes are unchanged. It is append-only: `python tools/update_legacy_index.py` appends new files (the five of PR #4
  were added that way; 355 files). It refuses when an indexed file has changed or is missing. Unindexed new files make
  the test skip with their list, and CI prints them.
- Package `src/ttmt/` (`pyproject.toml`, `pip install -e .`): detector core (engine, energy-argmax reader, radial maps
  and block statistics, MT-FW, BOMP-PK, HUBER-N, deflation), radiation operator and subspace, homogeneous and layered
  travel times, matched filter, typed station terms, hit rules and exact FROC, partition guard, dataset readers of R0
  and R1, the R1 pipeline and the analyses of 2M, R0 and R1. Known defects are explicit, versioned conventions with
  the legacy value as default: sample rounding (E52), `Kernel` (E51), `PeakDelay` / `OnsetDelay` (E54),
  `SegmentReader` (E56), and hit rule `match="legacy" | "one_to_one"` (ADR-0007). `ttmt.runtime.pin_blas()` (E31).
  `ttmt.legacy` runs the frozen scripts unchanged, with their data paths redirected at import time.
- E62: the greedy deflation subtracts each atom on the integer sample grid (5.6 % of an arrival's energy left on
  average, 16.3 % at half a sample, for the 2 Hz filter). Convention `deflation="grid"` (legacy, default) or
  `"fractional"` (`Kernel.response(delta)`). Exploratory block statistic `ACAP` (cap relative to the median block
  norm of a hypothesis), not used by any registered run.
- Environments: `environments/core.lock.txt`, `core.yml` and `DEVIATIONS.md` (Python 3.12; the frozen pins exactly).
  Data fetch at the registered commits with checksum verification: `tools/fetch_data.sh`.
- Tests: unit tests, bit-for-bit equivalence with the legacy functions, and regressions against the frozen outputs.
  CI on ubuntu-latest (`.github/workflows/ci.yml`).

## 2026-10-18 (review of the plan)

- Review of the phase 0 to 7 plan (`docs/reviews/2026-10-18_plan_review.md`).
- ADR-0004 revised: a git commit date is not an external timestamp; registrations are anchored by an annotated tag and
  a GitHub Release, OpenTimestamps and, for confirmatory tests on real data, OSF Registries; synthetic seeds derived
  from the anchor. Protocol Section 6 updated.
- ADR-0006: the undergraduate thesis and the doctoral line are separate products (amends ADR-0001). ADR-0007: primary
  hit rule LOC+T with one-to-one matching for future tests.
- Roadmap: phase 2 runs before phase 1; `code/` stays in place; environment lock decided first; phase 2 extended;
  atlas regimes and counting rule fixed beforehand (`experiments/exploratory/ATLAS-0/card.md`); core comparator set
  with EQNet; one primary theory line; phase 6 sized by `experiments/exploratory/P6-power/`.
- ADR-0003 and the traceability table corrected on the evidence for PhaseNO, the closest prior work and the timing
  error of R0.
- Data cards of the three held datasets (`data/cards/`) and the `experiments/` layout.

## 2026-10-18

- Scoring (E58): one-to-one hit rule `code/froc_strict.py`; post hoc rescoring of 2F, 2I and 2M under the
  registered and corrected rules (`code/rescore/`, `results/rescore_duplicates/`).
- Governance (phase 0): research protocol and templates (`docs/protocol/`), traceability of the original plan
  (`docs/TRACEABILITY.md`), decision records ADR-0001 to ADR-0005 (`docs/decisions/`), data access
  (`docs/data_access.md`), roadmap (`docs/ROADMAP.md`).
- Target level fixed at doctoral (ADR-0001); baseline 53.3/100 on the doctoral rubric.
- Thesis Sections 6.2, 6.4, 7.2, 7.4 and 8: synthetic generator described as it is coded (gradient medium, curved
  rays, variable wavelet, coda) and its timing error stated in full; error E57.

## 2026-10-17 to 2026-10-18

- Task R1 registered, amended, run once and verified (negative); errors E51 to E56 logged; thesis document
  `docs/thesis/Thesis.md` with a generated evidence table and three figures; audits 6 and 7.
