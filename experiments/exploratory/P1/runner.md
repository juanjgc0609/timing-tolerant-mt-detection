# P1 runner: how the card is implemented (declared 2 January 2027, before any run of the runner on tuning records)

Code: `src/ttmt/p1/pilot.py` (loop, store, scoring, controls), `experiments/exploratory/P1/run_p1.py` (command),
`tests/test_p1_pilot.py` (known-truth tests, in CI). It chooses no parameter: what runs is read from a cells file
committed before the run. `cells_registered.json` is the configuration the card registers today (one cell, straight
ray, lag 0.25 s, amendment-6 terms at Ridgecrest, none at Hi-net). If the owner approves amendment 2, its cells file
replaces it by commit before P-1.

## Amendment 2 (approved by the owner on 2 January 2027, 03:16 and 03:18 UTC)

`cells_enmienda2.json` is the cells file of amendment 2: six arm D cells at 2 Hz (D-c4t-L primary; D-c4t, D-rec,
D-rec-L, D-ray, D-ray-L descriptive). The primary and D-c4t read the Ridgecrest records only (no Hi-net calibration
file; part G option 1) with V4x's station delays and zero onset terms; the other four read both networks with the a6
terms at Ridgecrest and none at Hi-net. Lags per network and phase: Ridgecrest (0.125, 0.19) s, Hi-net (0.25, 0.25) s.
How the runner reads it:
- The best comparator and the primary's endpoint, zone and validity are read on the primary's records (Ridgecrest,
  n_T 165). Every cell is also compared with that comparator on those same records, so the six are comparable; cells
  that also read Hi-net get a per-network table (descriptive; Hi-net has 20 blocks, indicative intervals).
- Best of the cells that pass control 4: `froc.paired_max_describe` (maximum recomputed in every replicate; optimism
  = mean over replicates of the maximum minus the replicate value of the point-best cell; reported with Δ_T minus
  the optimism, the interval of the point-best cell alone and, labelled as biased upward, the interval of the
  maximum). Never the primary.
- Paired contrasts declared in the cells file: operator at a fixed lag and lag at a fixed operator.
- Controls 4 and 7 per cell; 1 and 5 once (5 on the primary). The smoke verdict is the primary's controls 1, 4, 5.
- SNR band (part D): Δ_T and Δ_C of every cell within SNR <= 5 and > 5, labelled "generator not validated at
  SNR <= 5", counting toward no zone. The band uses SNR_lab (network median of the truth's per-station SNR); the
  record SNR of part E needs the waveforms and is not computed by the runner (stated in the report).
- Timings per cell (median and total wall time per record), for the decision of part C on P-2's size, taken from
  timings only before any Δ_T is seen.
- The Hi-net smoke record (part G) with `--smoke-hinet`: run by the cells that read Hi-net.
- Not in the runner: D-split (part C). The primary on the generator's fk sets runs with the same runner on the fk
  set after P-2 and before P-4 (card, corrections before P-1, B7).

## What the runner does

1. Loads both tuning manifests and stops unless the partition hash is `b60d99b3d0bbbbfa`.
2. Re-runs every frozen comparator on the 50 records with its frozen parameters and, for frozen files made with
   station terms, the same terms file (checked by the sha prefix stored in the frozen file's `env`).
3. Runs arm D of every cell on the run's records: P-1 = the five records of the card (the first five with k = 8 in
   `run_name` order), P-2 = the 50. Records of one (cell, set, station subset) share one `ArmD`.
4. Scores everything in one pool with `ttmt.atlas.froc` (rule 27): 30 false detections per hour, LOC+T-V, prevalence
   weights of the records, operating point per method on the run's records.
5. Writes `report_<run>.json` and a text summary to the log.

Every (method, record) result is stored once, atomically, with its key (cell, overrides, station codes, sha256 of the
cells file, the calibration file and the terms file, code version, weights). A re-run of the same command after a
cut reuses what is stored. A stored result with another key stops the run; it is never overwritten.

## Choices the card leaves to the runner (for review; none depends on a P1 number)

- **Control 1 is read on all 50 records, in P-1 too.** The frozen numbers are those of the whole partition, and the
  comparators cost seconds per record. Equality is at the 6 decimals the frozen files store, through
  `ttmt.associate.tune.objective` itself. If it fails, the report stops there.
- **Δ_T and Δ_C intervals:** `froc.paired_describe` (new; same resampler as `froc.describe`, both operating points
  re-derived in each replicate from the same blocks), 10 000 draws, seed 20261206. It also gives the paired counts.
- **Control 4** is read on the five smoke records, against the best comparator of the run, each method with its
  operating point on those records.
- **Control 5** uses `froc.gate`'s duplicator control on the primary cell and the best comparator.
- **Control 6** (descriptive) counts detections at or above each method's operating point that lie more than 10 s from
  every catalogued origin of their record. "Catalogued" means every event of the record's truth: the injected events
  (targets) and the catalogued events of the noise record (neutral).
- **Control 7** (descriptive) counts, per record, windows with kmax atoms whose lowest gate score is at or above the
  primary's operating point.
- **Stage-loss table (P-3)** of the primary: each missed target is put in proposal (no detection within LOC+T),
  resolution (a detection within LOC+T but not eligible for it or taken by another event) or budget (its own
  detection below the operating point). Arm D has no separate picker stage: it reads probabilities, not picks.
- **P-2 reuses the five P-1 results** when their key is identical (same code, cells file and records): it is the same
  computation. A change of code or cells between P-1 and P-2 recomputes them.
- **Best comparator:** highest recall in T among the four registered comparators of card amendment 3, all eligible;
  the cells file lists them with their sha256 and the run stops if one is missing or differs, or if `--not-eligible`
  is given (`--not-eligible` is only for cells files without that list, not valid for P1). P-2 (`--run full`) needs
  the passing P-1 report (`--smoke-report`).
- **Datasets read.** A cells file may set `datasets_read` (for example only `ridgecrest_2019`, if the owner decides
  that the C4t primary is read at Ridgecrest only, since no Hi-net calibration file exists). Then arm D runs and the
  endpoint is read on those records only; control 1 stays on all 50. Without it, every dataset is read, and every
  cell must declare a configuration for every dataset. Which option P1 uses is the owner's decision in amendment 2.
- **Picker weights:** "original", the default of `run_tuning_record` and the weights of the frozen a6 comparators.
- **Same picker probabilities for every method (rules 26 and 29).** Each stored key holds the sha256 of the
  `prob_*.npz` file the method read; the report lists them per record and the run stops if two methods read different
  files for one record. PhaseNet probabilities recomputed in another environment moved frozen PyOcto a6 by 3.3e-3
  (comparators thread, 2 January 2027, cause under test), so P1 and every comparator read the one stored set of the
  laptop, computed once. The command also checks every `prob_*.npz` against the registered manifest
  (`--prob-manifest experiments/exploratory/COMPARATORS/prob_manifest_laptop.json`, sha256 and size per file) and
  refuses to run without it unless `--no-prob-manifest` (then the report is not valid for P1).

## Known limits

- The five smoke records are all Ridgecrest (Hi-net has no k = 8 subset: 7 stations give k = 4 and 6). The Hi-net path
  of arm D would first be read in P-2. The review of 3d6abd6 recommends adding one Hi-net record to the smoke run as a
  descriptive path check (the first record with k = 6 in run_name order), declared in the card before P-1.
  `run_p1.py --smoke-hinet` does it: that record is run by every arm cell and reported apart (detections, hits at the
  operating point set on the five records, control 7), entering no control and no zone. It is used only if the card's
  amendment adds it (owner).
- The runner assumes one station subset per record, as `run_tuning_record` does.
- A calibration file (`gcal_file`) is cut to each record's stations by arm D itself when its `load_gcal` takes
  `codes` (`p1/operador-senal` 6f7761a, #109); otherwise by the runner (`pilot.subset_gcal`: rows of c4 and delays
  taken in the record's order, nothing renormalised); the derived file is written under `out/derived/` with the
  sha256 of its parent. Checked with the operator code of `p1/operador-senal` (ea3578e) and V4x: for the Ridgecrest
  subsets k = 4, 6, 8 the cut operator equals the full file's rows times one constant per record (0.60, 0.74, 0.85,
  the attenuation law's RMS normalisation), so its span is unchanged; the delays are the full file's
  (`test_subset_of_v4x_spans_the_same_operator`, skipped where that code is absent).

## Tests (rules 39 and 40)

`tests/test_p1_pilot.py` on a fake tuning world written in the manifest format (two datasets, pairs 0.4 s apart and
isolated events, injected methods) and one real arm D record:
- positive: an oracle arm beats a weak comparator in T (interval above 0); control 1 passes on the comparator's own
  numbers; the real `run_tuning_record` through the runner hits the three sources of the arm D known-truth record;
- negative: an arm that copies the comparator gives Δ_T = Δ_C = 0 with interval [0, 0]; control 1 fails on a frozen
  number changed in the 6th decimal and nothing else is read; control 5 reports the gain of duplicates of
  pair-midpoint detections; frozen `ArmDConfig` fields cannot be overridden; a stored result with another key stops;
  a method that read another probability file for a record stops the report.

## Target counts and power (rule 30; `count_power.py`, run once in the cloud on 2 January 2027 at 507b611)

Counted from the truth of the rebuilt tuning partition (hash `b60d99b3d0bbbbfa`; no method run, no detection or
probability read; output `count_power_out.json`, sha256 `086640d8…c9ea2`, run by the comparators thread):
n_T 223, n_C 305, iso 129 in all, as the ledgers say. Ridgecrest: n_T 165, n_C 189 (30 records, 30 blocks, 2.5 h).
Hi-net: n_T 58, n_C 116 (20 records, 20 blocks: fewer than 30, so intervals read on Hi-net alone are indicative).

Power with the card's approximation (one-sided 0.025, 80 %, design effect 1; planning numbers, not measurements):
smallest detectable true gain 0.084 / 0.103 / 0.119 for the two networks together and 0.098 / 0.120 / 0.138 for
Ridgecrest alone, at a discordant fraction of 0.2 / 0.3 / 0.4. P(estimate >= 0.05 | true 0.10) is 0.91 with both
networks and 0.88 with Ridgecrest alone at 0.3. Other design effects are in the output.

## EQNet2 as a comparator (2 January 2027)

EQNet2 reads waveforms, not picker probabilities. The runner recomputes its stage 2 on CPU from the stored stage-1
scores (`tune_eqnet2.json` of each set, `--eqnet2-manifest`) with the frozen parameters; the key holds the sha256 of
each score file (`stage1_sha256`) in place of `prob_sha256`, and the same-probabilities check skips it. Station terms
are never applied to it (registered a5: amendment 6 names a6 only for PyOcto, GaMMA and HARPA). It enters
"best comparator" with the other three (card amendment 3, approved 2 January 2027): no `--not-eligible` in P1.
