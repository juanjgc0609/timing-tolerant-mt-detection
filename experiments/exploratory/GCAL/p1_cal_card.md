# GCAL → P1: calibration file, lag at 4.5 Hz and 4.5 Hz positive control (declared 2026-12-26, before any run)

Status: preparation only. Nothing is adopted; the operator stays OFF in arm D until the owner decides after Hi-net
(ADR-0014 draft). P1 is not run and the P1 tuning partition is not read by anything below.

## 1. Calibration file (Ridgecrest now; Hi-net when its data exist; code: `p1_cal.py`)

- **Events:** the 550 GCAL confirmation events of the D-3 gcal half (card §18, `confirm_ext.json`, the same list,
  seed and day files, sha256-checked). They are not P1 targets: P1 targets are reinjections of the tune EGF sources,
  and §15 already stopped on any tune source inside the sample; the builder stops again if one appears. This is a
  new use of spent measurement events (calibration for another test), written in `docs/DATA_USE_LEDGER.md`.
- **Weights:** no tune noise is read. Per event, the station sd comes from its own pre-origin window [t−28, t−3] s
  (filter edges of 2 s dropped from [t−30, t−1]), through the 4.5 Hz front end; a station without data gets weight 0
  (its rows are 0 in v and G), the count is reported, and a weight above 1e3 × the event's median stops the run; v and G are weighted by 1/sd as in GCAL.
- **Fit:** exactly `Cal.fit` of GCAL C4t (ray with free surface, gains with ridge 0.1, attenuation grid `ATT_GRID`)
  and `Cal.terms` for the delays (median of analyst pick − predicted arrival). The read and the picks: 4.5 Hz matched
  filter, analyst picks of `isolated_picks.tsv` (≥ 6 per event, as §15).
- **Output:** `experiments/exploratory/GCAL/p1_calibration_ridgecrest.json` (c4, p3, delays, matched_fc 4.5,
  stations, list of scsn_id, `not_p1_targets: true`) and its sha256 in this card.
- **What counts as pass** (written before running): (a) split-half check: the events are split by
  sha256(f"{scsn_id}|p1cal-v1") (first 8 bytes LE / 2^64 < 0.5). Fit on half A, apply to half B, and vice versa.
  On each half, C4t with the other half's fit beats the 1-D ray at 4 Hz (same events) with the 95 % bootstrap lower
  bound > 0. Statistic (fixed with the code, before running): the subspace fraction f_g = ‖Qᵀv‖²/‖v‖² of
  RAY1D (weighted by the event's own pre-origin sd), read like arm D reads (predicted arrival + the fit half's delays
  for C4t at 4.5 Hz; the 1-D ray at 4 Hz read at the predicted arrival and at predicted + its own fit-half delays,
  the larger median counts, as approved on 2026-12-25), ratio of medians with the GCAL bootstrap (`_boot`).
  (b) Sanity: every gain in [0.2, 5], every |delay| < 1.0 s, fit converged (`fit_gains` with 200 and with 201 iterations differ by < 1e-8 in every gain;
  the attenuation fit is a grid search and always ends). A fail stops the file (no
  adoption candidate); the result is reported either way.

## 2. lag_s at 4.5 Hz (code: `p1_cal.py`, `lag`)

- On the same events: for each station and phase with an analyst pick, the onset-to-peak lag = time of the maximum of
  the 3-component norm of the matched-filter output in [pick − 0.5, pick + 1.0] s, minus the pick; lag_s = median over
  P and S picks with norm peak ≥ 3 sd of the pre-origin noise.
- **Positive control (known value):** the same measure with the 2 Hz LEGACY filter must give 0.21-0.30 s (R1's
  registered 0.24-0.27 s ± 0.03). If not, the measure is wrong and nothing is reported for 4.5 Hz.
- Reported: lag_s(4.5 Hz) with its IQR and n.

## 3. 4.5 Hz positive control of arm D

- As test 5 of `tests/test_p1_arm_d_gcal.py`, with `matched_fc=4.5`, `lag_s` = the value of §2, Ricker pulses of
  4.5 Hz centred at onset + lag_s, known C4t file (gains, law, delays). Pass: 3/3 sources hit, and the
  noise-only record (picker silent) scores below the lowest true hit. Added as a test once §2 gives lag_s.

## 4. Declarations (review of ddd76e9)

- **Mixed operators:** P1 does **not** start with C4t on Ridgecrest and another operator on Hi-net. If only the
  Ridgecrest file exists, P1 waits, or the owner decides otherwise once the Hi-net data are in (rule 20).
- **Station terms (rule 26):** with `gcal_c4t`, the file's P and S delays replace, in arm D only, the comparators'
  onset station terms (arm D refuses both at once). The comparators keep their own terms. So each side uses its own
  best timing correction, each estimated on data that are not P1 targets. The amendment states it.
- **File checks in code:** same gain in the 3 components of each (phase, station) (C4t form); a filter other than
  2 Hz needs the lag measured for it in the file, and arm D refuses a non-2 Hz filter with the 2 Hz lag
  (tests in `tests/test_p1_arm_d_gcal.py`).

Command (cloud, the confirm_ext work folder holds the verified day files):
`cd experiments/exploratory/GCAL && python p1_cal.py --work <work> > p1_cal_out.txt` (writes `p1_cal.json`, and
`p1_calibration_ridgecrest.json` only if §1 and the §2 control pass). The lag runs before the file and its control
gates the file (`lag_s` goes into it).

## 5. Same defect in confirm_ext and the registered +73 %? (review of 1b947df, checked 2026-12-26)

No. In `confirm_ext` the sd and the weights come from the tune noise reference, where every station has data, so no
weight is ever built from a missing station; a station without data in an event enters as zeros in the event's
segment, so its read rows are 0 for **both** methods, and its operator rows keep the same finite weight in both. The
two methods see the same stations in every event. Count, from `confirm_ext.json` (`n_sta`): 327 of 550 events have
all 11 stations, 219 have 10 and 4 have 9 (223 events with 1-2 missing stations). Descriptive split of the registered
ratio (not a new test): all stations +84.9 %, 1-2 missing +47.9 %; both positive, so the +73.3 % does not come from the
events with missing stations.

## 6. Result of the first run (1b947df code at 9b4a2be; `p1_cal_out.txt`, `p1_cal.json`, `diag/p1_cal_diag.json`)

**The file FAILS the declared rule and was not written.** Split-half check passes clearly; sanity and the lag control
fail.
- Split-half (f_g, C4t 4.5 Hz with the other half's fit vs best 1-D ray 4 Hz): fit A → B **+134.7 % [+97.0, +172.7]**
  (n 271); fit B → A **+127.5 % [+95.7, +153.2]** (n 279). Passes.
- Sanity fails: gain range [0.01, 1.53] (TOW2 S 0.006, SRT S 0.44), max |delay| 1.03 s (SRT S); converged. The law
  sits at two grid edges: a = 3.0 (largest) and r = 16 (largest S/P ratio), p3 (3.0, 0.2, 0.0, 16.0).
- Lag control fails: 2 Hz lag 0.135 s (IQR −0.003 to 0.362, n 6177), outside [0.21, 0.30]; the 4.5 Hz value is not
  reported, as declared.
- Stations without data: 227 station-events in 223 events, weight 0.

Diagnosis (hypotheses, not tested yet; rule 18):
- H1 (law at the edge): with a and r at the largest grid values, S rows at the nearest stations (TOW2, SRT) are
  predicted far too strong, and the gains push those rows toward 0. Test: the wider grid of variant C4g
  (`ATT_GRID_WIDE`, already in the code) and the same sanity check.
- H2 (lag control not valid for this data): R1's 0.24-0.27 s was measured on Hi-net borehole records (band 2-8 Hz)
  with another estimator (median of per-station medians of reading − pick term inside half the S−P window,
  `results/taskR1/log_entries/amend_en.txt`). Ridgecrest surface stations and a 3-C norm peak over [−0.5, +1.0] s are
  a different measure, so [0.21, 0.30] was not a known value here. A real known-value control is a synthetic arrival
  (Ricker 2 Hz centred at onset + 0.25 s, as the arm-D tests) through the same estimator, which must return 0.25 ± 0.02.
- The S delays are mostly positive (CCC 0.92 s, WBM 0.56 s): S arrives later than the 1-D model predicts. That is
  plausible (model too fast in S), but a fixed bound of 1.0 s was set without this data.

Any change of rule (grid, bounds, lag control) after this result is a declared change that needs the owner's
approval (rule 14). Nothing is adopted; arm D keeps the operator off.

## 7. Exploratory diagnosis (declared 2026-12-26 before running; no file written; `diag/p1_cal_explore.py`)

Attempts on this file so far (rule 28): 1 registered run (§6) and 1 diagnostic re-fit (`diag/p1_cal_diag.py`, same
code). This step adds 1 exploratory fit (wide grid) and its split-half reading. Nothing here changes the §1 rule.
- H2: the lag estimator on synthetic arrivals (60 events × 3 stations × P and S, Ricker of the filter's frequency,
  noise 0.05). Positive: pulse centred at onset + 0.25 s must give 0.25 ± 0.02. Negative: centred at the onset must
  give |lag| ≤ 0.02. Both at 2 and at 4.5 Hz.
- H1: the same fit with `ATT_GRID_WIDE` (variant C4g's grid): the law, the TOW2 and SRT S gains, the gain range, and
  the split-half reading. H1 is supported if the law leaves the edges and the TOW2 S gain moves back toward 1.
- Data checks for TOW2 and SRT against the other stations: median distance, P and S delays (median, IQR), observed
  minus predicted S−P, horizontal/vertical RMS in the 2 s after S, peak velocity. Metadata in `stations.csv` have no
  orientation, so orientation is not checked here.
- The frozen tune fit behind the +73 % (C4t at 4.5 Hz, `_kstate`): its law, its gain range and its TOW2/SRT S gains.

## 8. Ridgecrest onset-to-peak lag with R1's estimator (declared 2026-12-26 before running; descriptive; `diag/lag_r1_ridgecrest.py`)

Why: arm D's frozen `lag_s` 0.25 s was measured on Hi-net (R1). If Ridgecrest's is different, P1 would read Ridgecrest
off the peak even with the registered operator. Nothing in the frozen configuration changes here (owner decides).
- Events: the same 550 GCAL confirmation events (not P1 targets). Filter: the 2 Hz LEGACY matched filter, front end as
  arm D. Weights: each event's own pre-origin sd (§1).
- R1 estimator (`results/taskR1/log_entries/amend_en.txt`, item 1): for each station and phase, readings = time of the
  3-component energy peak within ±min(2 s, half the predicted S−P) of the analyst pick, kept when the peak is ≥ 3 sd;
  per station-phase the median of (reading − pick); lag per phase = median over station-phases with ≥ 3 readings.
  95 % interval by bootstrap over events (2000, seed 20261231).
- Cost of reading with 0.25 s instead (proxy, labelled as such): per event, the matched-output energy summed over the
  picked station-phases at pick + 0.25 s divided by that at pick + the Ridgecrest lag of its phase; median ratio with
  a 95 % bootstrap interval. It is not an arm-D margin; the arm-D number needs a P1-style run, which is not done here.

### 7.1 Results of §7 (`diag/p1_cal_explore_out.txt`, `.json`)

- **H2 — the estimator is right; the control range was wrong for this data.** On synthetic arrivals it returns 0.246 s
  (pulse at onset + 0.25, 2 Hz) and 0.004 s (pulse at the onset), and 0.253 / 0.005 s at 4.5 Hz. So the 0.135 s on
  Ridgecrest is a real property of these records with this measure, not an estimator fault.
- **H1 — not supported by the wide grid.** With `ATT_GRID_WIDE` the law moves to another edge (a 3.0, bP 0, bS 0,
  r 64), and the TOW2 S gain stays 0.006 (SRT S 0.63). The split-half reading barely moves (+131 % and +127 %). As the
  review noted, the S/P ratio r and the S gains are confounded; a test with r fixed to 1 (or alternating) is next.
- **TOW2 and SRT, event by event.** Both have opposite S timing errors: TOW2's analyst S is 0.51 s earlier than
  predicted (S−P 0.97 s shorter), and SRT's is 1.03 s later (S−P 0.80 s longer). Both are about 18-24 km away, and
  the other stations are at +0.3 s. TOW2 is also the only station whose S window has H/Z below 1 (0.91, against
  1.3-1.9 elsewhere). Hypothesis (not tested): TOW2's S picks or horizontals are not what the model assumes. A
  waveform-and-metadata check of TOW2 would close it. `stations.csv` has no orientation, so orientation is not checked.
- **The frozen fit behind the +73 % also sits at edges** (tune calibration at 4.5 Hz): law (a 1.0, bP 1.6, bS 0,
  r 0.25), with bP at the upper and r at the lower edge of `ATT_GRID`. Gains range from −0.05 to 2.33, and TOW2 S is
  0.07 and SRT S 0.018. So the registered C4t also nearly mutes S at TOW2 and SRT. What it implies: the +73 % is a
  measured out-of-sample ratio and stands as registered. But part of its gain may come from down-weighting
  station-phases that the 1-D ray reads badly. That fits the larger top-station share (0.45 against 0.28, §18).
  "Better physics" is not claimed from it.

## 8.1 Result of §8 (`diag/lag_r1_ridgecrest_out.txt`, `.json`)

- **Ridgecrest lag, R1 estimator, 2 Hz:** P **0.127 s [0.122, 0.151]**, S **0.139 s [0.103, 0.172]** (n 550 events).
  Arm D's frozen `lag_s` is 0.25 s, from Hi-net (0.272 / 0.244). The difference is about 0.11-0.12 s, outside the
  intervals.
- **Cost proxy:** reading at pick + 0.25 s keeps a median of **62 % [55, 69]** of the matched-output energy read at
  pick + the Ridgecrest lag. This is not an arm-D margin.
- What it means for P1 (hypothesis, rule 18): arm D on Ridgecrest would read about 0.12 s after the energy peak, even
  with the registered operator. The picks here are analyst picks; arm D's onset evidence comes from the picker, whose
  bias against analyst picks was not measured. The frozen configuration is not changed. A per-dataset lag (Hi-net
  0.25, Ridgecrest ~0.13) is a declared change that the owner decides.

## 9. TOW2 and SRT: metadata and picks (rule 35; review of 9a7caa7; `diag/tow2_srt_check.py`, `diag/sp_ratio_by_station.py`)

- **Metadata are right.** The SCEDC StationXML (`scedc-pds/FDSNstationXML/CI`, URL, sha256 and fields used in `diag/stationxml_extract.json`; the XML is not kept) gives
  for July-August 2019 the same coordinates as `stations.csv` and the set manifest: TOW2 35.80856, −117.76488; SRT
  35.69235, −117.75051. The frame x, y are equal to the manifest to the last digit. Orientation is standard (HHN az 0,
  HHE az 90, HHZ dip −90) and sensitivities are 6.27e8 and 6.30e8. No swap: TOW2 is 13 km north of SRT in both.
- **TOW2 analyst S picks are mostly wrong in the SCSN catalogue itself (measured fact).** Over the whole D-3 list,
  70.6 % of TOW2's S picks give S−P below 0.6 × the S−P expected from its own P travel time (median ratio 0.38). At
  every other station this is 0-13 % (median 1.02-1.19). Our parser is not the cause: the raw SCEDC `.phase` files
  carry the same numbers (event 38639023: TOW2 P 2.848 s, S 3.618 s at 13.0 km). On the 550 events, TOW2's horizontal
  energy maximum comes **2.38 s after** the analyst S (IQR 1.66-2.67); elsewhere it comes 0.11-0.39 s after (SLA
  0.96). So TOW2's catalogue "S" is not the S arrival.
- **SRT is real structure, not an error.** Its S−P is 1.27 × predicted (slow S under the station), and its horizontal
  maximum comes 0.13 s after the analyst S, like the other stations.
- **What it affects** (corrected after review of 0f2ff71; checked in the code). Anything that reads SCSN analyst
  picks:
  - The P1 calibration builder (§1, §6). This explains TOW2 S gain ≈ 0 and its −0.51 s delay.
  - The lag measure (§8), only slightly, because it is a median over station-phases.
  - **The comparators' amendment-6 station terms.** `associate.station_terms.from_catalogue` takes medians of SCSN
    catalogue picks (`tools/fetch_scedc_phases.py`). Their TOW2 S term is −0.329 s, the only negative one. So TOW2
    affects GaMMA, PyOcto and HARPA through those terms. The EQNet2 thread measures that effect.
  - The V-3/V4 generator checks that use analyst S picks (the realism thread has been told).
  - Not affected: the EGF sets (`realdata.egf_library` uses automatic `pick_event` picks), confirm_ext's statistic
    (it reads at automatic picks, and counts analyst picks only for eligibility), and P1 (it uses the picker).
- **C4t's delays in the +73 % come from automatic picks, not analyst picks.** `Cal.delays` (run.py, lines 84-90) is
  fed by two lines:
  - `run.py:168`, `g.arr − (g.t + tt)`, where `g.arr` comes from `RD.egf_library` → `pick_event` (realdata.py,
    `arr[i], ps[i] = pick_event(...)`);
  - `run.py:147`, `truth.arr_t_obs − (t + tt)`, where `arr_t_obs` is the EGF source's `s.arr` (same `pick_event`)
    plus the injected timing and static terms (`synth/inject.py:266-268`).
  So TOW2's bad catalogue S does not enter the frozen C4t delays.
- The frozen tune fit behind the +73 % (C4t at 4.5 Hz, `_kstate`): its law, its gain range and its TOW2/SRT S gains.

## 8. Ridgecrest onset-to-peak lag with R1's estimator (declared 2026-12-26 before running; descriptive; `diag/lag_r1_ridgecrest.py`)

Why: arm D's frozen `lag_s` 0.25 s was measured on Hi-net (R1). If Ridgecrest's is different, P1 would read Ridgecrest
off the peak even with the registered operator. Nothing in the frozen configuration changes here (owner decides).
- Events: the same 550 GCAL confirmation events (not P1 targets). Filter: the 2 Hz LEGACY matched filter, front end as
  arm D. Weights: each event's own pre-origin sd (§1).
- R1 estimator (`results/taskR1/log_entries/amend_en.txt`, item 1): for each station and phase, readings = time of the
  3-component energy peak within ±min(2 s, half the predicted S−P) of the analyst pick, kept when the peak is ≥ 3 sd;
  per station-phase the median of (reading − pick); lag per phase = median over station-phases with ≥ 3 readings.
  95 % interval by bootstrap over events (2000, seed 20261231).
- Cost of reading with 0.25 s instead (proxy, labelled as such): per event, the matched-output energy summed over the
  picked station-phases at pick + 0.25 s divided by that at pick + the Ridgecrest lag of its phase; median ratio with
  a 95 % bootstrap interval. It is not an arm-D margin; the arm-D number needs a P1-style run, which is not done here.

### 7.1 Results of §7 (`diag/p1_cal_explore_out.txt`, `.json`)

- **H2 — the estimator is right; the control range was wrong for this data.** On synthetic arrivals it returns 0.246 s
  (pulse at onset + 0.25, 2 Hz) and 0.004 s (pulse at the onset), and 0.253 / 0.005 s at 4.5 Hz. So the 0.135 s on
  Ridgecrest is a real property of these records with this measure, not an estimator fault.
- **H1 — not supported by the wide grid.** With `ATT_GRID_WIDE` the law moves to another edge (a 3.0, bP 0, bS 0,
  r 64), and the TOW2 S gain stays 0.006 (SRT S 0.63). The split-half reading barely moves (+131 % and +127 %). As the
  review noted, the S/P ratio r and the S gains are confounded; a test with r fixed to 1 (or alternating) is next.
- **TOW2 and SRT, event by event.** Both have opposite S timing errors: TOW2's analyst S is 0.51 s earlier than
  predicted (S−P 0.97 s shorter), and SRT's is 1.03 s later (S−P 0.80 s longer). Both are about 18-24 km away, and
  the other stations are at +0.3 s. TOW2 is also the only station whose S window has H/Z below 1 (0.91, against
  1.3-1.9 elsewhere). Hypothesis (not tested): TOW2's S picks or horizontals are not what the model assumes. A
  waveform-and-metadata check of TOW2 would close it. `stations.csv` has no orientation, so orientation is not checked.
- **The frozen fit behind the +73 % also sits at edges** (tune calibration at 4.5 Hz): law (a 1.0, bP 1.6, bS 0,
  r 0.25), with bP at the upper and r at the lower edge of `ATT_GRID`. Gains range from −0.05 to 2.33, and TOW2 S is
  0.07 and SRT S 0.018. So the registered C4t also nearly mutes S at TOW2 and SRT. What it implies: the +73 % is a
  measured out-of-sample ratio and stands as registered. But part of its gain may come from down-weighting
  station-phases that the 1-D ray reads badly. That fits the larger top-station share (0.45 against 0.28, §18).
  "Better physics" is not claimed from it.

## 8.1 Result of §8 (`diag/lag_r1_ridgecrest_out.txt`, `.json`)

- **Ridgecrest lag, R1 estimator, 2 Hz:** P **0.127 s [0.122, 0.151]**, S **0.139 s [0.103, 0.172]** (n 550 events).
  Arm D's frozen `lag_s` is 0.25 s, from Hi-net (0.272 / 0.244). The difference is about 0.11-0.12 s, outside the
  intervals.
- **Cost proxy:** reading at pick + 0.25 s keeps a median of **62 % [55, 69]** of the matched-output energy read at
  pick + the Ridgecrest lag. This is not an arm-D margin.
- What it means for P1 (hypothesis, rule 18): arm D on Ridgecrest would read about 0.12 s after the energy peak, even
  with the registered operator. The picks here are analyst picks; arm D's onset evidence comes from the picker, whose
  bias against analyst picks was not measured. The frozen configuration is not changed. A per-dataset lag (Hi-net
  0.25, Ridgecrest ~0.13) is a declared change that the owner decides.

## 9. TOW2 and SRT: metadata and picks (rule 35; review of 9a7caa7; `diag/tow2_srt_check.py`, `diag/sp_ratio_by_station.py`)

- **Metadata are right.** The SCEDC StationXML (`scedc-pds/FDSNstationXML/CI`, URL, sha256 and fields used in `diag/stationxml_extract.json`; the XML is not kept) gives
  for July-August 2019 the same coordinates as `stations.csv` and the set manifest: TOW2 35.80856, −117.76488; SRT
  35.69235, −117.75051. The frame x, y are equal to the manifest to the last digit. Orientation is standard (HHN az 0,
  HHE az 90, HHZ dip −90) and sensitivities are 6.27e8 and 6.30e8. No swap: TOW2 is 13 km north of SRT in both.
- **TOW2 analyst S picks are mostly wrong in the SCSN catalogue itself (measured fact).** Over the whole D-3 list,
  70.6 % of TOW2's S picks give S−P below 0.6 × the S−P expected from its own P travel time (median ratio 0.38). At
  every other station this is 0-13 % (median 1.02-1.19). Our parser is not the cause: the raw SCEDC `.phase` files
  carry the same numbers (event 38639023: TOW2 P 2.848 s, S 3.618 s at 13.0 km). On the 550 events, TOW2's horizontal
  energy maximum comes **2.38 s after** the analyst S (IQR 1.66-2.67); elsewhere it comes 0.11-0.39 s after (SLA
  0.96). So TOW2's catalogue "S" is not the S arrival.
- **SRT is real structure, not an error.** Its S−P is 1.27 × predicted (slow S under the station), and its horizontal
  maximum comes 0.13 s after the analyst S, like the other stations.
- **What it affects** (checked in the code): anything that reads SCSN analyst picks.
  - The P1 calibration builder (§1, §6) is affected: this explains TOW2 S gain ≈ 0 and its −0.51 s delay.
  - The lag measure (§8) is affected only slightly: it is a median over station-phases.
  - The D-3 list (V-3 generator checks) is affected if it uses TOW2 S analyst picks.
  - Not affected: the EGF sets and the comparators' station terms, which use automatic picks on the waveforms
    (`realdata.egf_library`, `pick_event`; `associate.station_terms`). Nor GaMMA, PyOcto and HARPA, which use
    PhaseNet picks and those terms; nor confirm_ext's statistic, which reads at automatic picks (analyst picks only
    counted for eligibility); nor P1, which uses the picker.
- The frozen tune fit behind the +73 % muting TOW2 S (0.07) is therefore not a reaction to bad analyst picks. It came
  from the tune EGF rows with automatic picks, so it is a separate fact, still to be explained.

## 10. How much of the +73 % comes from muting TOW2/SRT S? (descriptive; `diag/confirm_ext_drop_ts.py`)

The registered confirm_ext run is repeated with one change: the S rows of TOW2 and SRT are removed from **both**
methods' operators, and so from S_mt of the events and of the noise reference. The sample, seeds, filters (4.5 / 4 Hz)
and controls are the same. Reported: the ratio against the best 1-D ray and its interval, next to the registered
+73.3 %. Descriptive only (it changes no criterion; written when the run was launched, before its output).

## 11. Lag against the picker (declared before running; descriptive; `diag/lag_picker_ridgecrest.py`)

Where the lag enters arm D (code, `ttmt.v2.m6.select` / `adcg_loop`): M1 reads each block's onset from the picker's
probability q (local maximum within ±4 samples of the node's predicted onset, `OnsetReader`). The waveform is read at
**that picker onset + lag_s** (`read_vectors(R, s_on + lag)`), and that read gives the detection score s. Blocks
without an onset are read at the prediction + lag. Then `refine_times` and `joint_refit` move each block time within
±2 samples (0.125 s) of that anchor (±4 for unread blocks). These moved times serve for the fit and the pair test,
not for the score s. So the score does not absorb a lag error. The refit absorbs up to 0.125 s.
- Measure: PhaseNet "original" weights (the comparators' and P1's picker) on the same 550 events. Per station-phase,
  the PhaseNet probability maximum within ±0.5 s of the analyst pick (kept when ≥ 0.3) is the picker onset. Then
  R1's estimator (§8) with the picker onset in place of the analyst pick. Also reported: the median picker − analyst
  offset per phase, with 95 % bootstrap intervals.

### 10.1 Result (descriptive; `diag/confirm_ext_drop_ts.json`, `_out.txt`)

With the S rows of TOW2 and SRT removed from both methods, C4t (4.5 Hz) vs the best 1-D ray reading (4 Hz) is
**+82.7 % [+61.5, +98.6]**, improved in 76 % of events (n 550). The registered figure is +73.3 % [+56.1, +91.1]. Same
ray read the same way: +87.1 %. Both controls pass (+97.5 %, −49.1 %). So the +73 % does **not** come from C4t
silencing those two station-phases. With them gone from both methods, the ratio is higher, not lower: those rows
helped the 1-D ray more than C4t. The registered result does not change.

### 11.1 Result (descriptive; `diag/lag_picker_ridgecrest.json`, `_out.txt`)

Measured from the PhaseNet onset, which is arm D's actual reference, on the same 550 events:
- **P lag 0.125 s [0.120, 0.130].** **S lag 0.190 s [0.175, 0.217].**
- Reading at +0.25 s keeps 70 % [63, 77] of the energy at the measured lag (a proxy).
- The picker is 0.022 s later than the analyst for P (n 3900) and 0.058 s earlier for S (n 2285).
- Against the analyst pick (§8) the figures were P 0.127 s and S 0.139 s. So P does not depend on the reference,
  and S moves by the picker's S offset.
- **Absorption by arm D.** The score s is read at the fixed onset + lag_s, so it absorbs none of the offset. The
  refit moves block times by ±0.125 s at most. The P offset (0.25 − 0.125 = 0.125 s) sits exactly at that bound; the
  S offset (0.06 s) is inside it. So the refit can recover P only at its limit and S fully, but the detection score
  still pays the energy cost above.
- The frozen Hi-net value (0.25 s) is not changed here. A per-dataset lag is an amendment for the owner (rule 14/20).

### 11.2 S lag without TOW2 (review of 316da57; `diag/lag_picker_ridgecrest_without_TOW2.json`)

P 0.126 s [0.122, 0.133], S 0.196 s [0.180, 0.213], energy kept at 0.25 s 71 % [65, 78]. These are the same as with
TOW2 (§11.1). TOW2's bad analyst S does not drive the S lag measured from the picker.

## 12. P1 lag: options for the owner (proposal; nothing changed in the frozen config)

- **Hi-net.** In the R1 run (thesis §6.6; `results/taskR1/verif_r1/r1_verification.txt` §4.5), the frozen 0.25 s came
  from onset-to-peak lags measured where PhaseNet read the record: P 0.272 s, S 0.244 s. So, per that record, it is
  already referred to the picker. It was not re-measured here, because the Hi-net waveforms are only on the laptop.
- **Option A (recommended): lag per dataset and phase.**
  - Hi-net stays at 0.25 s.
  - Ridgecrest is fixed at P 0.125 s and S 0.19 s, measured on these 550 confirmation events (not P1 targets).
  - Confirmation: 150 events, by seed 20261230, from the 709 eligible gcal-half events not in the 550. Never the v3
    half and never P1 targets.
  - It passes if each phase's lag lies within ±0.03 s of the fixed value (half a sample at 16 Hz is 0.031 s), with
    its 95 % CI inside ±0.05 s.
- **Option B: one lag per dataset** (Ridgecrest 0.16 s for both phases). Simpler, but it leaves 0.035 s of offset
  on each phase. Fixed and confirmed the same way.
- **Option C: keep 0.25 s everywhere.** Ridgecrest then reads about 70 % of the energy at its measured lag, and P sits
  at the refit's ±0.125 s bound.
- **Controls to repeat in arm D for A or B** (rules 39/40, before P1):
  - known-truth positive and negative controls with the Ridgecrest lag;
  - the default-equivalence check (Hi-net config byte-identical to main);
  - a lag-sensitivity check: the true lag injected and read at ±0.06 s.
  - The change goes in as a P1 amendment (ArmDConfig.lag_s becomes a per-dataset, per-phase table) with the owner's
    words and date.

### 12.1 Owner decision (2026-12-26 11:53 Bogotá, card)

"Uno por red y fase" (option A): Hi-net stays at 0.25 s; Ridgecrest is fixed at P 0.125 s and S 0.19 s, then
confirmed on 150 unused gcal-half events (seed 20261230) with the §12 rule, and the arm D controls are repeated
before P1. The frozen config is not touched until the confirmation passes and is reviewed.

### 12.2 Confirmation of the Ridgecrest lag (declared before running; `lag_confirm.py`)

Written in full in the script's docstring:
- **Sample.** 150 gcal-half events, seed 20261230, excluding confirm.json and the 550 confirm_ext origins. There is
  a P1-target stop, and the day files are sha256-checked.
- **Estimator.** The same as §11.1.
- **Rule.** Each phase passes if |lag − fixed| ≤ 0.03 s and its 95 % CI lies inside fixed ± 0.05 s (P 0.125, S 0.19).
- **Controls.** Positive: onsets shifted by −0.05 s must raise each lag by 0.05 ± 0.02 s. Negative: the rule must
  fail for P at 0.25 s.
- **Order.** It runs once, after review.

### 12.3 Power of the §12.2 rule (review of 013af77, A; `diag/lag_power.py`, `.json`, `_out.txt`)

Method: subsample n of the 550 already measured; 400 subsamples per n, 400 bootstrap draws each. The true lag is
taken equal to the fixed value. Probability that the rule passes:
- n 150: P 1.00, S 0.88, both 0.88.
- n 250: both 0.97.
So n 150 (the owner's approved size) reaches 0.8. n is not changed and no card is needed. The tolerance is not
touched.

### 12.4 Controls corrected (review of 013af77, B)

The onset-shift control passes by construction, because it moves the read window too. It is now labelled a
**wiring** control. The **positive** control is now a waveform shift: the waveforms are delayed by 5 samples
(0.05 s), the picker onsets are kept, and each lag must grow by 0.05 ± 0.02 s. The negative control is unchanged.
- Note (review of 16fa84b): subsampling 150 of the 550 without replacement underestimates the variance (factor about
  0.85). So the S figure of 0.88 is optimistic, and a realistic value is about 0.8. The waveform control shifts by
  0.05 s while the estimator reads on a 0.0625 s grid: if that control fails, the quantisation is diagnosed before the
  result is read.

### 12.5 Result of the lag confirmation (run once, at 16fa84b + this note; `lag_confirm.json`, `lag_confirm_out.txt`)

Sample: 150 of the 709 unused eligible gcal-half events, seed 20261230.
- **Controls pass.** Wiring: P +0.049, S +0.046. Waveform shift: P +0.056, S +0.040, all within 0.05 ± 0.02. The
  quantisation caveat did not bite. Negative: 0.25 s fails for P, as it should.
- **P: 0.119 s [0.115, 0.140]** against the fixed 0.125 → passes.
- **S: 0.211 s [0.168, 0.233]** against the fixed 0.19 → passes (|Δ| 0.021 ≤ 0.03; CI inside [0.14, 0.24]).
- **Verdict: passes (rule §12.2).** Ridgecrest lags P 0.125 s and S 0.19 s are confirmed for the P1 amendment.
  Reading at these lags vs 0.25 s keeps 81 % of the energy on this sample (proxy).

## 13. Calibration file: diagnosis of the §6 failure and a proposed fix (exploratory; declared before running; `diag/p1_cal_picker.py`)

What is now measured, against each §6 failure:
- **Lag control [0.21, 0.30] s.** That range is Hi-net's value. The Ridgecrest lag is measured and confirmed
  (§11-12.5: P 0.125 s, S 0.19 s against the picker). So the control was wrong for this data, not the builder.
  Synthetic known-lag controls return the injected value (§7.1).
- **TOW2 S gain ≈ 0 and its −0.51 s delay.** The builder reads and takes delays at SCSN analyst picks (`load`), and
  70 % of TOW2's analyst S picks are wrong (§9).
- **SRT S delay 1.03 s.** SRT's S is really slow (S−P 1.27 × predicted, §9). The 1.0 s bound was set without data.
- **Law at the grid edges.** It persists with the wide grid and in the frozen tune fit (§7.1). It is a property of
  this empirical operator, not of the confirmation events.

Exploratory test of the fix (no file written; one attempt; counted here):
- The builder's reference becomes the picker, as in arm D. That means PhaseNet "original" v2 onsets, searched within
  ±1.0 s of the 1-D prediction (prob ≥ 0.3), with no analyst picks.
- Then the same fit, split-half check and sanity numbers as §6 are reported: gain range, TOW2 S and SRT S gains,
  maximum |delay|, and the law against the grid.
- Read as: if the TOW2 S gain rises to ≥ 0.1 and the split-half check still passes, the analyst-pick hypothesis
  holds.
- Any change to the registered rule (lag control per network, delay bound, edge criterion) goes to the owner on a
  card (rule 14).

### 13.1 Result of §13 (`diag/p1_cal_picker.json`, `_out.txt`; one exploratory attempt)

- Picker picks: 9214, against 6709 analyst picks. Lag from the picker: 0.148 s at 2 Hz and 0.172 s at 4.5 Hz
  (pooled median; §11's per-station estimator gives P 0.125 s and S 0.19 s at 2 Hz).
- Split-half still passes: +118 % [+82, +155] (n 271) and +112 % [+85, +142] (n 279).
- **The analyst-pick hypothesis is refuted for the gain.** TOW2 S gain stays at 0.010 and SRT S at 0.38. The law
  is still at the edges (3.0, 0.4, 0.0, 16.0); gains span [0.01, 1.43]; the maximum delay is 0.99 s. Sanity under the
  registered rule still fails, on the gain alone.
- The delays change, as expected. TOW2 S is now +0.99 s, because the picker finds the true, late S that the analyst
  pick missed. SRT S is +0.99 s.
- Reading: the fit gives TOW2 S almost no weight whatever the time reference. The cause is in the amplitudes
  (site, or a 1-D model that is wrong for that path), not in the picks.

## 14. Proposed rule change for the calibration file (proposal for the owner, after Hi-net; nothing adopted)

The §6 failure now has measured causes for each check, and none of them is a validity problem of the operator. The
split-half check, which is the validity check, passes with both time references (§6: +135 % / +128 %; §13.1:
+118 % / +112 %).
- **Lag control.** Replace [0.21, 0.30] s, which is Hi-net's value, with two checks. First, the synthetic
  known-lag control: the estimator returns the injected lag within 0.02 s (§7.1, passes). Second, the per-network,
  per-phase lag confirmed on new events (§12.5), measured at the filter the operator uses (`lag_fc`).
- **Gain bound** [0.1, 10] (`GAIN_BOUNDS`). Replace it with stability. Each gain from fit A and fit B must agree
  within a factor 2, or both be < 0.1. A gain near 0 then reads as "the operator does not use this station-phase",
  which is legitimate for an empirical operator if it is stable and the split-half check passes. TOW2 S stays muted.
- **Delay bound** 1.0 s (`DELAY_MAX`). Replace it with 1.5 s, together with split stability (|A − B| ≤ 0.2 s). SRT's
  and TOW2's +1 s S delays match their measured S−P anomalies (§9).
- **Law at the grid edges.** This is reported, not a stop. It persists with the wide grid, so it is a property of
  the empirical form (ADR-0014 states this).
- **Still needed before any file:** the 4.5 Hz lag per network and phase (§2), measured and confirmed like §11-12, and
  the Hi-net half of the file.
These are rule changes after seeing data (rule 14). They go to the owner on one card once Hi-net is measured, with
the validity check unchanged.

## 15. Lag at 4.5 Hz for C4t, Ridgecrest (declared before running; coordinator request 2026-12-26; enmienda 2 guard)

Same method as §11-12.5, with the matched filter at 4.5 Hz (C4t's filter):
- **Fix.** `LAG_FC=4.5 python diag/lag_picker_ridgecrest.py <work>` on the 550 confirm_ext events (not P1 targets).
  The fixed values are the P and S medians, rounded to 0.005 s, written here before the confirmation.
- **Confirm.** `lag_confirm.py` at 4.5 Hz, once, on 150 other unused gcal-half events: seed 20261231, excluding the
  550 and §12.5's 150. The rule (§12.2), the controls (§12.4) and the 0.03 s / ± 0.05 s tolerances are unchanged.
- **Hi-net.** The same two steps, prepared for the laptop when the Hi-net isolated windows exist. They are fixed on
  the tune-free gcal half, never on P1 targets.

### 15.1 Result of the 4.5 Hz fix and the power check (`diag/lag_picker_ridgecrest_fc4.5*`, `diag/lag_power_fc4.5*`, `diag/lag_s_45_shape*`)

- **Fix (550 events, 4.5 Hz):** P 0.125 s [0.113, 0.131]; S 0.2075 s [0.183, 0.273]. Rounded fixed values: P 0.125,
  S 0.21.
- **Power of the §12.2 rule at 4.5 Hz** (rule 30, before any new event): P 0.98-1.00; **S 0.01-0.015 at n 150, 300
  and 450**. The confirmation is **not run**: it cannot pass.
- **Why the S interval does not shrink with n (measured).** The estimator is the median over the 11 stations of
  per-station medians, so its spread comes from stations, not events.
  - S station medians at 4.5 Hz: 0.07, 0.11, 0.16, 0.17, 0.18, **0.21**, 0.27, 0.35, 0.37, 0.59, 1.26 s.
  - At 2 Hz they are tighter around the middle (0.15, 0.19, 0.20, 0.23).
  - The S lag really differs by station (site and path; SLA ~1.3 s), so one network-wide S lag is a poor model at
    4.5 Hz. Neither the rule nor the subsampling is the cause.
  - 27 % of individual S readings fall more than 0.5 s from the pick (23 % at 2 Hz). That points to late S energy
    or coda, not to cycle skipping at 0.22 s.

### 15.2 Options for the owner (with the operator decision, after Hi-net)

1. **C4t at 2 Hz with the confirmed lags (recommended).**
   - Hi-net 0.25 s (R1). Ridgecrest P 0.125 s and S 0.19 s (§12.5). Kernel LEGACY, as registered.
   - Cost in margin, from confirm_ext's descriptive row on the same 550 events: C4t at 2 Hz vs the best 1-D ray at
     4 Hz is +68.3 % [+57.4, +90.7], against +73.3 % for C4t at 4.5 Hz.
   - Nothing more to confirm for Ridgecrest. Hi-net still needs its own C4t check at 2 Hz.
2. **C4t at 4.5 Hz with per-station S lags.** A table per station and phase, fixed on the 550 and confirmed per
   station on new events. That adds 11 parameters and needs its own rule, declared before running.
3. **C4t at 4.5 Hz with a rule on energy.** Accept the network S lag 0.21 s if, on new events, reading at it keeps
   ≥ 90 % of the energy that each station's own median lag would keep. This is a different criterion (rule 14),
   declared before running.

### 13.2 Review of §13.1 (2026-12-26) and the widened check (declared before running; one more exploratory attempt)

Correction to §13.1, rule 18. Two things are **hypotheses**, not measured: that the picker finds the true late S at
TOW2 and SRT, and that the cause of the near-zero gain lies in the amplitudes. The +0.99 s delays sit at the edge
of the ±1.0 s search, and r = 16 sits at the edge of the grid. Only this is measured: the analyst pick does not
cause the ≈ 0 gain.
Widened check: `PICK_WIN=2.0 WIDE=1 python diag/p1_cal_picker.py <work>`. That is a ±2.0 s search and the wide
attenuation grid, with the same outputs. Reading:
- If the TOW2/SRT S delays settle inside ±2 s (not at ±2.0), the late-S reading is supported.
- If the law moves off the edges and the TOW2 S gain rises to ≥ 0.1, the diagnosis changes.

### 13.3 Result of §13.2 (`diag/p1_cal_picker_w2_wide.json`, `_out.txt`; second and last exploratory attempt)

- **Delays.** With the ±2.0 s search, TOW2 S settles at +1.29 s and SRT S at +1.14 s, inside the search and off its
  edge. That supports the late-S reading; it is still not proven that it is the true S.
- **The diagnosis changes.** The law moves to (3.5, 0.0, 0.0, 64): r is again at the largest grid value, and
  bP = bS = 0 sit at the smallest. **TOW2 S gain rises to 0.51, and SRT S drops to 0.04.** The near-zero gain moves
  from one station to another when the grid and the search change. So it is not a fixed property of TOW2. It is a
  trade-off between the S/P ratio r and the S gains, which the data cannot separate (the review's H1 point).
- The split-half check still passes: +117 % [+83, +156] (n 271) and +124 % [+94, +152] (n 279). Gains span
  [0.04, 1.88]; the maximum delay is 1.29 s. Sanity under the registered rule fails.
- **Consequence for §14.** The fit is ill-conditioned between r and the S gains. The proposal must address that
  before any new rule: fix r = 1, or alternate law and gains, as the review suggested. The gain-stability rule of §14
  would probably fail between halves, because the muted station can change. §14 is kept as a draft and is **not**
  brought to the owner until a declared fix is tested.

### 13.4 Third attempt (declared before running; last one under instruction 1): the owner's 2 Hz pairing with r fixed

After the owner's "2 Hz" decision (GCAL card §19.2), P1 needs a 2 Hz file. The run is
`CAL_FC=2.0 R_FIX=1 PICK_WIN=2.0 python diag/p1_cal_picker.py <work>`: candidate filter 2 Hz, the wide grid
restricted to r = 1 (which removes the r / S-gain trade-off of §13.3), picker onsets within ±2 s, and the same split
and sanity outputs. Reading:
- If the split passes, no gain < 0.1 and the law is off the edges, the r = 1 form is the candidate fix for the
  owner, with the rule change of §14.
- If not, the calibration file is recorded as not achievable in this form (rule 39: the code is audited, and the
  attempts are counted: §6, §7, §13.1, §13.3, §13.4).

### 13.5 Result of §13.4 (`diag/p1_cal_picker_w2_r1_fc2.json`, `_out.txt`)

- **Split-half passes:** C4t at 2 Hz with the other half's fit vs the best 1-D ray at 4 Hz: +108 % [+75, +144]
  (n 271) and +110 % [+82, +138] (n 279).
- **Gains are all ≥ 0.1:** range [0.146, 1.45]. The lowest S gains are SRT 0.15, TOW2 0.31 and SLA 0.44; P gains are
  0.98-1.07. Fixing r = 1 removes the near-zero gain.
- **Still failing the registered sanity rule:**
  - the maximum |delay| is 1.29 s against the 1.0 s bound. These are the late S delays at TOW2 and SRT, inside the
    ±2 s search;
  - the law (4.0, 3.2, 0.1, 1.0) has a = 4.0 at the top of the wide grid.
- **Reading by the declared rule:** not a clean pass, because the law is at an edge. This was the third and last
  attempt. The candidate fix for the owner is the r = 1 form at 2 Hz, with the §14 rule changes for the delay bound
  and the lag control, plus either an a grid extended beyond 4 or the edge reported rather than a stop. That is a
  rule change after seeing data, so it goes to the owner on a card once Hi-net is measured (rule 14). No file is
  written.

### 13.6 TOW2 S delay: +1.29 s here, +0.66 to +0.80 s in PR #98 (review request; `diag/tow2_s_delay_compare.py`, `.json`, `_out.txt`)

Same 1-D model (Hadley-Kanamori, `pred_model`) and the same 550 events, at TOW2:
- **Picker, ±2 s search:** median +1.29 s on 535 of 550 events. It is tightly clustered: 417 of 535 fall in
  [+1.0, +1.5) s, and there is no second mode. So it is not a cycle skip.
- **Analyst S, all:** −0.51 s (n 161). **Analyst S that is plausible** by #98's rule (S−P within [0.8, 1.6] ×
  predicted): +0.56 s (n 35).
- **Picker − analyst on those same 35 plausible events: +0.36 s.** At the other stations the picker is 0.06 s
  earlier than the analyst for S (§11.1).
- So the half second splits into two parts (measured):
  - about +0.36 s because PhaseNet's S maximum at TOW2 comes later than the analyst's plausible S;
  - about +0.2 s between #98's figure, which is its median over all catalogue events at the catalogue's location and
    depth (n 202), and the 0.56 s on our 35 events.
- **Hypothesis (rule 18), not tested:** TOW2 sits next to the fault zone. The analyst marks the first (fast) S and
  PhaseNet the stronger later energy, from S splitting or a converted phase. A polarisation analysis of the TOW2
  horizontals would close it.
- **For P1** this difference does not decide anything, because arm D reads from the picker's onset. The delay that
  counts there is the picker-referenced one.

### 13.7 Simplest exit, checked at 2 Hz (descriptive; `diag/confirm_ext_drop_ts.py` with CAND_FC=2.0, `diag/confirm_ext_drop_ts_fc2*`)

Removing the S rows of TOW2 and SRT from both methods, with C4t at 2 Hz (the owner's filter) against the best 1-D
ray at 4 Hz, gives **+78.4 % [+61.1, +98.4]**, improved in 72 % (n 550). Both controls pass. The 2 Hz row with all
rows is +68.3 % [+57.4, +90.7]. So leaving TOW2 S and SRT S out loses no margin at 2 Hz.

### 14.1 Options for the owner's card on the calibration file (after Hi-net; the §14 draft is replaced)

1. **Leave TOW2 S and SRT S out of the calibration and of arm D's operator (recommended, simplest).** The remaining
   rows are fit as registered. This needs a re-run of the builder at 2 Hz with r = 1 or as registered, and the
   delay bound then only has to cover the other stations (§13.5: all ≤ 0.92 s). Rule change: two station-phases
   are excluded by name, for measured reasons (§9, §13.6).
2. **The r = 1 form at 2 Hz with all rows** (§13.5). It needs the delay bound raised to 1.5 s and the a edge
   accepted or the grid extended.
3. **Keep the registered rule.** No calibration file is possible, so C4t does not enter P1 and P1 runs with the
   registered operator.

### 13.8 Excluding only TOW2 S, at 2 Hz (descriptive; `DROP_S=TOW2 CAND_FC=2.0`, `diag/confirm_ext_drop_tow2_fc2*`)

C4t at 2 Hz vs the best 1-D ray at 4 Hz, with TOW2 S removed from both methods: **+75.2 % [+60.8, +94.9]**, improved
in 70 % (n 550). Both controls pass. For comparison, all rows give +68.3 % and dropping TOW2 S and SRT S gives
+78.4 %. These figures come from the same 550 events. Whichever option is chosen is confirmed on new events, with
its rule and power written before (rule 16). The owner's card was posted 2026-12-26.

## 16. Owner decision on the calibration file (2026-12-26 13:17 Bogotá, card): "Quitar solo la S de TOW2"

Declared before running, as the owner's card set it:
- **Builder:** `python p1_cal.py --work <work> --fc 2.0 --exclude TOW2:S --lag-by-network --out
  p1_calibration_ridgecrest.json`.
  - The filter is 2 Hz (owner, 12:45). TOW2 S is left out of the fit, the reads, the delays and the sanity check;
    its gain in the file is 0 and the file lists it under `excluded`. The lag control is the per-network lag
    confirmed in §12.5 (owner, 11:53), not [0.21, 0.30].
  - Everything else is as registered (§1): analyst-pick reference, registered grid, split-half rule, gains in
    [0.2, 5], |delay| < 1.0 s. With no flags, p1_cal behaves exactly as before.
- **Code:** `ttmt.gcal.excluded_rows`. `arm_d.load_gcal` requires gain 0 on excluded rows. Tests:
  `test_excluded_rows`, `test_excluded_rows_in_the_file` (a file without the field behaves as before).
- **Confirmation on new events (rule 16, written before the file exists):**
  - Data: 150 gcal-half events, seed 20261232, excluding the 550 confirm_ext events and the 150 of §12.5.
  - Statistic: C4t from the frozen file (2 Hz, TOW2 S out) against the best 1-D ray at 4 Hz, which keeps all rows,
    as the fair rival.
  - Pass: the lower end of the 95 % CI is > 0. Both controls must pass.
  - Power: the detectable effect at n 150 is about +16 % (§15 table, sd 0.49), against the +75 % expected (§13.8).
  - It runs once, after the file passes and the code is reviewed.
- If the builder fails the registered sanity check, it is reported as it stands and goes to the owner (rule 14).

### 16.1 Result of the §16 builder (`p1_cal_s16_out.txt`, `p1_cal_s16.json`; no file written)

**The file fails the registered sanity check.** The split-half check passes: +116 % [+80, +148] (n 271) and +107 %
[+80, +135] (n 279). But the gains span [0.03, 1.34] against the bound [0.2, 5], the maximum |delay| is 1.03 s
(SRT S, analyst reference), and the gain fit did not converge. The law is (2.0, 1.6, 0.4, 16), with r again at the
top of the grid. Excluding TOW2 S alone does not fix the r / S-gain trade-off (§13.3): the low gain moves to
another row.

### 16.2 Exploratory check (declared before running; fourth attempt, counted): `diag/p1_cal_s16_explore.py`

The same 2 Hz, TOW2-S-out builder in two forms, the registered grid and r = 1: per-row gains, S delays,
convergence and split. This is to show the owner exactly which bound fails in each form. No file is written.

### 16.3 Results of §16.2, and the next check (declared before running; fifth attempt, counted)

§16.2 (`diag/p1_cal_s16_explore.json`, `_out.txt`): in both forms, with TOW2 S out and the analyst reference, the
fit sets **SRT S gain to 0.03**: 0.029 with the registered grid, 0.028 with r = 1. That is below the 0.2 bound, and
the SRT S delay of 1.03 s is above the 1.0 s bound. Neither fit converges. Every other gain lies in [0.57, 1.34],
and the split passes in both (+107 % to +116 %). So the fit leaves SRT S unused as well.
Next check: `EXCL_S=TOW2,SRT N_FORMS=1 python diag/p1_cal_s16_explore.py <work>`, the registered grid with S out at
TOW2 and SRT, and the registered sanity check. It is for the owner's next card. Nothing is written.

### 16.4 Result with S out at TOW2 and SRT (`diag/p1_cal_s16_explore_TOW2_SRT.json`, `_out.txt`), and what the five attempts show

With S out at both TOW2 and SRT, **SLA S drops to 0.128** and LRL S to 0.49. The fit does not converge. The law
is (3.0, 1.6, 0.4, 16), and the sanity check fails again. The split passes: +117 % [+82, +148] and +113 % [+83, +136].

**Measured conclusion of the five attempts** (§6, §13.1, §13.3, §13.5, §16.1-16.4):
- The free per-row gains plus a law with r are ill-conditioned. Each time a muted S row is removed, the fit mutes
  the next weakest one (TOW2 → SRT → SLA), and it never converges with the registered grid.
- The registered sanity bound (gains ≥ 0.2) is not reachable in this form.
- The validity check (split-half, held-out half) passes in every form: +107 % to +135 %, with every lower end
  ≥ +75 %.
So the operator's advantage is stable, but its individual gains are not identified. That is a property of the
empirical form (ADR-0014), not a data error. The owner decides (rule 14); the options are on the 2026-12-26 card.

## 17. Known-truth audit of the gain fit (rule 39; declared before running; no new event read; sixth attempt, counted)

`diag/fit_gains_audit.py` uses the real geometry, operators and weights of the 550 events at 2 Hz (§16 rows,
TOW2 S out), but synthetic read vectors: v_e = diag(c_true · a(p3_true)) G_e m_e + noise. Here m_e is a random
tensor, c_true is drawn in [0.5, 1.5] per (station, phase), p3_true = (1.0, 0.2, 0.2, 2.0), and the noise level is
set so the mean captured fraction matches the real one. Checks:
1. **Recovery.** With p3 known, `fit_gains` recovers c_true (median relative error < 10 %, no gain < 0.2), and
   converges with 200 iterations and with 2000.
2. **Start.** Three starts (ones, random, c_true) give the same gains within 1e-3.
3. **Scale.** The degeneracy between r and the mean S gain, and between the gains and m, is checked by refitting
   with the law fitted on the grid (as the builder does).
4. **Polarity (hypothesis for the muted rows).** One S row's sign is flipped in half of the events. If its gain goes
   to ≈ 0, a sign inconsistency between data and model explains muted rows. The real rows are then tested for it by
   the sign of their per-event least-squares fit.
A defect found here (non-convergence, a missing normalisation) is fixed as a bug, not as a rule change.

### 17.1 Result of §17 (`diag/fit_gains_audit.json`, `_out.txt`)

- **The fit code is right on known truth.**
  - With p3 known, the gains are recovered with a median relative error of 11 % (max 44 %), no gain below 0.62,
    and the same values after 200 and 2000 iterations (difference 2e-8). The synthetic noise gives a captured
    fraction of 0.41, against 0.46 in the real data.
  - With the law fitted on the grid: p3 (1.5, 0.0, 0.1, 2.0), against the true (1.0, 0.2, 0.2, 2.0). The r value is
    right, the gains are recovered as well, and nothing collapses.
  - A sign flip on one S row in half of the events does not drive its gain to 0 (1.31, true 1.19).
  So the collapse and the non-convergence on real data come from the data, not from the code.
- **New clue (hypothesis): polarity.** Take the fraction of events whose read agrees in sign with the per-event fit,
  per row. With synthetic data it is 0.55-0.97 for every row. In the real data it is lower everywhere, and below
  0.5 at several rows: SLA P 0.15 and S 0.13, SRT S 0.21, WBM S 0.21, LRL S 0.22, CCC S 0.29, WCS2 P 0.31. Values
  well below 0.5 mean systematic anti-agreement, which a polarity or orientation mismatch between data and model
  would produce. The muted gains (SRT, SLA) are among these rows.

### 17.2 Polarity probe (declared before running; exploratory): `diag/polarity_probe.py`

For each station, the data sign is flipped, one option at a time: all components, Z, horizontals, E, N. Agreement
and the mean captured fraction are recomputed. If a flip lifts a station from < 0.5 to the synthetic baseline, and
raises the fraction, it points to a polarity or orientation error at that station. It is then checked against the
StationXML (rule 35) before anything changes.

### 17.3 Result of §17.2 and a defect found (written before any of the runs below)

- **The polarity hypothesis is refuted** (`diag/polarity_probe.json`). Flipping a station's data sign leaves its
  agreement almost unchanged: SLA all components 0.127 → 0.127, and the mean fraction moves < 0.002. The low
  agreement is not polarity. The real cause: for many rows the read vector is exactly 0. That happens for SLA in 77 %
  of events, LRL 53 % and CLC 46 %, because those stations have no pick for that phase. `read_at_best` returns 0 where
  the arrival is not finite. These rows still keep their full weight w, since the station has data.
- **Defect (implementation, rule 39).** In `p1_cal.rows_for`, and in `run.py` `Cal.add` (which the frozen C4t used),
  an unpicked station and phase enters the gain fit as an observed amplitude of 0 at full weight. That pulls its gain
  towards 0, and most strongly for the stations picked least often. It is consistent with what we saw: the next S row
  is muted each time one is removed, and TOW2 S / SRT S / SLA come out ~0. The §17 synthetic audit had no zeros, so it
  could not show this.
- **Known-truth check of the defect (declared; `diag/fit_gains_audit.py` part 5).** Same synthetic data as in §17, with
  v set to 0 on the real unpicked pattern and the weights kept. Expected: the gains of the often-unpicked rows
  collapse. With those rows masked (w = 0, v = 0), the gains are recovered as in §17. If the first does not collapse,
  the defect is not the cause and this section is withdrawn.
- **Fix (not a rule change):** `--mask-unpicked` sets w = 0 and v = 0 on the 3 rows of every station and phase whose
  arrival is not finite, per event. A missing reading is missing data, not a zero.

### 17.4 Comparison of all viable variants (owner 2026-12-26 13:44 Bogotá: try every reasonable path, keep the bar)

The owner chose on the card (13:42 Bogotá) "Validar con eventos nuevos". In his words: "no significa tomar siempre un
único camino ... todos los posibles caminos y ver cuál sirve ... hacer que funcione manteniendo la calidad".

- Variants, all on the same 550 already-used events at 2 Hz with the §17.3 fix:
  - V0: all rows.
  - V1: without TOW2 S.
  - V2: without TOW2 S and SRT S.
  - V3: all rows, gains regularised (ridge towards 1 at λ = 1.0, 10× the registered 0.1).
  - V4: without TOW2 S, with ridge λ = 1.0.
- Each is judged by the **original registered rule, unchanged**: gains in [0.2, 5], |delay| < 1.0 s, converged
  (§11 definition), split-half C4t vs best 1-D ray with CI lower > 0 in both halves, and the lag control.
- **Choice (written now):** among the variants that pass the original rule, the one with the fewest left-out rows
  and the smallest ridge (simplest). Ties go to the larger minimum split-half gain. Only if none passes: report that,
  and apply the same order to those that fail only on the lower gain bound. This is the low-gain path the owner
  accepted on the card, and the report would say so.
- Only the chosen variant goes to the 150 new events, once (seed 20261232, as declared): C4t with that file at 2 Hz
  vs the best 1-D ray at 4 Hz, with all rows; it passes if the CI lower bound > 0. This counts as attempts 6-10
  (rule 28). Also descriptive, with nothing new read: the frozen C4t fit with the same fix on the 550 confirmation
  events, to see whether the registered +73 % / +68 % was held back by the defect. The registered figures stay as
  they are.

### 17.5 First pass of §17.4 and what follows (results reported as they came out; additions declared here before running)

- **Known-truth check of the defect** (`fit_gains_audit.json`, part 5). With zeros on the real unpicked pattern and
  the weights kept, the gains of the often-unpicked rows (42 rows, > 40 % unpicked) are biased low: median
  ratio to the truth 0.84. Masked, the ratio is 1.00. The bias is real, but in synthetic data it does **not**
  produce a collapse to ~0. So, as declared in §17.3, it is not shown to be the sole cause. On the real data the fix
  does matter: the minimum gain goes from ~0.03 (attempts 1-5) to 0.25-0.89.
- **First pass, all FAIL.** Run without `--lag-by-network` by my mistake, so the lag control in this pass is the
  pre-owner LAG_CTRL, which fails by design (§16). Results:

  | Variant | Split-half (both CI > 0) | Gains | max \|delay\| | Converged |
  |:--|:--|:--|:--|:--|
  | V1 | +130 % / +124 % | [0.25, 1.71] | 1.03 s | no |
  | V2 | +131 % / +131 % | [0.40, 1.61] | 0.92 s | no |
  | V3 | +117 % / +119 % | [0.85, 1.22] | 1.03 s | yes |
  | V4 | +125 % / +120 % | [0.89, 1.18] | 1.03 s | yes |

  V0 was killed for lack of memory. Law p3 = (0.0, 1.6, 0.4, 16.0) in all of them, at the grid edges.
- **Second pass (declared now):**
  - V0-V4 again, with `--lag-by-network` (the registered lag control after the owner's decision).
  - Two additions, counted as attempts 11-12:
    - V2i: V2 with up to 5000 ALS iterations. The convergence criterion is unchanged (change < 1e-8 between n and
      n + 1); only more iterations are allowed to reach it.
    - V5: without TOW2 S and SRT S, with ridge λ = 1.0. This combines the two changes that each fixed one failure.
  - Selection as in §17.4, with the original rule unchanged.
  - The script now prints which row has the largest |delay|.
  - Changing the iteration count after seeing data is declared here (rule 14). The owner's OK is asked if V2i is
    the one chosen.
- **Second-pass results, and an error of mine (rule 22).** The §17.4 / §17.5 runs omitted `--fc 2.0`, so they ran
  at the registered default of 4.5 Hz, not at the owner's 2 Hz. They are kept as a record at 4.5 Hz
  (`diag/s175/`):

  | Variant (4.5 Hz) | Split-half A→B / B→A | Gains | max \|delay\| (row) | Conv. | Rule |
  |:--|:--|:--|:--|:--|:--|
  | V0 all rows | +128 % / +127 % | [0.02, 1.33] | 1.03 (SRT S) | yes | fails |
  | V1 −TOW2 S | +130 % / +124 % | [0.25, 1.71] | 1.03 (SRT S) | no | fails |
  | V2 −TOW2 S −SRT S | +131 % / +131 % | [0.40, 1.61] | 0.92 (CCC S) | no | fails |
  | V3 ridge 1 | +117 % / +119 % | [0.85, 1.22] | 1.03 (SRT S) | yes | fails |
  | V4 −TOW2 S, ridge 1 | +125 % / +120 % | [0.89, 1.18] | 1.03 (SRT S) | yes | fails |
  | V5 −TOW2 S −SRT S, ridge 1 | +130 % / +126 % | [0.90, 1.13] | 0.92 (CCC S) | yes | **passes** |
  | V2i V2 with 5000 iterations | +131 % / +131 % | [0.40, 1.61] | 0.92 (CCC S) | yes | **passes** |

  All split-half CIs have a lower bound ≥ +86 %. The law p3 = (0.0, 1.6, 0.4, 16.0) sits at grid edges in every
  variant. The registered rule does not check this, but it is an open quality point.
- **Third pass (declared now): the same 7 variants at `--fc 2.0`**, with nothing else changed (`diag/s176/`). The
  selection and the confirmation follow §17.4 on these 2 Hz results.

### 17.6 Third pass at 2 Hz: the only one that counts (`diag/s176/`), the choice, and the confirmation

- **The owner's decision of 12-26** on the calibration file was a card tap on the option "Quitar solo la S de TOW2"
  (13:17 Bogotá); a later tap chose "Validar con eventos nuevos" (13:42 Bogotá). The words quoted in §17.4 are his
  written message of 13:44 Bogotá.
- **Results at 2 Hz** (original rule, unchanged; lag control per network):

  | Variant | Split-half A→B / B→A (CI lower) | Gains | max \|delay\| (row) | Conv. | Rule |
  |:--|:--|:--|:--|:--|:--|
  | V0 all rows | +96 % (+67) / +115 % (+83) | [0.02, 1.14] | 1.03 (SRT S) | yes | fails |
  | V1 −TOW2 S | +103 % (+68) / +110 % (+84) | [0.04, 1.13] | 1.03 (SRT S) | yes | fails |
  | V2 −TOW2 S −SRT S | +104 % (+66) / +114 % (+85) | [0.67, 1.32] | 0.92 (CCC S) | no | fails |
  | V3 ridge 1 | +94 % (+65) / +107 % (+77) | [0.85, 1.07] | 1.03 (SRT S) | yes | fails |
  | V4 −TOW2 S, ridge 1 | +95 % (+64) / +111 % (+83) | [0.90, 1.07] | 1.03 (SRT S) | yes | fails |
  | **V5** −TOW2 S −SRT S, ridge 1 | +104 % (+66) / +112 % (+84) | [0.95, 1.06] | 0.92 (CCC S) | yes | **passes** |
  | **V2i** V2, 5000 iterations | +104 % (+66) / +114 % (+85) | [0.67, 1.32] | 0.92 (CCC S) | yes | **passes** |

  Read plainly:
  - V0, V1, V3 and V4 fail only because the SRT S delay is 1.03 s, against the registered < 1.0 s. SRT's slow S is
    real (§13.6), and the bound is not loosened.
  - V0 and V1 also have a gain ~0. V2 fails only on convergence. 5000 iterations reach it with the same gains as at
    200, to 2 decimals.
- **Caveats (quality, not part of the rule):**
  - The law sits at grid edges in every variant: bP = 1.6 and r = 16 are both maxima of ATT_GRID (bS = 0.4 is
    interior; a = 0.5-1.5 moves).
  - S/P r = 16 is the largest the grid allows. The wide grid (§13.2) moved the fit to its new edges too. So the law
    is an empirical fit, not a physical estimate (ADR-0014 draft says so).
  - Removing SRT S drops a real arrival from the operator (§13.6). Like any excluded row, its energy stays in the data.
- **Excluded rows in arm D** (`test_excluded_row_counts_as_absent_without_penalty`, known truth, 3 sources):
  - With S1 S excluded, adding the real S1 S arrival to the data never lowers a score. Measured: +9 %, +93 %, +69 %
    over the record without it, with the same noise and scaling. So the excluded row is not read as a misfit.
  - It is not exactly "absent", though: the arrival's energy can still be read by other rows. Control: with the full
    file (S1 S modelled) the same arrival raises the scores by +19 %, +111 %, +144 %.
- **Attempts (rule 28)** on the 550 already-used events:
  - attempts 1-5: §6-§16;
  - 6: the §17 audit;
  - 7: the polarity probe;
  - 8-12: first pass;
  - 13-19: second pass (4.5 Hz by mistake);
  - 20-26: this pass. Only these last seven count for the choice.
- **Choice by the §17.4 rule:** both V5 and V2i pass with the same 2 rows left out. The smaller ridge goes first,
  so V2i (ridge 0.1 as registered) wins. But V2i needs the declared iteration change, and V5 the declared ridge
  change. Each is a change after seeing data (rule 14), and it is the owner's to approve. Following rule 44 (try
  every viable path), the proposal is to **take both to the 150 new events**:
  - Holm step-down, one-sided α 0.025, as the coordinator allowed.
  - Declared order if both pass: V2i goes to P1 (registered ridge), V5 is reported.
  - If only one passes, that one goes to P1.
- **Confirmation (declared now, before any new event is read):** `python run.py confirm_calfile --work <work> --files
  diag/s176/V2i.cal.json diag/s176/V5.cal.json` (2 Hz candidate, 4 Hz ray, n 150, seed 20261232).
  - The sample excludes the confirm.json origins, the 550 and the 150 of §12.5.
  - Statistic, usability rule and +/- controls are those of confirm_ext. The candidate operator comes from the
    file: gains, law and delays.
  - The rival is the best of the 1-D ray read at predicted times and read with delays. Its delays are the analyst
    pick minus predicted, median over the same 550 calibration events, every row (TOW2 S and SRT S included).
  - A file passes if its Holm step rejects (p_one_sided ≤ 0.0125 for the smaller p, then ≤ 0.025), both controls
    pass and n ≥ N_MIN.
  - Power: the split-half lower bounds are ≥ +64 %. The detectable effect at n 150 with sd 0.49 is about +18 % at
    α 0.0125. Power for the expected ~+100 % is ≈ 1.
  - It runs once, after review and the owner's OK.

### 17.7 Review of 821dc5b (A, B, C): declared before any new event is read

- **A. Leaving SRT S out is a change of criterion (rule 14), declared here.**
  - §16 registered only the TOW2 S exclusion, which the owner chose by card tap.
  - V5 and V2i pass only because SRT S is also out. Its delay of 1.03 s fails the registered bound of 1.0 s, and the
    slow S at SRT is real (§13.6).
  - **Alternative that keeps SRT S: V4** (−TOW2 S, ridge 1, all other rows), with SRT S given its own delay term
    exempt from the 1.0 s bound. Its 2 Hz result on the 550 events is already in hand: split-half +95 % / +111 %
    (CI lower +64 % / +83 %), gains [0.90, 1.07], converged. The exemption is the only thing it fails.
  - That exemption is also a change of criterion. It removes less data than V5 (one bound relaxed for one row,
    instead of one real arrival dropped). By rule 44 it is offered to the owner first among the changes.
  - V1 (registered ridge, SRT kept) still fails on a gain of 0.04, so no version that keeps SRT S passes at the
    registered ridge.
  - So the three viable paths all need one owner-approved change each:
    - V4 + SRT exemption (keeps SRT S; ridge 1);
    - V5 (drops SRT S; ridge 1);
    - V2i (drops SRT S; registered ridge with 5000 iterations).
- **B. Fair rival (rule 26).**
  - In the split-half check of `p1_cal.py`, the rival already gets the same picks and exclusions as the candidate.
    `rows_for` applies EXCL (and the §17.3 mask) to every call, including the 4 Hz ray rows `rr`, so `q["w"]` is 0 on
    the same rows. The rival's delays come from `fit(rr)`, i.e. the same analyst picks with the same rows out.
  - So the split-half advantages of §17.6 are already against a rival with the same exclusions. Re-running them
    "with the same exclusions" changes nothing (0 %).
  - The +73 % confirmation (`confirm_ext`): both candidate and rival used the same delay terms (tune
    `pick_event`, `terms_t`), with no row excluded on either side, so it was fair as run.
  - For `confirm_calfile` the rival is now the best of three readings: `ray` (predicted times); `ray_d` (analyst
    delays on the 550, every row); and `ray_dx`, new: the file's own delays and exclusions given to the rival. The
    controls use the same three. The dry run (`diag/confirm_calfile_dryrun_out.txt`) runs end to end.
- **C. The +20 % goal applies (section 6, rule 36).** Each file gets one of four zones:
  - **passes**: Holm rejects, the estimate is ≥ +20 %, both controls pass and n ≥ N_MIN;
  - **near**: Holm rejects but the estimate is < +20 %, or the estimate is ≥ +20 % but Holm does not reject;
  - **fails**: neither;
  - **invalid**: a control fails or n < N_MIN.
  The stage prints and stores the zone. A file in "near" goes to the owner and is not used in P1 without his word.
- **V4x built** (`--exempt-delay SRT:S`, `diag/s176/V4x.*`): it passes with the SRT S delay (1.03 s) exempt. The
  largest bounded delay is CCC S. Its numbers are those of V4 above. The file records `delay_exempt`, which was added
  by hand to this first file because the field was coded right after the run; the code now writes it.

### 17.8 Review of 5b132b8: cap on the exemption, truncation check, V4x regenerated (declared before regenerating)

- **Not truncated.** The file's delays are not searched. Each one is the median of analyst pick minus predicted
  travel time over the calibration events (`p1_cal.rows_for`: `d = arr - (te + tt)`). For SRT S: n 171, median
  1.033 s, bootstrap 95 % CI [0.991, 1.057], quantiles 5/25/75/95 % = 0.12 / 0.85 / 1.12 / 1.23 s, range
  −0.83 to 1.34 s. The ±1 s edge is the §13 picker search window, which these delays do not use.
- **Cap:** an exempt delay must still be < 1.5 s (`EXEMPT_CAP`), i.e. the registered bound + 50 %, above the 95 %
  quantile of SRT S. Above the cap the file fails.
- **V4x regenerated by the code**, with no field added by hand (`diag/s176/V4x.*`).
- **Power with three files** (Holm, smallest p at 0.025/3 = 0.0083): the detectable effect at n 150 goes from about
  +16 % (§15 method, α 0.025) to about **+19 %**. The split-half lower bounds are ≥ +64 %, so power for the expected
  ~+100 % stays ≈ 1, and the +20 % goal sits just above the detectable effect.
- **Order if more than one file passes (declared now):** V4x first (it keeps the most data: SRT S stays), then V2i
  (registered ridge), then V5. The first one that passes goes to P1; the others are reported.
  - Three files: `python run.py confirm_calfile --work <work> --files diag/s176/V4x.cal.json diag/s176/V2i.cal.json
    diag/s176/V5.cal.json --out confirm_calfile.json`
  - Fewer files: the same command with only the files the owner keeps.
- **Note (review of 8535e75):** in V2i and V5 the largest bounded delay is CCC S at 0.918 s, close to the 1.0 s
  bound. A small shift in the calibration events could make it fail, and that shift would not be a reason to move
  the bound.

### 17.9 Owner decision (2026-12-26 18:02 Bogotá, card tap): "Las tres, con corrección Holm"

V4x, V2i and V5 are confirmed once on the 150 new events (§17.6-17.8). The order if more than one passes is V4x,
then V2i, then V5. The run is the §17.8 command at this commit, in the cloud. The events read are logged in
docs/DATA_USE_LEDGER.md.

### 17.10 Result of the one confirmation on 150 new events (run once, 2026-12-26 23:03-23:20 UTC, f232edd)

- Run: `run.py confirm_calfile --files V4x V2i V5`, seed 20261232, 150 of 559 eligible gcal-half events never used
  before. Usable: 150 for each file, none dropped. Output in `confirm_calfile.json` (+ `_0/_1/_2`) and
  `confirm_calfile_out.txt`.
- Primary, each file at 2 Hz vs the best 1-D ray reading at 4 Hz, with bases ray, ray_d and ray_dx:

  | File | Gain [95 % CI] | Improved | One-sided p | Holm threshold | Controls + / − | Zone |
  |:--|:--|:--|:--|:--|:--|:--|
  | V4x (keeps SRT S, delay exempt) | +55.5 % [+29.4, +100.3] | 70 % | < 1e-4 | 0.0125 | +74.2 % / −54.7 % pass | passes |
  | V2i (−TOW2 S −SRT S, 5000 iterations) | +66.9 % [+30.2, +106.3] | 66 % | < 1e-4 | 0.0083 | +75.0 % / −52.2 % pass | passes |
  | V5 (−TOW2 S −SRT S, ridge 1) | +70.8 % [+30.9, +111.6] | 67 % | < 1e-4 | 0.0250 | +69.0 % / −52.9 % pass | passes |

- **Reading (rules 15, 16, 36).**
  - All three meet the rule as registered: Holm rejects, gain ≥ +20 %, controls pass, n ≥ 15.
  - By the order declared before reading (§17.8: V4x, V2i, V5), **V4x is the P1 calibration file**. It keeps the
    most data.
  - Its point estimate is the lowest of the three. The intervals overlap widely, so the data do not separate the
    three. That V4x is weaker than the others is a hypothesis, not a measured fact.
- **What these figures are.** A ratio of margins on Ridgecrest only, not a detection gain. The file is used only if
  the owner adopts the operator after Hi-net.
- The "verdict needs both sets" line printed by the stage belongs to the operator test (§6 of the GCAL card), not
  to this Ridgecrest calibration file, whose rule (§17.6-17.8) is Ridgecrest only.
- Events spent: logged in docs/DATA_USE_LEDGER.md. 409 eligible gcal-half events remain unread.

### 17.11 Preparing the 4.5 Hz path (exploratory, used data only; declared before running, 2026-12-27 08:00 UTC)

The Hi-net reading (GCAL card §19.12-19.15) has C4t passing at 4.5 Hz, but P1 is set at 2 Hz. If the owner chooses
4.5 Hz, three pieces are missing: a 4.5 Hz calibration file, the S reading lag at 4.5 Hz, and the Hi-net lag at
4.5 Hz. This section prepares the first piece on the 550 events already used; nothing new is read.

- **Run (attempt 27).** V4x's settings at `--fc 4.5`:
  `python p1_cal.py --work <work> --fc 4.5 --mask-unpicked --exclude TOW2:S --exempt-delay SRT:S --lag-by-network --out diag/s45/V4x45.cal.json --report diag/s45/V4x45.json`.
- **Reading.**
  - The same rule as §17.6 is applied: split halves CI > 0, sanity, convergence.
  - The lag control `--lag-by-network` stands for the 2 Hz lags only. At 4.5 Hz the S lag is not fixed (§15), so a
    PASS here is "file ready except the lag". It is not a confirmed file.
  - A 4.5 Hz file would still need its own confirmation on 150 new events from the 409 never read (seed declared
    then), and the owner's choice of filter.
- **Attempt 27 result.**
  - Split halves pass: +129.7 % [+91.2, +164.2] and +124.3 % [+99.5, +159.9].
  - Sanity FAILS: the fit did not converge in 200 iterations. Gains are [0.25, 1.71]; the largest |delay| is 1.03 s
    at SRT S, which is exempt, and the next largest is at CCC S. The law is at the grid edges again: (0, 1.6, 0.4, 16).
  - Lag 4.5 Hz, network median: 0.132 s, IQR [0.04, 0.49] (wide, as in §15).
  - The file is not written.
- **Attempt 28 (declared now, before running).** The same settings with `--iters 5000`, the V2i route of §17.5. The
  reading is the same.
- **Attempt 28 result (2026-12-27).**
  - Converged in ≤ 5000 iterations. Split halves +129.7 % [+91.2, +164.2] and +124.3 % [+99.5, +159.9]. Gains
    [0.25, 1.71]; |delay| max 1.03 s at SRT S (exempt); law (0, 1.6, 0.4, 16), at the grid edges.
  - The §17.6 rule **passes** on used data. Written: `diag/s45/V4x45i.cal.json`, sha256 8cf4e15f…9a9df1.
  - Limits, all of them open:
    - The file carries `lag_s` 0.132 s, the network median over P and S at 4.5 Hz, IQR [0.04, 0.49]. That is not a
      confirmed lag: the S lag at 4.5 Hz is station-dependent (§15), so this value must not be used as is.
    - This is "ready except the lag". It is not confirmed on new events.
    - It is not adopted; that needs the owner's choice on the card.
  - Next steps if the owner takes 4.5 Hz:
    - the S lag at 4.5 Hz, by network or by station, fixed on the 550 used events;
    - one confirmation of the file and the lag on 150 of the 409 unread events, with the seed declared then;
    - the Hi-net lag at 4.5 Hz on the laptop.

### 17.12 S reading lag at 4.5 Hz per station (declared before running, 2027-01-01 16:10 UTC; used data only; nothing new is read)

The owner has not chosen the filter yet (card of 2026-12-27). This prepares option 2 of §15.2, C4t at 4.5 Hz with a
per-station S lag, so that it waits on nothing else.

- **Data.** The same 550 confirm_ext events, picks and estimator as §15.1 (`diag/lag_s_45_shape.py`).
  - TOW2 S is excluded, as in the calibration file.
  - P keeps its confirmed network value, 0.125 s, which is the same at 2 and 4.5 Hz (§12.5, §15.1).
- **Per-station value.** The median of the S reading − pick values at that station, with a bootstrap 95 % CI over
  events (2000 resamples, seed 20270101) and its n. The fixed value is that median rounded to 0.01 s.
- **Flag, written now.** A station is "not fixable" if n < 30, or its CI is wider than 0.30 s, or its median is
  beyond ±1.0 s (outside the arm D search). Flagged stations are listed; what to do with them (leave their S out of
  the operator, or use the network value) goes to the owner with the 4.5 Hz choice.
- **Confirmation on new events (draft; it runs only if the owner chooses 4.5 Hz).**
  - 150 of the 409 unread gcal-half events, seed declared then.
  - A station passes if |new median − fixed| ≤ 0.05 s and its new 95 % CI lies inside fixed ± 0.10 s.
  - The table passes if every non-flagged station passes, with one failure allowed for 10 or more stations. It also
    needs the controls of §12.2: an onset shift of −0.05 s raises each station's lag by 0.05 ± 0.02 s, and a table
    offset by 0.25 s fails.
  - Its power is computed before running by subsampling 150 of the 550, and it is optimistic (§12.3 note).
- This section fixes nothing for P1 by itself.

### 17.13 Review fixes to §17.11, and the §17.12 result (2027-01-01)

- **Fix 1: the unconfirmed lag is refused.**
  - `p1_cal.py` now writes `lag_confirmed: false` next to any `lag_s` at fc ≠ 2 Hz. `arm_d.load_gcal` refuses a
    file whose `lag_s` is not confirmed.
  - New test `test_unconfirmed_lag_is_refused`: the flagged file is refused; the same file with `lag_confirmed: true`
    or with no flag loads; the regenerated V4x45i file is refused. It passes.
  - `V4x45i.cal.json` was regenerated by the code with the same command (attempt 28 rerun, same result). New sha256
    5d905136…b86331.
- **Fix 2: why the split halves of attempts 27 and 28 look identical.**
  - Both outputs are committed (`diag/s45/V4x45*`). The half fits agree to about 1e-5: +129.697 % vs +129.697 %, with
    CIs equal to 4 decimals.
  - The half fits are already within ~1e-5 of their limit at 200 iterations. The "converged" flag asks for a change
    < 1e-8 between iterations n and n + 1 on the full 550-event fit, and only that fit needed more iterations.
- **§17.12 result (used data).** Per-station S lag at 4.5 Hz, s, [95 % CI], n:

  | Station | S lag [95 % CI] | n |
  |:--|:--|:--|
  | CCC | 0.207 [0.175, 0.243] | 145 |
  | CLC | 0.072 [0.056, 0.085] | 222 |
  | JRC2 | 0.348 [0.290, 0.385] | 309 |
  | LRL | 0.592 [0.467, 0.682] | 147 |
  | MPM | 0.178 [0.166, 0.191] | 274 |
  | SLA | 1.257 [1.162, 1.325] | 97 |
  | SRT | 0.110 [0.089, 0.122] | 160 |
  | WBM | 0.265 [0.225, 0.295] | 231 |
  | WCS2 | 0.170 [0.130, 0.263] | 287 |
  | WRC2 | 0.372 [0.348, 0.408] | 390 |

  - Flagged by the written rule: **SLA**, whose median is beyond ±1.0 s.
  - **Power of the draft confirmation rule at n 150** (subsampled, optimistic): table **0.00**. Per station it ranges
    from 0.001 (LRL) to 1.00 (CLC); only CLC, MPM, SRT and WRC2 reach ≥ 0.89.
  - So, as the §12.3/§15.1 practice requires, **this rule is not run**: it cannot pass.
- **What that leaves for 4.5 Hz (for the owner, with the filter card; no change made).**
  - (a) Confirm only the stations with power ≥ 0.8 and leave the S of the others out of the 4.5 Hz operator.
  - (b) A rule on energy, option 3 of §15.2: the table must keep ≥ 90 % of the energy that each station's own new
    median would keep. This is a different criterion (rule 14).
  - (c) Use all 409 unread events instead of 150, with its power computed first.
  - (d) Stay at 2 Hz, where the lags are confirmed.
  - Widening the ±0.05 s tolerance is not offered: a lag error of ±0.06 s costs 54-60 % of the score (§13.x sensitivity).

### 17.14 Are the large S lags at SLA and LRL wrong picks? (review of 2027-01-01; used data, descriptive)

Script: `diag/slow_s_lag_check.py`, with its output and JSON. It uses the same 550 events and estimator as §17.12.
The SCEDC StationXML files are not kept in the repo (38 MB). Their URL, sha256 and the fields used are in `diag/stationxml_extract.json`; `diag/tow2_srt_check.py` fetches and checks them.

- **The picks are not wrong in the TOW2 sense (measured).**
  - The PhaseNet S pick sits within 0.06 s (SLA) and 0.15 s (LRL) of the analyst S, median.
  - The analyst S-P over the 1-D prediction is 1.056 at SLA and 1.067 at LRL (§9). TOW2's was 0.43.
  - So the S picks sit where the 1-D model puts them, not early.
- **The lag is station-wide, not S-only (measured).** The P lag at 4.5 Hz is also large at these stations: 0.745 s
  at SLA and 0.535 s at LRL, against 0.06-0.19 s at the other stations.
  - At SLA the S lag is 1.33 s at 2 Hz too.
  - The broadband horizontal maximum comes 0.96 s after the analyst S at SLA (§9).
- **Same instrument as stations with small lags (measured).** SLA, LRL and CLC are the same broadband HH velocity
  sensor, sensitivity ~6.2e8, 5-pole response with a long-period corner, standard orientation. CLC's lag is 0.07 s.
- **Reading (hypothesis):** emergent arrivals at these two sites, from site or path scattering. *Corrected after
  review (2027-01-01):* the first version cited SLA's growth of lag with distance (Spearman 0.50) as support. It is
  not support: the correlation is higher at WRC2 (0.66), TOW2 (0.79) and WCS2 (0.45), which have small lags, so it is
  a network-wide path effect and says nothing about SLA's site.
  - Closing test: compare the width of the energy envelope at SLA/LRL with CLC/MPM at matched distance, on the
    same events. Not run: it does not change any decision below.
- **Effect on §17.13:**
  - The lags are real, so removing wrong picks would not raise the power. Power is still 0.00 for the table.
  - The four paths stand.
  - New point for path (a) and any 4.5 Hz table: **P** would also need per-station values at 4.5 Hz. The confirmed
    network P of 0.125 s misses SLA and LRL by 0.4-0.6 s.

### 17.15 P1 risk at 2 Hz: per-station lags against the registered network lags (review of 2027-01-01; used data; arm D and the registered lag unchanged)

Script: `diag/lag_2hz_station.py`, with its output and JSON. It uses the same 550 events and estimator as the
confirmed lag, reads at 2 Hz and excludes TOW2 S.

- **Measured.** 12 of 21 station-phases are outside ±0.05 s of the registered lag (P 0.125 / S 0.19):
  - P: CCC, CLC, JRC2, SLA, SRT, TOW2;
  - S: CCC, CLC, JRC2, SLA, SRT, WCS2.
  - The largest are SLA (P +1.50, S +1.33 s) and JRC2 (S +0.69 s).
- **Signal lost (proxy, measured).** The proxy is the 2 Hz amplitude at the reading time as a share of the amplitude
  at each event's own peak, median over events and n-weighted. It is not arm D's whitened score.
  - P: 0.83 reading at the registered lag, 0.80 at each station's own median.
  - S: 0.68 at the registered lag, 0.69 at each station's own median.
  - Even at SLA S: 0.65 registered vs 0.63 own.
  - *Corrected after review (2027-01-01):* the first version concluded that "a per-station table would not recover
    signal". That does not follow. This proxy barely moves with a 1.1 s offset (SLA S: 0.65 vs 0.63), while arm D
    loses 54-60 % of its score at ±0.06 s, so the proxy is blind to what drives arm D.
  - The median is also a poor estimator of the best reading time where the distribution is wide (JRC2 P: 0.81 →
    0.39).
  - The question is settled with arm D's own score (§17.16).
- **Power** of a per-station table confirmation at n 150 (subsampled, optimistic): **0.00**. JRC2 P and SLA P have
  power 0.00.
- **Reading for P1.**
  - Recorded as a P1 risk (measured): 12 of 21 station-phases are off the registered network lag by more than 0.05 s,
    up to 1.5 s at SLA.
  - Its effect on arm D is measured in §17.16 before P1.


### 17.16 Closing test: arm D's own score with the network lag vs per-station lags (declared before running, 2027-01-01; used data; arm D and the registered lag unchanged)

- **Data.** The 550 confirm_ext Ridgecrest events (used), with their PhaseNet picks as in §17.15.
  - Split into halves by `sha256(id|lag16-split)`, first 8 bytes LE / 2^64 < 0.5.
  - Lags are estimated on one half and scored on the other, in both directions (rule 16).
- **Arm D.**
  - The frozen P1 configuration: `ArmDConfig()` defaults, C4t operator, calibration file V4x (sha256 13c43949…), at
    2 Hz.
  - Each event is read with one core window [origin − 5 s, origin + 1 s), using the real waveforms and the PhaseNet
    probabilities.
  - The lag enters only through the (ns, 2) per-station lag array, which this diagnostic overrides. Arm D's code is
    not changed.
- **Score of an event.** The largest gate score among atoms within 0.5 s and 6 km of the catalogue origin; 0 if none.
- **Readings (all reported, rule 28).**
  - N: the network lags (P 0.125, S 0.19).
  - T-med: per-station median from the other half.
  - T-mode: per-station mode from the other half (Gaussian kernel, bandwidth 0.03 s, on a 0.01 s grid).
  - Station-phases with fewer than 20 values in the estimating half keep N.
  - Station-phases that are excluded (TOW2 S) are unchanged.
- **Statistic.**
  - Per event: log(score_T / score_N), taken over events where score_N > 0, with the events that become 0 or leave 0
    counted separately.
  - Reported: the median ratio with a bootstrap 95 % CI (2000 resamples, seed 20270105), pooled over both directions.
  - Also reported: the hit share, and the ratio on events where SLA, JRC2 or CCC carries a pick.
- **Reading rule (descriptive, written now).**
  - "A per-station table recovers arm D score" if, for at least one estimator, the pooled median ratio is > 1 with the
    CI's lower bound > 1.05, **and** the hit share does not fall.
  - "No recovery" if every estimator's CI contains 1 or lies below it.
  - Either way it goes to the owner as a measured P1 risk. Any change is an amendment he decides (rules 14 and 20).
- **Controls (rule 40), on the scoring half, before the result counts.**
  - Positive: every station's waveform is delayed by 0.30 s, with the picks unchanged, so reading at N is 0.30 s
    early. N + 0.30 s must beat N (ratio CI lower > 1).
  - Negative: the T-med offsets shuffled across stations (seed 20270106). The shuffled table must not beat N (CI
    upper ≤ 1.05).
- **Cost first.** 6 events, timed, before the full run. The run is stopped and reported if the full run would take
  more than 3 h of CPU.
- The PR will be merged with squash: the StationXML files are in the branch's history (§17.14).
- **Cost (measured 2027-01-01, then stopped as the rule says).**
  - Picker probabilities for the 550 events take 114 s.
  - Arm D takes **~196 s per event** for the 6 readings, with 4 cores in the cloud. The full run would be about 30 h,
    over the 3 h limit, so it was stopped after 3 events. Their output is kept in `diag/armd_lag_table_out.txt`, and
    they are **not** a result.
  - The 6-event dry run used too few events for any table (every station-phase had < 20 values, so T = N). It showed
    only that the pipeline works and that the positive control separates: ratio ×9.2 [3.3, 18.3].
- **Reduced design, proposed for review before any rerun.** It is written after seeing 3 events, which is declared.
  - The full 550 still estimate the tables, split by halves as above.
  - 120 scored events are drawn from the 550 with seed 20270107, balanced 60 per half. They are read with N, T-med and
    T-mode, at ~100 s per event.
  - Controls run on the first 30 of those 120.
  - 4 parallel processes, about 1.2 h in total.
  - The reading rule and controls are unchanged.
- **Reduced design approved by review (2027-01-01 17:24 UTC), with its three conditions, written before running.**
  - The 3 events read in the stopped run are excluded from the 120.
  - **Stage A.** On the 30 control events only: N, the two negatives and the positive. Nothing else is read.
    - σ = sd of log(neg_shuffled / N).
    - se of the median at n 120 = 1.2533 σ / √120.
    - MDE80 = exp(2.80 se).
    - Power for a true ×1.05 to give a CI lower bound > 1.
    - These are committed **before** stage B is read. If that power is < 0.8, the "no recovery" outcome is renamed
      **"inconclusive"**.
  - **Negatives.**
    - The shuffled-offsets negative passes almost by construction: moving each station's offset to another station
      can only misalign the reading.
    - A second negative is added, "neg_perm": the table estimated on lag values whose station labels are permuted
      within phase (seed 20270108). It carries no station information and must give a median ratio within
      [1/1.05, 1.05].
  - **Stage B.** T-med and T-mode on all 120, plus N on the 90 non-control events. Reader:
    `diag/armd_lag_table_read.py`.
  - Partial results go to `diag/armd_lag_table_parts.jsonl`, committed as the run goes.
- **Finding while running stage A (2027-01-01 ~18:00 UTC): arm D crashes on a record with an all-zero station.**
  - 11 of the first 13 control events had a station with no data in the window, most often CLC. The Tyler noise
    covariance of that station is undefined, and `m0.whiten` raises "Eigenvalues did not converge".
  - The same happens serially, so it is not a parallelism artefact. The first parallel attempt was stopped; its
    parts are kept out of the reading (`/tmp`, not scored).
  - For this diagnostic only, a dead station gets seeded white noise at the live stations' median level: no picks,
    no signal, and the same data for every reading. Each event records which stations were dead.
  - **This is a P1 risk reported to the coordinator.** P1 records with a missing station would crash arm D. The fix
    is not made here: arm D is frozen.

### 17.17 DRAFT guard for dead stations in arm D (branch p1/brazo-d-estacion-muerta; not adopted; needs the owner's amendment)

- **Problem (measured, §17.16).** Arm D raises on a record with an all-zero station. The noise covariance of that
  station is undefined, and `m0.whiten` fails with "Eigenvalues did not converge". It happened on 11 of 13 real
  Ridgecrest control events.
- **Rule, written before any use.** It lives in `ArmDConfig.dead_guard`, off by default.
  - A sample is dead if any of its components is dead there (100 Hz). A component is dead on non-finite samples and
    on runs of ≥ 0.2 s of exact zeros (`DEAD_RUN_S`). Isolated zero counts stay live. *Revised after review
    (2027-01-01):* the first draft needed all three components dead, so a station with one dead component counted as
    live and its covariance was singular.
  - A station whose live fraction over the record is < 0.5 (`LIVE_MIN`) is **dropped** for the whole record. So is a
    station left with < 10 noise samples. Dropping means its whitening matrix is set to 0, which zeroes its data and
    its operator rows, and its picker evidence is set to 0. It is masked, not filled.
  - A kept station with holes: its dead samples are set to the mean of its live samples before the front end, so the
    hole makes no step. Its whitened data are set to 0 within 2 s of a dead sample (`GAP_PAD_S`; raised from 0.5 s after review, because the 0.5-6 Hz filtfilt transient after a step lasts ~2 s), and those samples
    are left out of its noise-covariance fit. *Revised after review:* the first draft left the zero-filled hole in
    `Y`, where its edges could make false energy.
  - If every station is dropped, arm D returns no detection, without computing anything.
  - With no dead sample the guard is not entered: the frozen code path runs unchanged.
  - `meta["dead_guard"]` lists the dropped stations and the live fractions. The key is absent when the guard is not
    used.
- **Tests** (`tests/test_p1_arm_d_deadguard.py`), all 7 pass:
  - Frozen path: with no dead sample, guard on and off give identical detections. The default meta is unchanged.
    With a dead station and the guard off, arm D still raises.
  - Positive: one station all zeros, guard on: 3/3 sources hit, and the station is dropped.
  - Partial: a 10 s hole (kept) plus a station live on 40 % (dropped): 3/3.
  - Negative: noise only, no picks, one dead station: no detection.
  - Review additions:
    - Negative: a kept station with a DC offset, slow drift and a 10 s hole gives no detection.
    - One dead component: the station is dropped, scores are finite, and 3/3 are still hit.
    - Every station dead: no detection.
- **Equivalence with the frozen arm D** (item 1): `diag/armd_default_equivalence.py`, comparing the old src with this
  branch's src. Result in §17.17.1.
- **Affected P1 records** (item 3): `diag/p1_dead_station_count.py`. It is read-only, scores nothing, and counts
  dropped / gaps / clean per set, and separately records marked by zero runs and by non-finite values (review). It runs on the laptop, where the frozen sets are; the cloud dry run on fake records
  is correct.
- **Comparators** (item 4, rule 26).
  - PyOcto and GaMMA read only picks. A dead station gives PhaseNet zeros, so there are no picks and the station just
    contributes nothing. It stays in their station tables, which is harmless.
  - The guard's "drop" gives arm D the same treatment: no information from that station.
  - Difference left: a hole's edges can make PhaseNet picks for the comparators (hypothesis; the laptop count can
    check how many records have kept holes). In arm D, a hole is zeros.
- **Owner's choices** (draft amendment `/mnt/project-files/gcal/enmienda-estacion-muerta-borrador.md`): adopt the
  guard as written, change the 0.5 threshold, or exclude affected records from P1. The last one changes n and the
  comparators' sample.

#### 17.17.1 Equivalence with the frozen arm D (measured)

`diag/armd_default_equivalence.py <p1/operador-senal src> <this branch src>`: identical, at 2cd1ea0 and again at 77c9fde. Both give 12 detections
with the same times, positions and scores on the known-truth record (`diag/armd_default_equivalence.json`).

#### 17.17.2 Checksum mismatch on the laptop (2027-01-01 22:50 UTC; rule 29)

- **What happened.** The laptop count failed on its first record: `OSError: checksum mismatch: noise_02100.0.npz`.
  - `SetReader` defaults to `verify="sha256"`, exact bytes against the set manifest.
  - The laptop copies were rebuilt on 2026-10-31. The cloud copies in the same root
    (`/mnt/user-data/uploads/work/synth/`) also fail: 0 of 21 Ridgecrest files match the manifest's sha256.
  - Every .npz matches the manifest's fingerprint (per-station energy, rtol 1e-6) on the laptop. So the byte layout
    differs while the values agree, which is what the fingerprint mode exists for.
- **Who is affected.**
  - The comparators' tuning manifests (HARPA a6 included) were written with `verify="fingerprint"` (`tune_cli.py`).
  - Arm D takes its reader from the caller (`run_tuning_record(rec, manifest_dir, reader, ...)`). Its root is
    `TTMT_WORK_ROOT/synth/<set_id>`.
  - No P1 runner exists yet. A P1 runner that builds `SetReader(set_id, "tune")` with the default would crash in the
    same way.
  - Proposal, for review and the owner: the P1 runner uses `verify="fingerprint"`, the same as the comparators, so
    both arms read identical data. It also checks the truth files' content, below.
- **Gap: truth files are not verified in fingerprint mode.** `_check` is called without an array for
  `truth_*.json`, so nothing is compared. The truths are what P1 is scored against.
  - `diag/synth_tune_digest.py` (read-only) gives a content digest per tuning file: float32 values for .npz, and
    canonical JSON with %.9g floats for truths.
  - The cloud's values are in `diag/synth_tune_digest_cloud.json`: Ridgecrest 11 .npz and 10 truths, Hi-net 10
    truths; the Hi-net .npz are not in the cloud.
  - The laptop runs the same script. Equal content digests show that the two machines hold the same truths and
    Ridgecrest arrays.
  - It does not show that they equal the original build's truths. No content reference exists for those: the
    manifest has only their byte sha, which neither machine matches. Hypothesis: the truths come from the same build
    call as the .npz, whose fingerprints match (`sets.py:153`), so they are the same. This is not tested.
- The count script now reads with `verify="fingerprint"`, as the comparators do.

#### 17.17.3 Count on the P1 tuning records (laptop, at 6ec570a, read with fingerprint; measured)

- All **50** P1 tuning records are clean: 30 from Ridgecrest and 20 from Hi-net.
  - No station is dropped, none keeps a gap, no zero run and no non-finite value.
  - The live fraction is 1.0 everywhere.
  - Output: `diag/p1_dead_station_count.json`. The script now writes there; the laptop run wrote to the repository
    root and the file was moved.
- **Scope (review).** The tuning records are semi-synthetic. They are built on noise blocks that already passed the
  gap eligibility, so they come out clean almost by construction. The count shows that P1 never enters the guard;
  it says nothing about real continuous data.
- **Reading.** The dead-station crash does not touch any P1 record. Under the plan's criterion (§8.1) it is recorded
  as a **limitation**, and no amendment is needed before P1.
- **Why the guard is still worth adopting later** (recommendation for the owner; not needed for P1):
  - Real continuous data have dead stations. 11 of the first 13 real Ridgecrest control events had one (§17.16).
  - Any confirmatory run of arm D on real data after P1, and the reserved windows above all, would crash without it.
  - Timing: its own amendment, left as a draft, to be taken to the owner after P1. It must be adopted before the first
    real-data run of arm D, and always before the reserved windows.
  - P1's number is untouched either way: with no dead sample the guard is not entered, which is verified identical.

#### 17.17.4 Truth files: does the original build reproduce? (review of 6ec570a, point 1; measured, cloud)

- **Test.** One realisation (`ss_ridgecrest_2019_egf_v1_02100.0_000`) rebuilt from its ATLAS-0 seed with the generator
  checked out at **e79c024**, the commit that wrote the EGF manifests (2026-10-30). Three copies are compared: the
  rebuild, the stored cloud copy, and the manifest's sha256. Script `diag/truth_rebuild_one.py`; output
  `diag/truth_rebuild_one_out.txt`. Cloud environment: Python 3.13, numpy 2.5.3, scipy-openblas.
- **Result.** No two of the three agree byte for byte: rebuild `22ea3fca…`, cloud copy `871224e5…`, manifest `821e2a2c…`.
  - **Bit-identical** between the rebuild and the copy: every field used for scoring and matching, namely `id`, `t`,
    `xyz`, `mag`, `arr_t`, `arr_t_obs`, `target`, `pair`, `t0`, `t1` and `kmec`.
  - **Different only in the last bits:** `snr` (104 of 220 values, largest relative difference 5e-15) and meta values
    computed with linear algebra: `g` (1.9e-12), `kmec_empirical` (6.4e-14), `max_cc`, `scale`, `log10_scale` and
    `pair_dist_km` (≤ 5e-15).
- **Reading (measured for this realisation; the same cause for the rest is a hypothesis).**
  - The same code and seed give the same truth up to floating-point rounding. `json.dumps` writes floats with repr,
    so a last-bit difference from another BLAS or numpy changes the bytes.
  - The manifest sha therefore pins the original machine's rounding, which cannot be reproduced here or on the
    laptop. No copy "deviated" in content: the byte sha is the wrong check for these files.
  - Scoring is unaffected, because the fields it reads are identical. An SNR band could change only for a value
    within about 1e-14 of a band edge.
  - Closing test for all files: the new digest (below), cloud against laptop, must show the exact fields identical
    and the float fields within 1e-9.
- **Digest fixed (review point 2).** `diag/synth_tune_digest.py` now:
  - covers every array of each npz;
  - for the truth, hashes the exact fields and gives per-field sums for `snr` and for every numeric leaf of `meta`.
  `diag/synth_tune_digest_compare.py A B` reports, per field, how many files match exactly and the largest relative
  difference. Self-compare control: all fields exact. Perturbation control: a 1e-13 change is reported, and a
  changed `t` is reported as "hard".
  - Cloud copy: `diag/synth_tune_digest_cloud.json`. The cloud has the Hi-net truths but not its npz (11 files missing).
- **Proposal for SetReader (review point 3; own PR, not adopted).** A content check in two parts:
  - exact fields compared by hash;
  - float fields (npz arrays, `snr`, numeric meta) compared by their sums with rtol 1e-9.
  It would live next to the current `fingerprint`, with its test. The P1 runner would use it (amendment text for
  the owner).

#### 17.17.5 Laptop against cloud, by content (measured)

- Laptop digest `diag/synth_tune_digest_laptop.json` (dec9772) against the cloud one, with
  `diag/synth_tune_digest_compare.py`. **All 68 fields are exact** in every file both sides hold: 11 Ridgecrest npz
  files (every array's values hash equal) and 20 truth files (the exact fields, `snr` and every meta leaf).
- The 20 truth files are **byte-identical** between laptop and cloud. Neither matches the manifest sha, as found in
  §17.17.4.
- The Hi-net npz files exist only on the laptop (11), so they were not compared. Their fingerprints matched the manifest
  (laptop diagnostic, 2027-01-01).
- The 10 Ridgecrest tune truths were rebuilt from their seeds with the generator at e79c024, and all match the stored
  copy. Integer fields are exact, scoring floats agree within rtol 1e-12 and the rest within rtol 1e-9.
  Script: `diag/truth_rebuild_all.py`, output `diag/truth_rebuild_all_out.txt`.
- **Reading.** The laptop and the cloud hold the same content. Every method reads the same truth, so the checksum
  failure is one of byte layout and rounding at the original build, not of content. The Hi-net truth rebuild needs
  the Hi-net raw data, which is on the laptop only; it is optional, given the byte identity above.
- **Datum from the EQNet2 thread (2027-01-01; their measurement, not rerun here).** A cloud rebuild of both tuning
  partitions with `tools/build_semisynth.py` at 0d49579 (Linux, Python 3.12, numpy 2.5.2) gives every `noise_*.npz`
  byte-identical to the manifest sha. Only the realisation files differ: 102 at Ridgecrest and 64 at Hi-net, and all
  of them pass the fingerprint at 1e-6.
  - Hypothesis: the laptop's noise-file mismatch comes from how Windows writes the npz (zip metadata), not from the
    build. It would be closed by rebuilding only that file on the laptop and comparing bytes.
  - It does not change the reading above: the content agrees.
