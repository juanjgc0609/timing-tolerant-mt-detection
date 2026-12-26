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
