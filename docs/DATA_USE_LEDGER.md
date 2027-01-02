# Data-use ledger and attempt log (rule 28; calendar task T-4)

Started 20 November 2026 from the experiment cards, the data cards and the error log; each line cites its source.
Every new read of a held-out or evaluation set, and every new configuration tried, adds a line here in the same PR
as the run. Reads of the reserved confirmatory windows are logged by code (`ttmt.registry`, `unseal_log.jsonl`) and
are not repeated here; none has happened.

## 1. Held-out and evaluation sets: every read so far

| Dataset, set | Read by | Purpose | Status after | Source |
|:--|:--|:--|:--|:--|
| Ridgecrest 2019 hour, R0 EVAL (origins [900, 3560] s, 45 targets) | R0 (registered run) | registered evaluation, read once | spent | `data/cards/ridgecrest_2019.md`; Thesis §6.4 |
| same | C18j (post hoc, after R1) | out-of-sample check of the C18j gate candidate: 2 and 5 of 45 | spent; declared post hoc | error log E59; Thesis §6.5 |
| same | M5-ACAP, gate G-M5b (8 Nov 2026) | held-out test of ACAP: fails, AUC 0.616-0.721 | spent ("any new c would have no held-out data left") | `M5-ACAP/card.md` |
| Ridgecrest 2019 hour, CAL (origins [0, 900) s) | R0 development; C18a-C18j; WHITEN-REVIEW (20 Nov 2026) | development | development data (any use exploratory) | data card; `WHITEN-REVIEW/card.md` |
| Hi-net 2012 swarm, evaluation (origins >= 840 s) | R1 (registered run) | registered evaluation, read once | spent | `data/cards/hinet_swarm_2012.md` |
| same | M1A-ONSET step 2 (8 Nov 2026) | confirmation of G-M1a on held-out events, read blocks only: passes (0.92, n 61) | spent for timing readers | `M1A-ONSET/card.md` |
| same, 40 s past the development end | an R1 development run | accidental read | recorded as error E56 | error log E56 |
| Hi-net 2012 swarm, development | R1 development; R1 post hoc timing; M1A-ONSET step 1 | development | development data | data card |
| Alto Tiberina 2010, day 100723 and the 2M days | C16, Task 2M, G-M5a (ACAP, both 2M seeds) | noise for injection; ACAP choices | used for M5 choices (not for S_mix) | `M5-EVALUE/card.md` (lines 68-69) |
| Alto Tiberina 2010, M5 confirmation day (gate G-M5c-2) | nobody | held-out day for G-M5c | **unused** (M5 closed before it) | `M5-EVALUE/card.md` |
| SCSN analyst picks of the Ridgecrest 2019 sequence (card: 2019-07-09 to 07-15; it calls them "days 190-203", to be reconciled by the M2 owner) | M2-GP | G-M2 (fails) | spent for M2 choices | `M2-GP/card.md` |
| Ridgecrest 2019, 19:00-20:00 as truth | R0 | — | spent as truth (CR-23): may serve as noise, not as truth for a gate | `ATLAS-0/card.md` |
| M6-CAL set A (seed 20261115) | M6-CAL step 4 | calibration of route A | used for calibration | `M6-CAL/card.md` |
| M6-CAL set B (seed 20261116) | M6-CAL step 5 (and a 4-scene smoke run) | one confirmation of route B: AUC 0.980 | **spent** | `M6-CAL/card.md` |
| tune partition b60d99b3d0bbbbfa (semisynthetic EGF sets `ss_ridgecrest_2019_egf_v1`, `ss_hinet_2012_egf_v1`; 50 records, n_T 223, n_C 305) | comparator tuning (ledgers a1-a6), STAGE-LOSS, STAGE-LOSS-B1, T420-CEILING, N1-STACK, N2-REPICK, FE-FIX | tuning and diagnosis only | tuning data: any number read on it is optimistic for every method alike; never a confirmatory number | `COMPARATORS/README.md`; each card |
| Ridgecrest 2019, isolated events of 2019-07-25 to 08-08 (D-3; 2,491 events with SNR_med >= 8, `data/cards/ridgecrest_2019_isolated_d3.md`) | V3-GEN-REALISM (25 Dec 2026) | generator realism V-3 (all events, one run with seed 20261225; controls on the same events) | development data, used once for V-3; a repeat after a generator fix uses new noise windows and a new seed and says the events are the same | `V3-GEN-REALISM/card.md` |
| same D-3 Ridgecrest isolated events, split declared 26 Dec 2026 before GCAL reads any waveform: `split` column of `data/manifests/d3_ridgecrest_2019/isolated_events.tsv`, rule little-endian first 8 bytes of sha256(f"{scsn_id}|d3-split-v1") / 2^64 < 0.5 -> gcal (1,266), else v3 (1,225) | GCAL (#93): 150 events of the gcal half, seed 20261229, among those with >= 6 picks and snr_med >= 5 | measure only (third confirmation of the operator; nothing chosen with it) | the gcal half was already read by V-3 run 1 for the generator test (no operator choice made with it); V-3 keeps using both halves for the generator only; GCAL never reads the v3 half | this line; signal-model thread |
| Ridgecrest 2019, isolated events of 2019-08-08 to 08-22 (D-3 extension; 1,811 with SNR_med >= 8, `data/cards/ridgecrest_2019_isolated_d3_ext.md`) | V4-GEN-FIX (26 Dec 2026) | validation of the fixed generator: 580 events with a donor, one run, seed 20261228 | development data, used once; donors (read only) = v3 half of D-3 with SNR_med >= 32 (212 donors used); noise windows from the new period | `V4-GEN-FIX/card.md` |
| Ridgecrest 2019, 2019-08-22 to 09-04 (14 UTC days; 1,868 isolated with SNR_med >= 8; manifests `data/manifests/d3_ridgecrest_2019_confirm/`, isolated.json sha256 80fc0514...) | V4-GEN-FIX confirmation, corrected criterion (owner 2026-12-26 11:18 UTC) | 1,114 events with a donor, one run (picks relaunched once after a crash, identical code and seed), seed 20261231: Pasa | development data, used once; no extension needed; donors (read only) = v3 half of D-3 | `V4-GEN-FIX/card.md`, `result.md` |
| Ridgecrest 2019, 2019-09-05 to 09-18 (14 UTC days; 1,105 isolated with SNR_med >= 8; manifests `data/manifests/d3_ridgecrest_2019_v6/`, isolated.json sha256 e032c9bc...) | V6-GEN-CONFIRM (owner 2026-12-27 03:32 UTC, rule A 03:34 UTC) | one run, all stations, record SNR, seed 20261233 (+ the 1-D bias run on the first 600 events) | development data, used once for V6 |
| Ridgecrest 2019, 2019-09-19 to 10-02 (14 UTC days) | set aside 1 Jan 2027 for the single confirmation of the winning V5 coverage variant in the V6 frame: D+ (`V5-COVERAGE/card.md`, rule committed before any download; runs only on the owner's yes) | one run, seed 20261234, + 1-D bias run on 600 events: Pasa (2 Jan 2027) | development data, used once for the D+ confirmation | `V5-COVERAGE/card.md` |
| Hi-net isolated events for D-3 (2012-09-03 to 09-17 JST, extension to 10-01 declared; not fetched yet) | V-3 (generator) and GCAL (#93) third confirmation | same split as Ridgecrest, declared 26 Dec 2026 before any Hi-net byte is read: `split()` of `tools/data/hinet_isolated_fetch.py` on the JMA event id (first 8 bytes of sha256(f"{id}|d3-split-v1"), little-endian, / 2^64 < 0.5 -> gcal); GCAL measures up to 150 events of the gcal half (seed 20261229, >= 6 picks, snr_med >= 5) | not read; laptop only, owner's NIED account | this line |
| Hi-net isolated events, extension 2012-09-17 to 10-01 JST (not fetched) | split agreed 1 Jan 2027 between V6 (realism thread) and GCAL (signal-model thread), rule d3-split-v1 | v3 half: only the single V6 Hi-net run (path A, if the owner chooses it); gcal half: only GCAL, to confirm the Hi-net reading delays at 4.5 Hz (GCAL §17.13-17.14), when the owner picks that path | not read; laptop only, owner's NIED account | this line; `V6-GEN-CONFIRM/result.md` |
| Reserved confirmatory windows (PR #50; Kīlauea 2024 replaces Antelope Valley and Bodie; Magna 2020 spare) | nobody | — | sealed, never read | `data/reserved/reservation.json` |

Open items: (1) the pilot P1 reads the tune partition again; its card must say that P1 is a tuning-partition number.
(2) No independent Hi-net set exists for station terms (risk register).

## 2. Attempts per line of work (rule 28)

Counts as the cards state them. "Not stated" means the card does not give a count; the owning thread fills it in.

| Line | Variants or configurations tried | Outcome | Source |
|:--|:--|:--|:--|
| Comparators, PyOcto | 60 trials (a1), 60 with station terms (a6) | frozen `_a6`, objective 0.2814 | `COMPARATORS/README.md`, `ST-RETUNE/README.md` |
| Comparators, GaMMA | 60 registered (37 failed by E63, 23 valid), 3 (a3, stopped), 60 (a4), 60 with terms (a6) | frozen `_a6`, objective 0.2838 | same |
| Comparators, HARPA | 60 trials (a5) | ledger `harpa-a5/tuning_ledger_a5.csv` | ATLAS-0 amendment 5 |
| Comparators, EQNet2 | stage 1 scores; stage 2 not run | pending | CHANGELOG 2026-11-17 |
| C18 (Ridgecrest CAL) | about twenty configurations on the same 16 events | gate met in sample, fails out of sample | error log E53, E59 |
| M5 e-value | 3 (product, heavier tails, station average) + `--weighted` fit + `--local` | negative | `M5-EVALUE/card.md` |
| M5 ACAP | not stated (c values on 2M seeds; one held-out read) | negative | `M5-ACAP/card.md` |
| M2-GP | not stated | G-M2 fails (gate at the noise floor) | `M2-GP/card.md` |
| M6-CAL | steps 1-5; threshold grid of 5 values on set A; routes A and B | route B adopted and confirmed | `M6-CAL/card.md` |
| N1-STACK | 2 runs (uncapped, then the v2 statistic after a decision taken after seeing data) | negative (instrument not valid for N-1) | learning log 16 Nov; PR #63 |
| N2-REPICK | 1 | low zone, parked | PR #60 |
| FE-FIX | step 1, step 2, step 3 (bands: not stated here, see `fe-fix/card.md`) | weights fix only; band unchanged | PR #68 |
| V3-GEN-REALISM | 2 runs: run 1 (arms real, inj, pos, neg; interface fixed in the card before data, 2 declared card changes before any waveform); 1,752 events run, 739 without a free noise window | positive control fails (pick quantisation, audit); pick rate out; timing and f_an_w in; owner decides; run 2 = the one allowed repeat after the generator fix (seed 20261226, 1,754 events, 737 without noise): controls pass, pick rate out in P <= 5 only (1.83 x tol), zone Falla (`V3-GEN-REALISM/result.md`) | `V3-GEN-REALISM/card.md` |
| WHITEN-REVIEW | 1 (2 arms x 2 statistics, declared) | uncapped: defect does not explain the R0 failure (+0.011); registered capped: explains part (+0.079, to about chance); neither separates after the fix | this PR |
