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
| Alto Tiberina 2010, 2M days 101231, 100210, 100211 (development) | M7-TIMESLIDE (26 Dec 2026) | timing read (B = 5, network 2800, 101231; output deleted, not analysed), then the time-slide null test of the card and its addendum 1 | development data (exploratory); the M5 confirmation day stays unused | `M7-TIMESLIDE/card.md` |
| SCSN analyst picks of the Ridgecrest 2019 sequence (card: 2019-07-09 to 07-15; it calls them "days 190-203", to be reconciled by the M2 owner) | M2-GP | G-M2 (fails) | spent for M2 choices | `M2-GP/card.md` |
| Ridgecrest 2019, 19:00-20:00 as truth | R0 | — | spent as truth (CR-23): may serve as noise, not as truth for a gate | `ATLAS-0/card.md` |
| M6-CAL set A (seed 20261115) | M6-CAL step 4 | calibration of route A | used for calibration | `M6-CAL/card.md` |
| M6-CAL set B (seed 20261116) | M6-CAL step 5 (and a 4-scene smoke run) | one confirmation of route B: AUC 0.980 | **spent** | `M6-CAL/card.md` |
| tune partition b60d99b3d0bbbbfa (semisynthetic EGF sets `ss_ridgecrest_2019_egf_v1`, `ss_hinet_2012_egf_v1`; 50 records, n_T 223, n_C 305) | comparator tuning (ledgers a1-a6), STAGE-LOSS, STAGE-LOSS-B1, T420-CEILING, N1-STACK, N2-REPICK, FE-FIX; RAY1D measure; GCAL (#93) diagnosis, `select`, `select2` and the pulse-frequency exploration §17 on its EGF sources and targets (these chose arm D's operator family and matched-filter frequency; V4x's parameters were fitted on other events) | tuning and diagnosis only | tuning data: any number read on it is optimistic for every method alike; never a confirmatory number | `COMPARATORS/README.md`; each card |
| Ridgecrest 2019, isolated events of 2019-07-25 to 08-08 (D-3; 2,491 events with SNR_med >= 8, `data/cards/ridgecrest_2019_isolated_d3.md`) | V3-GEN-REALISM (25 Dec 2026) | generator realism V-3 (all events, one run with seed 20261225; controls on the same events) | development data, used once for V-3; a repeat after a generator fix uses new noise windows and a new seed and says the events are the same | `V3-GEN-REALISM/card.md` |
| same D-3 Ridgecrest isolated events, split declared 26 Dec 2026 before GCAL reads any waveform: `split` column of `data/manifests/d3_ridgecrest_2019/isolated_events.tsv`, rule little-endian first 8 bytes of sha256(f"{scsn_id}|d3-split-v1") / 2^64 < 0.5 -> gcal (1,266), else v3 (1,225) | GCAL (#93): 150 events of the gcal half, seed 20261229, among those with >= 6 picks and snr_med >= 5 | measure only (third confirmation of the operator; nothing chosen with it) | the gcal half was already read by V-3 run 1 for the generator test (no operator choice made with it); V-3 keeps using both halves for the generator only; GCAL never reads the v3 half | this line; signal-model thread |
| same gcal half, spent 26 Dec 2026 | GCAL (#93) confirm_ext, owner-approved change (card §17.4): n 550, seed 20261229, C4t 4.5 Hz vs best 1-D ray 4 Hz | measure only; 550 events read (709 eligible left unread); a first attempt was cut during the download (URLError 104) before any margin was computed; §18.1 reuses the pre-origin noise of the same 550 events | none | card §18; signal-model thread |
| same 550 gcal-half events, 26 Dec 2026 | P1 calibration-file builder (`experiments/exploratory/GCAL/p1_cal.py`, p1_cal_card) | calibration of the arm-D operator for P1 (not a P1 target; no P1 record read) and the lag measure; split-half check inside them | none | p1_cal_card §6; signal-model thread |
| Ridgecrest 2019 hour R0, EGF-role events (`realdata.egf_library`, 12 events, 157 arrivals) | ARM-S-CAL real pulse mismatch (26 Dec 2026) | descriptive measure of pulse shape mismatch | tuning data (no read block, no reserved window) | `P1-ARM-S/cal_card.md` |
| D-3 Ridgecrest isolated events, v3 half (1,225; PR #94) | allocated 26 Dec 2026 to ARM-S-EGF, before any arm-S read | arm-S calibration (`cal`) and confirmation (`conf`), split by sha256(id|arm-s-v1) < 0.5 (592/633) | v3 half: V-3 generator use done (no rerun allowed); gcal half stays with GCAL | `P1-ARM-S/egf_card.md` |
| D-3 Ridgecrest metadata only (analyst picks and catalogue of both halves, no waveform) | DRIFT-0 (1 Jan 2027) | exploratory test of station-term drift between weeks (1 rule + 1 declared addendum for the positive control) | development data, nothing chosen with it | `experiments/exploratory/DRIFT-0/card.md` |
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
| Comparators, EQNet2 | stage 1 scores; signal check on the same tune blocks: first check, amendment 7, 7b attempts 1-4 (1 stopped by wiring, 2-3 controls failed, 4 group counterfactual passes both sets), frame check; stage 2 (60 trials) not run | signal check passes at attempt 4 (Ridgecrest 0.549 n 113, Hi-net 0.133 n 55); stage 2 pending | ATLAS-0 card, amendments 7/7b; CHANGELOG 2026-11-17, 2026-12-25/26 |
| C18 (Ridgecrest CAL) | about twenty configurations on the same 16 events | gate met in sample, fails out of sample | error log E53, E59 |
| M5 e-value | 3 (product, heavier tails, station average) + `--weighted` fit + `--local` | negative | `M5-EVALUE/card.md` |
| M5 ACAP | not stated (c values on 2M seeds; one held-out read) | negative | `M5-ACAP/card.md` |
| M2-GP | not stated | G-M2 fails (gate at the noise floor) | `M2-GP/card.md` |
| M6-CAL | steps 1-5; threshold grid of 5 values on set A; routes A and B | route B adopted and confirmed | `M6-CAL/card.md` |
| N1-STACK | 2 runs (uncapped, then the v2 statistic after a decision taken after seeing data) | negative (instrument not valid for N-1) | learning log 16 Nov; PR #63 |
| N2-REPICK | 1 | low zone, parked | PR #60 |
| FE-FIX | step 1, step 2, step 3 (bands: not stated here, see `fe-fix/card.md`) | weights fix only; band unchanged | PR #68 |
| V3-GEN-REALISM | 1 run (arms real, inj, pos, neg; interface fixed in the card before data, 2 declared card changes before any waveform); 1,752 events run, 739 without a free noise window | positive control fails (pick quantisation, audit); pick rate out; timing and f_an_w in; owner decides (`V3-GEN-REALISM/result.md`) | `V3-GEN-REALISM/card.md` |
| WHITEN-REVIEW | 1 (2 arms x 2 statistics, declared) | uncapped: defect does not explain the R0 failure (+0.011); registered capped: explains part (+0.079, to about chance); neither separates after the fix | this PR |
| GCAL-LAG-CONFIRM | 1 run (150 unused gcal-half D-3 Ridgecrest events, seed 20261230; wiring/waveform/negative controls; also descriptive reuses of the 550 confirm_ext events: §10 drop TOW2/SRT S, §11 lag vs PhaseNet, §12.3 power) | passes: P 0.119 s [0.115, 0.140], S 0.211 s [0.168, 0.233] vs fixed 0.125 / 0.19 | `experiments/exploratory/GCAL/p1_cal_card.md` §10-12 |
| GCAL-CALFILE-CONFIRM | 1 run (150 unused gcal-half D-3 Ridgecrest events, seed 20261232; files V4x, V2i, V5 with Holm; owner card 2026-12-26 18:02 Bogotá) | all three pass: V4x +55.5 % [+29.4, +100.3], V2i +66.9 % [+30.2, +106.3], V5 +70.8 % [+30.9, +111.6]; V4x chosen by the pre-declared order | `experiments/exploratory/GCAL/p1_cal_card.md` §17.10 |
| GCAL-HINET-CONFIRM | 1 run on the laptop at 8ceede9 (80 of 80 eligible gcal-half D-3 Hi-net 2012 isolated events, isolated.json 67f81c8e…; 66 usable): C4t 2 Hz and 4.5 Hz vs best 1-D ray 3 Hz, fallback §19.9; noise references (b) and (c) descriptive | T1 2 Hz near (+15.6 % [+1.8, +42.2]); T2 4.5 Hz passes (+37.5 % [+21.5, +69.7]); loud-mask sensitivity changes both zones | `experiments/exploratory/GCAL/card.md` §19.12 |
| M7-TIMESLIDE | 1 declared configuration (independent per-station slides, B = 199) + controls C1-C3 and diagnostic D1 (addendum 1); M5 CR-33 control of PR #49 declared, never run | 101231 holds by the card rule (0.042 at 0.05, n 4,038); D1 and 3141 hold; 1e-3 tail unbounded; run once (27 Dec 2026) | `M7-TIMESLIDE/card.md` |
| M6-SPLIT line (S-wave splitting as a constraint in the M6 joint fit; simulation only, new seeds each) | 5 recorded attempts: M6-SPLIT (window-only), M6-SPLIT2 (shared with 10 isolated events), M6-SPLIT3 (estimated once, fixed), M6-SPLIT2b (isolated fits converged), M6-SPLIT2c (arms w and iii after the audit fixes); plus a post hoc audit (seeds 998, 999) and M6-SPLIT-AUDIT (known truth, 3 parts) | false splits 24, 126, 57, 114, then 5 (w) and 16 (iii) of 200 (limit 12); 2c w fails AUC (0.870); the first four failures carry the one-event defect fixed on 23 Nov; audit: estimator recovery fails (0.209), oracle negative control 7/200, oracle positive control 8/160 (fails at the edge); M6-SPLIT-EST (estimator diagnosis: search defect; 1-event checks fail 0.571/0.100/0.323); M6-SPLIT-EST2 step 1 (search fix) fails 17/100 events above truth start (limit 5), so its checks and arm iii were not run; not recorded as negative (rule 39), next step waits for the owner | `M6-SPLIT*/card.md`, `M6-SPLIT-AUDIT/card.md`, `M6-SPLIT-EST*/card.md`; PR #75 |
| DRIFT-0 | 1 run as registered + 1 declared addendum (positive control moved off a station that was down) | exploratory; no cell flagged; MPM P +0.05 control not flagged (power ~0.5 at 0.05 s) | `experiments/exploratory/DRIFT-0/card.md` |
