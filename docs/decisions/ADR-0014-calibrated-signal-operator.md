# ADR-0014: calibrated signal operator for arm D (C4t)

Status: **ADOPTED by the owner, 2027-01-02 03:16 UTC (card: "Sí, y primaria solo en Ridgecrest"): C4t at 2 Hz, file V4x, primary read on Ridgecrest only. To be committed as docs/decisions/ADR-0014 with amendment 2.** Previous status: draft, updated 2027-01-02 with Hi-net (2 Hz near, 4.5 Hz pass). Adoption is the owner's explicit decision (P1 amendment 2, part H).** Earlier status line, kept for the record: Hi-net is not measured yet,
so the zone is "near" (card §6), and the ADR is not proposed. It is proposed only if the GCAL
confirmation reads "pass" (card `experiments/exploratory/GCAL/card.md` §6, owner-approved stricter zone of
2026-12-25), or if the owner chooses to adopt after a "near" reading. The bracketed fields are filled from
`confirm_out.txt` and `select_out.txt` only.

## Context

- ADR-0012: weighted operator. RAY1D: 1-D ray over straight ray, +13.8 % [−4.3, +53.0] (Hi-net, n 49) and +16.5 %
  [+2.8, +37.4] (Ridgecrest, n 61), zone "between": not adopted (owner, 2026-12-25: look for a better alternative).
- GCAL diagnosis (exploratory, 19 tune sources): ray geometry is not the bottleneck (polarisation ceiling 0.76 / 0.67);
  amplitudes are (S/P, distance decay, site).
- GCAL selection on tune: select chose C4; select2 (5 variants, card §13.1) froze **C4t** (C4 + station delays in
  the read), score 0.3917. Pulse exploration (§17, tune, 8 filter frequencies per method): best matched filter
  4.5 Hz for C4t and 4 Hz for the 1-D ray. Owner (2026-12-26 00:36 Bogotá): "Cada uno con su mejor filtro, n 550".
- First confirmation (C4, 2 Hz): Ridgecrest +34 % [−8, +92], n 15 (near); Hi-net n 1 (no reading).
- Widened confirmation, Ridgecrest (§18, n 550 new events of the gcal half): C4t 4.5 Hz vs best 1-D ray 4 Hz
  **+73.3 % [+56.1, +91.1]**, improved in 76 %; controls + 93.9 % / −49.1 %; top-station share 0.45 vs 0.28.
  Same-date noise reference (§18.1, descriptive): +98.7 % [+76.0, +114.9]. Scale: the registered margins are
  < 1 for 96 % (cand) and 98 % (ray) of events: a margin ratio, not a detection gain.
- Hi-net (card §19.12, 80 eligible, 66 usable, laptop run at 8ceede9, reviewed): C4t at 2 Hz vs best 1-D ray at
  3 Hz **+15.6 % [+1.8, +42.2], near** (fallback rule §19.9); C4t at 4.5 Hz **+37.5 % [+21.5, +69.7], pass**.
  Controls pass. Depends on the noise reference (§19.8). Leaving out one station at a time, 4.5 Hz always holds and
  2 Hz depends on three stations.
- Owner (2027-01-01 22:23 UTC): "Las dos celdas; preparar 4.5 Hz": C4t at 2 Hz as the P1 primary, 4.5 Hz as a
  descriptive cell once its lags are confirmed.

## Nature of the operator (2026-12-26)

C4t is an **empirical** operator: a 1-D ray with free surface reshaped by fitted per-(station, phase) gains, a 4-
parameter amplitude law and station delays. Its gain over the 1-D ray is measured, not derived from physics. Both its
tune fit and the P1 calibration attempt put the law at grid edges and nearly mute S at TOW2 and SRT (GCAL
p1_cal_card §7.1). So part of the +73 % may come from down-weighting station-phases that the ray reads badly
(§10 quantifies it). The ADR does not claim a better physical model.

## Decision (to fill)

1. Arm D's operator becomes C4t (if Hi-net passes or the owner adopts after "near"): `ray_operator(..., free_surface=True)` times per-(station, phase) row factors
   [gains c (ridge 0.1) | attenuation law (a, b_P, b_S, r) | both], from `ttmt.gcal`. All factors are scalars per
   (station, phase), so they commute with the M0 per-station 3x3 whitening of ADR-0012's general form: the operator
   is built unweighted, then whitened exactly like today.
2. **Calibration data for P1 (rule 16).** P1 evaluates the tune partition, whose targets are reinjections of the
   tune EGF sources. The operator used in P1 is therefore **not** calibrated on those sources. It is calibrated on
   the GCAL confirmation events (catalogued events of the development records in egf and tune blocks, injected sources
   excluded, `split_sources`), with the same front end and read. Their parameters are frozen in a JSON file
   (`experiments/exploratory/GCAL/p1_calibration.json`, with its sha256) committed before P1's first run.
   [Alternative if the confirmation set is too small: k-fold by source, each fold's targets read with the operator
   calibrated without them; costs k engine runs.]
3. Comparators (rule 26): they do not use a radiation operator; their station terms (amendment 6) stay as they are.
   The calibration events are not a tuning budget for arm D's other parameters.
4. Frozen: `ArmDConfig.operator` gains the value "gcal" and a path to the calibration file; every other field is
   unchanged. Because `ArmDConfig` is frozen, this goes with the P1 card amendment (draft beside this one).

## Consequences

- Arm D gets the operator measured best on new events; the subspace keeps 6 dimensions (noise threshold unchanged).
- Risk: the subspace concentrates on 1-2 stations (top-station share ~0.5 vs ~0.3 in the diagnosis): more exposure to
  single-station transients. Reported next to the endpoint (P1 control 6 is descriptive).
- The calibration is per network: a new network needs its own calibration events before the operator is used there.

## Approval

Pending. Owner's words and date go here (rule 20).
