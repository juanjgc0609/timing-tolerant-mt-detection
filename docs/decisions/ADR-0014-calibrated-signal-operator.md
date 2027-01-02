# ADR-0014: calibrated signal operator for arm D (C4t)

Status: **adopted by the owner, 2 January 2027, 03:16 UTC**, before any run of any P1 arm. It enters P1 through
card amendment 2 (`experiments/exploratory/P1/card.md`), approved the same day.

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

## Decision

1. Arm D's operator in the P1 primary cell is **C4t**: `ray_operator(..., free_surface=True)` times per-(phase,
   station) gains c4 and the 4-parameter attenuation law a(x) = (a, b_P, b_S, r), plus per-station P and S delays
   in the node travel times (`ttmt.p1.arm_d`, `operator="gcal_c4t"`). The factors are scalars per (station, phase),
   so they commute with the M0 per-station whitening of ADR-0012: the operator is built unweighted, then whitened.
2. **Calibration file (rule 16): V4x**, `experiments/exploratory/GCAL/diag/s176/V4x.cal.json`, sha256
   `13c4394902da25ec84afdcac19b4e04b048027916779e1ddc8d3a9a0aae0181c`, 2 Hz (LEGACY matched filter), lags P 0.125 s /
   S 0.19 s. Calibrated on the 550 GCAL confirmation events of the gcal half of D-3 Ridgecrest (not P1 targets,
   `not_p1_targets: true`), TOW2 S excluded; the SRT S delay (1.03 s, real slow S) is exempt from the 1.0 s
   delay bound, up to a cap of 1.5 s (p1_cal_card §17.7). Confirmed once on 150 new events: +55.5 % [+29.4, +100.3] over the best
   1-D ray (p1_cal_card §17.10).
3. **Scope: Ridgecrest only.** No Hi-net file exists. The primary cell is read on the Ridgecrest records; the Hi-net
   records are read in the straight-ray and 1-D-ray cells, descriptive. A Hi-net file is prepared in parallel as a
   descriptive cell and needs its own confirmation on new events.
4. Station terms: the C4t cell uses V4x's delays, with the onset terms at zero (arm D refuses both). Comparators keep
   their a6 terms (rule 26).
5. The 4.5 Hz variant (passes in both networks, +73.3 % and +37.5 %) is a descriptive cell only after its lags are
   confirmed (`lag_confirmed`); arm D refuses it today.

## Consequences

- Arm D gets the operator measured best on new events in Ridgecrest; the subspace keeps 6 dimensions (noise
  threshold unchanged). The primary rests on one network (rule 35 limitation, stated in P1).
- Risk: the subspace concentrates on 1-2 stations (top-station share ~0.5 vs ~0.3 in the diagnosis): more exposure to
  single-station transients. Reported next to the endpoint (P1 control 6 is descriptive).
- The calibration is per network: a new network needs its own calibration events before the operator is used there.

## Approval

Owner, 2 January 2027, 03:16 UTC, card "¿Adoptas el operador C4t a 2 Hz para la celda principal de P1?":
"Sí, y primaria solo en Ridgecrest". Evidence shown on the card: V4x +55.5 % [+29, +100] on 150 new events;
165 Ridgecrest targets, planning detectable difference 9.8-13.8 points; Hi-net at 2 Hz near, +15.6 % [+1.8, +42.2].
Earlier decisions: "Uno por red y fase" (2026-12-26), "2 Hz" (2026-12-26), "Las dos celdas; preparar 4.5 Hz"
(2027-01-01).
