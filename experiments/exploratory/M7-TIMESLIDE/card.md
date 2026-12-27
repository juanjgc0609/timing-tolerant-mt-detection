# Experiment card: M7-TIMESLIDE. Step 0 of M7: does the time-slide null hold on real noise?

Stage: S1 (design fixed, 9 November 2026). Specification `especificacion-modelo-v2.md` M7.1; theory `teoria-fase5.md`
D.3. Comes from the M5-EVALUE pivot (PR #45): the decision rests on M7. Exploratory, real noise; no registered
number changes.

## Question
Theorem D.3 makes the time-slide p-value exact under "no coherent source": each station's noise is circularly
shift-invariant within the window and the stations are independent. Day 101231 (seed 2718) has transients whose
tails coincide across stations (M5-EVALUE step 2: 1.7x the independent rate). Independent per-station slides scramble
that coherence. **On the noise windows of 101231, is P(p <= a) <= a for the time-slide p-value of the registered
detector's maximum?** If not, how large is the excess, and is it the transient day only (3141 quiet days as contrast)?

## Design (fixed before the run)
- Networks: the Task 2M REAL-arm networks of `results/task2M/cfg_SEED.json` (`code/t2m_lib.py` unchanged).
  Seed 2718: day 101231, 24 networks x 3 cells. Seed 3141 (days 100210 + 100211) is the quiet contrast.
- Windows: every 40 s slot of the network's noise block except its catalogue slots (slides need no fit, so no
  FIT/TEST split). About 56 per network.
- Detector: the registered MT@S0 first atom, `c10_lib.mt_loop(E, MFn, 1, mode="hard", pr, W=4)` with the coarse
  lattice, the catalogue station corrections and pr = E.prior(sigma_catalogue). T = its score s.
- Slides: B = 99 (small run) or 199 (full run) per window. Each station's MFn (three channels together) is rolled by
  an independent uniform offset in [0, NT), seeded by (seed, 7701, cell, net, slot), independent of the data. The MFn
  scale is one global sd per window, so a roll leaves it unchanged. p = (1 + #{T_b >= T}) / (B + 1).
- Positive control: the network's catalogue windows (synthetic events in real noise): p must be small.
- Reported: P(p <= a), a in {0.01, 0.05, 0.1, 0.2}, with 95 % intervals by a bootstrap of noise blocks (the three
  cells share noise); the pooled tail (rate of real T above the pooled slid quantile q(1 - a), a in {1e-2, 1e-3},
  which is what a global threshold would use); per cell and per seed.
- Control before real data: a fake i.i.d. Student t4 day in the container (`run_ts.py fake`), where D.3 holds exactly.

## Decision rule (fixed now)
- **Null holds on 101231** if the upper 95 % bound of P(p <= a) is <= 1.5 a for a = 0.05 and 0.1, and the point
  estimate at 0.01 is <= 0.02. Then M7.1 is built on independent slides as specified.
- **Null broken** otherwise. Next step (declared, development data only): split the excess windows by the detector
  atom's coherence type, (i) consistent P and S moveout from a lattice node (an uncatalogued earthquake: a true
  coherent source, not a failure of the null) or (ii) near-simultaneous energy at all stations / moveout without an
  S-P pattern (a coherent transient). Only (ii) requires a change to the null (for example slides that keep a common
  transient track, or a transient veto before the test). The confirmation noise day stays unused at this step.

## Cost (Ockham)
CPU only: one detector call is about 0.02-0.03 s (container, 4-8 stations). Small run: networks 2800-2801, 3 cells,
B = 99, about 5 min on the laptop. Full run on 2718: 72 parts x 56 windows x 200 calls, about 45 min on 8 processes.

## Commands
    python experiments/exploratory/M7-TIMESLIDE/run_ts.py fake FAKE_DIR 10 20.3
    python experiments/exploratory/M7-TIMESLIDE/run_ts.py run 2718 FAKE_DIR TS_FAKE 99 2800,2801,2802,2803 --procs 4
    python experiments/exploratory/M7-TIMESLIDE/run_ts.py run 2718 NOISE_101231 TS_2718_SMALL 99 2800,2801 --procs 6
    python experiments/exploratory/M7-TIMESLIDE/run_ts.py run 3141 NOISE_100210,NOISE_100211 TS_3141_SMALL 99 2900,2910 --procs 6
    python experiments/exploratory/M7-TIMESLIDE/run_ts.py analyze TS_DIR [nboot]

## Results
**Container smoke (fake i.i.d. t4 day, not a result: a check of the code).** Networks 2800-2803, 3 cells, B = 99,
681 noise windows, 12 min on 4 processes (39 CPU-min; about 3.3 CPU-min per part, more than the first estimate).
- P(p <= a): 0.0073 (0.01), 0.043 [0.034, 0.050] (0.05), 0.103 [0.095, 0.114] (0.1), 0.203 (0.2). Pooled tail:
  0.0073 at 1e-2, 0.0015 at 1e-3. The null holds where D.3's premise holds, as it must.
- Positive control: 0.975 of the 240 catalogue windows have p <= 0.01 (the floor with B = 99).
- Real-data cost: small run (2 networks per seed) about 40 CPU-min; full 2718 run at B = 199 about 8 CPU-hours
  (about 1 h on 8 processes).

**Day 101231 and quiet contrast:** pending (laptop).

## Addendum 1 (26 December 2026, written before any analysed read of real noise)

Why: on 26 December 2026 the owner asked to run this test on real noise before deciding on PR #49 ("córrela ... y si
no, pues ahí sí lo cierras"). The code was moved onto current `main` (branch `m7-timeslide-real`); nothing above
changes. What is added or fixed now, before the real run:

- **Decision rule: unchanged** (section above). It is applied to the full seed-2718 run (day 101231, 24 networks x 3
  cells, B = 199). `analyze` prints the verdict by that rule. The small runs of the Commands section are not
  repeated: the cost of the full run is known (below).
- **Detector: unchanged.** ADR-0012 (weighted operator) does not apply: Task 2M divides each window by one sd for all
  stations (`ADR-0012-weighted-operator.md`, consequences), and so does this script. The registered MT@S0 reading
  stays, as written.
- **Data.** The noise of 101231, 100210 and 100211 was rebuilt in the cloud from `avuan/PyMPA37` at 4a14b13 with the
  commands of `code/t2m_prep.sh` (input checksums of `data/checksums/` pass). The three `noise.npy` match
  `results/task2M/noise_arrays.sha256` bit for bit (Python 3.11.18, NumPy 1.26.4, SciPy 1.17.1, ObsPy 1.5.1). IV is
  a development network (`data/reserved/reservation.json`, line 7); no sealed sequence is in Alto Tiberina. The M5
  confirmation day stays unused.
- **Timing read (already done, not analysed).** B = 5, network 2800, three cells of 101231 (57 noise + 20 catalogue
  windows each), only to time the detector: 0.028 s per call. Its output was deleted without running `analyze`.
  Logged in `docs/DATA_USE_LEDGER.md`.
- **Controls with known truth (rules 39-40).** The real verdict counts only if C1 and C2 come out as stated.
  - C1, negative: fake i.i.d. t4 day (`fake OUT 10 20.3 1`), networks 2800-2803, 3 cells, B = 99. The rule must
    say NULL HOLDS (repeat of the 9 November smoke on the current code).
  - C2, positive for the verdict "broken": the same day plus one common zero-moveout burst (2 Hz Ricker, peak
    3 x 0.14, same sample and sign on all stations and channels) in 20 % of the slots (`fake OUT 10 20.3 1 0.2 3.0`;
    fraction and amplitude fixed here, not tuned). The rule must say NULL BROKEN. If it says HOLDS, the test cannot
    see a coherent transient of that size, and a HOLDS on real noise is reported as not informative.
  - C3, power: catalogue windows of the real run (synthetic events in real noise): P(p <= 0.05) >= 0.80. If it
    fails, the verdict is still reported, marked as low power.
- **Diagnostic D1 (not a gate).** Station-decoupled real noise (`run ... --decouple`): each station's segment is read
  at an independent random noise slot of the same block (seed tag 7703), B = 99, all 24 networks of 2718. It breaks
  the coherence between stations and keeps each station's real marginal. Main BROKEN and D1 HOLDS: the excess comes
  from cross-station dependence. D1 also BROKEN: the within-window marginal already breaks D.3.
- **Contrast.** Seed 3141 (100210 + 100211), 17 networks x 3 cells, B = 199: reported, not part of the rule.
- **Not included.** The CR-16 teleseism flag (`ttmt.qc.teleseism_windows`) needs ComCat, which the cloud cannot
  reach, and the 2M windows were built without it. A teleseism is a true coherent source (type (i) above); the
  coherence diagnostic separates it from a zero-moveout transient.
- **Cost and place.** Cloud, 4 processes: 2718 about 72 x 77 x 200 x 0.028 s = 8.6 CPU-h (about 2.2 h); D1 about
  1 h; 3141 about 1.6 h. The laptop is not needed.
- **Consequence (owner, 26 December 2026).** NULL BROKEN with C1 and C2 as stated: PR #49 is closed, its branch kept
  as the record. NULL HOLDS: M7.1 on independent slides is viable on this day; the owner decides whether false-alarm
  control comes back.

### Addendum 1: control results (fake days only; no real noise analysed yet)
- C1 (i.i.d. fake day, B = 99, 681 windows): **NULL HOLDS** as required. P(p <= 0.05) = 0.043 [0.034, 0.050],
  P(p <= 0.1) = 0.103 [0.094, 0.112], P(p <= 0.01) = 0.007; same as the 9 November smoke on the old code.
  `ctl_C1_iid_out.txt`.
- C2 (same day, common burst in 20 % of slots): **NULL BROKEN** as required. P(p <= 0.05) = 0.110 [0.097, 0.127],
  P(p <= 0.1) = 0.170 [0.150, 0.190], P(p <= 0.01) = 0.059; 78 % of the windows with p <= 0.01 are flagged
  "simultaneous" by the coherence diagnostic (18 % of all windows). `ctl_C2_coh_out.txt`.
- C3 on both fake days: P(p <= 0.05) = 0.996 of 240 catalogue windows (rule >= 0.80).
The instrument separates a valid null from a coherent-transient one. Real run waits for the independent review.

### Addendum 1: execution notes (26-27 December 2026, before the 3141 contrast was analysed)
- The cloud runs were cut twice by session interruptions; each time the saved parts were checked (all load) and the
  same commands were relaunched, which skip finished parts. No part was run twice.
- Seed 3141: networks ladder_4 2909 and 2911 cannot be built (catalogue slot pool exhausted), exactly as in the
  registered Task 2M run (Supplementary Evidence, Task 2M execution: "seed 3141 ran 49 of 51"). The contrast uses
  the same 49 parts; the remaining parts were run one by one with the unchanged code.

### Real-noise results (26-27 December 2026, cloud, run once)
- **Seed 2718, day 101231 (decision): NULL HOLDS by the card rule.** 4,038 noise windows, B = 199:
  P(p <= 0.01) = 0.0067 [0.0038, 0.0099], P(p <= 0.05) = 0.042 [0.036, 0.050], P(p <= 0.1) = 0.083 [0.075, 0.091],
  P(p <= 0.2) = 0.174. Pooled tail: 0.0094 at 1e-2, **0.0027 [0.0004, 0.0054] at 1e-3** (11 windows; not part of the
  rule). C3: 0.936 of 1,440 catalogue windows at p <= 0.05 (passes). `real_2718_out.txt`.
- **D1 (station-decoupled 101231, B = 99): holds.** P(p <= 0.05) = 0.038 [0.033, 0.043], P(p <= 0.1) = 0.084;
  1e-3 tail 0.0010 [0.0001, 0.0017]. `real_2718_D1_out.txt`.
- **Contrast 3141 (100210 + 100211, 49 parts): holds, conservative.** P(p <= 0.05) = 0.016 [0.011, 0.021],
  P(p <= 0.1) = 0.043; C3 0.987 of 980. `real_3141_out.txt`.
- **Correlation between stations** of the matched-filter noise of 101231 (300 random noise slots, all pairs and
  components): zero-lag mean -0.0006 (se 0.0005), against 0.05 in the synthetic check E19 that broke the slide null
  (P(p <= 0.05) = 0.34). Same check on the C1 i.i.d. day: +0.0005. `diag_corr.py`, `diag_corr_out.txt`.
- **Scope (corrected after the result review of 27 December 2026).** The correlation check rules out *the
  correlation of E19* on 101231: a constant, same-sign, zero-lag correlation between stations. It does not cover
  coherence with moveout (propagating noise), with different signs between stations or components, or episodic
  coherence. C2 shows the test detects a common burst in 20 % of windows; HOLDS excludes coherence of that size and
  frequency, not rarer transients.
- **Surrogate (review follow-up, no new data; `diag_corr2.py`, `diag_corr2_out.txt`).** Same statistics with station
  j read at another random noise slot (same spectrum, no coherence). 101231: 95th percentile of |corr| 0.202 real,
  0.185 surrogate (i.i.d. day 0.157 both); mean max |corr| over +-2 s 0.201 real, 0.191 surrogate (0.190 both).
  At zero lag, about 62 % of the excess of the 95th percentile over the i.i.d. day is spectral (0.028 of 0.045) and
  the rest (0.017) is coherence. In the maximum over +-2 s, about 90 % of the excess is coherence (0.010 of 0.011):
  weak coherence with moveout, not constant in sign or time, which is the kind the E19 check does not cover. Signed mean -0.0006, bootstrap
  standard error by slot 0.0005. Measured fact; it fits the 1e-3 tail being above nominal in the coupled run
  (0.0027) and not in D1 (0.0010), which stays a hypothesis.
- **What bounding the 1e-3 tail would take.** The pooled tail uses the pooled slid quantile (B x n of about 800,000
  values), so B = 199 is enough for it; B >= 999 is needed only for a per-window p-value of 1e-3. With the true rate
  at nominal, the exact (Clopper-Pearson) upper 95 % bound reaches 1.5e-3 near 23,500 independent windows. The
  windows are dependent: the bootstrap interval at n = 4,038 is 1.56 times wider than the binomial, so about
  37,000 windows (width ratio) to 55,000 (variance ratio, deff 2.4); this card uses 37,000 as the lower figure.
  That is about 9 days of new noise; not done (rules 10, 16): it needs its own card and the owner's approval.
