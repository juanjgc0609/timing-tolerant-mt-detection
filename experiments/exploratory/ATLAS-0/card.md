# Experiment card: ATLAS-0. The failure atlas of published detection pipelines

Stage: S0, final draft of 24 October 2026, ready to be anchored (ADR-0004). It must be anchored before any comparator
is run on atlas data, because the phase-4 gate is stated on the regimes fixed here. The reproduction gate (below)
runs the comparators on their own published examples only and may run before the anchor.
Owner decisions: the single "beat" rule, ADR-0008, accepted by the author on 24 October 2026; this card copies it and
does not restate a different one. Every other choice marked "default" was taken by the atlas thread from the plan
review, the phase-5 theory, the model v2 specification and the adversarial critique; the author can change any of them
before the anchor.
Code: `src/ttmt/atlas/` (cells, scoring under ADR-0008, instrumentation; tests in `tests/test_atlas.py`) on top of
`src/ttmt/stats.py`. Comparator wrappers and tuning: thread "Comparadores y ajuste", which hands the atlas detections
and picks in the schema of `ttmt.atlas.schema`.

## Question
In which measurable regimes does each published detection pipeline, tuned at its best on development data, lose
events that are detectable, and through which stage (picker, associator, location) does it lose them?

## Mechanism tested
The failure of each pipeline stage, separately:
- picker: arrivals lost, merged into one pick, or picked as the wrong phase, against the separation to the nearest
  other arrival at the same station and against the station signal-to-noise ratio;
- associator: events missed although enough of their arrivals were picked, events merged (one detection built from
  the picks of two or more true events), events split (one true event spread over two or more detections), and
  secondary false events;
- location: events found under the epicentre-only rule but missed under LOC+T (origin error above 0.5 s), against
  distance to the centroid.
The velocity model, the station set, the noise and the injected events are held fixed across methods within a stratum.

## Hypotheses and refutation
Primary (H-ATLAS): every core pipeline loses at least 20 per cent of the detectable events of the target regime T.
The loss of a pipeline is its recall on the isolated events (separation > 3 s), standardised to the mix of
signal-to-noise, station and distance strata of T, minus its recall on T (`ttmt.atlas.froc.pooled_loss`), at 30 false
detections per hour under LOC+T-V. Refuted if, for at least one core pipeline, the upper bound of the stratified
block-bootstrap 95 per cent interval of its loss is below 0.20. Confirmed if the lower bound is at least 0.20 for
every core pipeline; otherwise undecided. The same loss is reported, without a test, in the two halves of T and by
station count.

Mechanism predictions, from the model v2 specification (Section 12; copied here so the anchor fixes them). "Loss" is
the pooled loss above, on the stratum named in the third column (pooled over the axes it does not name); every
comparator is tuned (Section "Tuning"). These are descriptive predictions of the atlas, each with the interval of its
quantity; they are not decision tests of ADR-0008.

| ID | Pipeline | Prediction | Stratum | Refuted if |
|:--|:--|:--|:--|:--|
| P-PN1 | PhaseNet + PyOcto | loss >= 0.15 at separation 0.1-0.5 s with the best peak distance | separation x SNR 8-20 x 8 stations | loss < 0.05 with peak distance 0.1 s |
| P-PN2 | PhaseNet alone | fraction of injected pairs with two separate probability maxima < 0.5 at separation < 0.2 s | separation < 0.1 and 0.1-0.5 s | >= 0.8 of pairs separated at 0.1-0.2 s |
| P-PN3 | PhaseNet + PyOcto | the pair loss does not depend on K_mec/E | K_mec/E terciles (pure synthetic only, CR-14) | loss grows with K_mec/E (trend test p < 0.05) |
| P-NO1 | PhaseNO + PyOcto | at equal recall, precision >= 0.10 below PhaseNet with 4 stations, gap smaller with 12 | stations 4 / 8 / 12 | precision gap < 0.05 with 4 stations |
| P-NO2 | PhaseNO | loses overlapping pairs at least as much as PhaseNet | separation 0.1-0.5 s | PhaseNO loss < 0.5 x PhaseNet loss |
| P-EQN1 | EQNet | >= 30 % of LOC hits fail LOC+T; origin error grows with distance | all | < 10 % of LOC hits fail LOC+T |
| P-EQN2 | EQNet | false detections per hour >= 2x on the transient noise day at a fixed threshold | noise type | ratio < 1.3 |
| P-GM1 | GaMMA | loss >= 0.20 at separation 0.1-0.5 s | separation 0.1-0.5 s | loss < 0.05 |
| P-GM2 | GaMMA | >= 10 % secondary false events at >= 500 events/day and 100 % false picks | associator scenario A | < 3 % |
| P-PO1 | PyOcto | with timing noise 0.2-0.4 s no single tolerance gives recall >= 0.8 and precision >= 0.9 | associator scenario B | some tolerance gives both |
| P-RE1 | REAL | recall of the second event of a pair <= 0.3 | separation 0.5-3 s | >= 0.6 |
| P-QM1 | QuakeMigrate | false detections >= 2x those of MT-FW at equal recall with transients at 1-2 stations | noise type | ratio < 1.3 |
| P-QM2 | QuakeMigrate | pair recall at separation < 1 s <= that of PhaseNet + PyOcto | separation 0.1-1 s | QuakeMigrate exceeds it by >= 0.10 |
| P-MA1 | MALMI | loss >= 0.05 at separation 0.1-0.5 s | separation 0.1-0.5 s | loss < 0.05 |
| P-TM1 | template matching | recall >= 0.9 on repeated sources, <= 0.3 on sources > 5 km from every template or with another mechanism | template distance x mechanism | recall >= 0.6 on new sources |
| P-TM2 | template matching | false detections per hour with 4 stations >= 2x those with 8 at the same MAD threshold | stations 4 / 8 | ratio < 1.3 |
| P-OWN1 | MT-FW / BOMP-PK (prototype-v1) | >= 1 duplicate per 10 events at SNR >= 60 (deflation residual, E62) | SNR 60 / 120 | < 1 per 50 |
| P-OWN2 | MT-FW with cap (prototype-v1) | event-versus-background AUC < 0.55 in a continuous sequence | rate >= 500 events/day | AUC >= 0.65 |

"Refuted" and "confirmed" use the 95 per cent interval of the quantity: refuted when the interval lies entirely on the
refuting side of its threshold, confirmed when it lies entirely on the predicted side, undecided otherwise. A
prediction whose pipeline could not be run, or whose stratum has fewer than 100 targets, is "not tested".

Decision rule (model v2 specification, Section 12): P-PN1, P-GM1, P-RE1, P-QM2 and P-MA1 justify the target regime.
If three or more of the five are refuted, the overlap regime is not a gap, and goal G1-v2 is reformulated in a
decision record before component M6 is built.

## Regimes and strata (fixed here, not after the atlas)
Regimes (ADR-0008, item 1), computed from the truth and the data availability only, never from a pick or a detection
(`ttmt.atlas.froc.regime_of`):
- T, the target regime: separation in [0.1, 1) s;
- C, the complement: every other target event, including separations below 0.1 s (the information-limited bin of
  Appendix AB, Cor. A.7) and above 1 s. "Isolated" is the part of C above 3 s, the reference of the losses.

Strata for description only (`ttmt.atlas.cells`; no decision counts strata):
1. Separation: the median, over the stations of the subset, of the absolute difference between the event's P arrival
   and the nearest arrival (P or S) of any other event at that station: < 0.1, 0.1-0.5, 0.5-1, 1-3, > 3 s.
2. Network signal-to-noise ratio: the median over the subset stations of the ratio between the peak absolute amplitude
   of the event's own signal in [t_P, t_P + 2 s] and the standard deviation of the noise in [t_P - 5 s, t_P - 0.5 s],
   vertical component, after the common 2-20 Hz band-pass; bins < 4, 4-8, 8-20, >= 20 (linear; about 12, 18 and 26
   dB). For injected and synthetic events the signal is the injected waveform alone and the noise the noise record
   alone, so the ratio is exact; for catalogued events both are read from the record.
3. Stations: controlled subsets of k = 4, 6, 8 and 12 stations, the k stations nearest the network centroid whose
   continuous data cover [origin - 10 s, origin + 60 s] without a gap, ties broken by station code. A network with
   fewer than k such stations contributes nothing to that bin. Every method is run on every subset.
4. Distance: epicentral distance to the centroid of the network's development catalogue: < 10, 10-30, > 30 km.
That gives 5 x 4 x 4 x 3 = 240 strata. Each is described with its recall per method and a stratified block-bootstrap
95 per cent interval when it holds at least 100 targets, and listed without an interval otherwise.

Reported covariates, not strata: magnitude; K_mec/E of the pair (terciles), only where the true moment tensors are
known, that is in pure synthetic data or with injection EGFs of events with a catalogued tensor (CR-14; every
conclusion that depends on K_mec/E states that scope); spatial separation and energy ratio of the pair; depth; and,
for injected events, the largest normalised correlation between the injected waveform and any template or deflation
atom (CR-06; every loss is also reported in the stratum of correlation < 0.5).

Contamination stratum (CR-24): the 4-station subsets are also run with one and with two of their stations given noise
scaled by 3 and by 10 (the same injected events), to describe how each method degrades when the median of four
stations falls on noisy ones.

Associator scenarios (for P-GM2 and P-PO1, on pick lists, outside the strata): scenario A crosses event rate
{isolated, 100, 500, 2000 per day} with false picks {0, 30, 100, 300 %}; scenario B crosses timing noise per arrival
{0, 0.1, 0.2, 0.4 s} with PyOcto tolerance, on picks of the generator's true arrivals (the protocol of Puente et al.,
2025).

## The single rule (ADR-0008)
The phase-4 gate G4 and every later "beat" claim use ADR-0008 as written there; this section copies its operative
parts and adds only what the card must fix.
- Hit rule LOC+T-V: ADR-0007 matching (one to one, decreasing score, 5 km and 0.5 s) restricted to detections whose
  normalised cost to the event is at most half their cost to every other catalogued event (`ttmt.stats.label_voronoi`,
  called by `ttmt.atlas.froc.label`). For isolated events it is LOC+T. A detection matched to a catalogued event that is
  not a target (an event of the noise record, or an event outside the station subset of the run) is neutral.
- Negative control: the duplicator of the best comparator runs in every analysis: each detection twice, at origin
  +- half the separation of the catalogued event nearest to it (`ttmt.atlas.froc.duplicator_shift`; one shift per
  record would land copies on partners at other separations); if it beats its comparator in T at one-sided 0.025, the metric is broken and no claim is
  made. Duplicates of isolated events are reported per method (`ttmt.atlas.froc.isolated_duplicates`).
- Endpoint: recall of the targets of a regime at 30 false detections per hour (exact FROC, operating point per
  method on the evaluated data), pooled with prevalence weights. Default: weights 1 (each evaluated target counts
  once), because no prevalence of the strata in real dense sequences is available at the date of this card (CR-04); if
  the reference-catalogue thread delivers it before the anchor, its table is added here and replaces the default.
- Test: block sign-flip test of the paired recall difference (`ttmt.stats.signflip_pvalue`); the block is an injected
  network realisation in semi-synthetic data and a time block of real data; one-sided 0.025; stratified block-bootstrap
  interval reported with every test, indicative with fewer than 30 blocks.
- Beating the comparators: an intersection-union test over the comparator set (the claim holds only against every
  comparator). ADR-0008 item 7, as amended by PR #13 (`ttmt.atlas.froc.gate`):
  - H1: superiority in T (H0: recall difference <= 0 against every comparator), exact sign-flip test at 0.025;
    and then
  - H2: non-inferiority in C with margin 0.05 (H0: difference <= -0.05 against every comparator), by the clustered
    score test `ttmt.stats.ni_score_pvalue` on the per-block discordant counts (variance under the restricted null,
    Student's t with Satterthwaite degrees of freedom), at the level of the design check: the largest of
    {0.025, 0.02, 0.015, 0.01, 0.005} whose simulated size at the least favourable configuration, worst case over the
    registered range plus 1.645 Monte Carlo standard errors, is at most 0.025
    (`experiments/exploratory/P6-SAP/sample_size.py calibrate`, over a range whose ends come from development data
    via `sample_size.py estimate`). Over the default range the level is 0.025; with large, very unequal blocks it can
    drop to 0.02 or 0.015. The run passes that level as `gate(..., alpha_h2=...)`, and the registration quotes the
    range and the level. H2 needs at least 30 blocks, the same minimum as the test above.
  - H2 is tested only if H1 is rejected, so the family-wise error is at most 0.025.
  - Secondary hypotheses, tested only if H1 and H2 are rejected, form one Holm family at 0.025: superiority in
    [0.1, 0.5) s, superiority in [0.5, 1) s, and non-inferiority in C at margin 0.03, whose Holm threshold is
    multiplied by the level of the design check divided by 0.025.
- Where G4 is measured (K9): primary on semi-synthetic injection into real development noise (known truth), with
  injection and deflation libraries disjoint by event and by time block; secondary on real development data scored
  against the truth of task T3.V, where the point estimate in C must not fall below -0.05. G4 is not confirmatory.
  Truth precision (phase-6 plan 3.4): on real truth, a pair enters T only if its origin separation is at least 9
  times the truth's origin-time standard deviation measured on T3.V; closer events are excluded (neutral,
  `ttmt.atlas.froc.truth_precision_targets`). Semi-synthetic truth is exact and needs no exclusion.
- Planning: semi-synthetic analyses are sized for a gain of 0.05 in T (`experiments/exploratory/P6-SAP/sample_size.py`,
  part 4 gives the number of blocks).

Anchor precondition: PR #13 (H2 by the clustered score test, level from the design check) is merged; this section
already states the amended rule.

The atlas itself (phase 3) makes no beat claim: it describes strata and tests H-ATLAS and the predictions above.

## False-detection budget and operating point
Primary: 30 false detections per hour of record, as in R1; secondary: 10 and 100. The threshold of a method is set
on the whole evaluated record at that budget (false detections cannot be assigned to strata), and the recall of a
stratum is the fraction of its targets hit above that threshold; in the block bootstrap the threshold is re-derived in
every replicate. Every method also reports a deployable operating point fixed on the tuning partition and applied
unchanged to the reading partition.

## Truth design
1. Semi-synthetic (primary): recorded events (three-component waveforms of catalogued events at each station) injected
   into real continuous noise at controlled separations and scales, built by the generator v2 thread from noise
   windows supplied by the real-data thread. The event library used for injection is disjoint, by event and by time
   block, from any library a method may use for templates or deflation.
2. Synthetic generator v2, independent of the detector's forward model: another wavelet family, a layered medium with a
   free surface, synthetic coda, and a radiation operator that is not the detector's far-field operator.
   Domain gate (CR-05): picker-based comparisons on a synthetic generator are reported as comparisons only if, on its
   isolated events, the recall of PhaseNet + its associator is within 0.05 of its recall on semi-synthetic events of
   the same signal-to-noise bin; otherwise they are reported as a domain-shift diagnostic. P-PN*, P-NO*, P-GM*, P-PO*
   and P-MA1 are measured on semi-synthetic data.
3. Real catalogues as secondary evidence only. A catalogue produced by template matching is not used to evaluate
   template matching (so the Hi-net target list of R1 is not used for EQcorrscan). The Ridgecrest development hour is
   spent (protocol of phase 6, item 3.5, CR-23): it may serve as noise for injection, not as truth for a gate.

Truth table per target (`ttmt.atlas.schema.Truth`, agreed with the generator v2 thread): event id, origin time,
location, magnitude, target flag, pair id, per-station and per-phase true arrival times without and with the injected
timing error, per-station signal-to-noise ratio, K_mec/E of the pair when known, and the seed and configuration hash in
its metadata.

## Tuning (ADR-0008, item 9; protocol, Section 3)
Run by the thread "Comparadores y ajuste"; the atlas reads its ledger. Every method, the prototype and the phase-4
model included, gets 60 configurations drawn by the same random search with the same seed list over the search space
below, scored on the same development tuning partition by the same objective: development recall in T and in C at
30 false detections per hour under LOC+T-V, weighted as in the endpoint. Every configuration tried is appended to
`experiments/exploratory/ATLAS-0/tuning_ledger.csv` (method, trial, parameters, objective, time); its SHA-256 enters
the freeze, and a sensitivity table over the ledger is published. Tuning and reading partitions split the noise hours
and the injection seeds 30/70 by a hash of the hour, so no noise sample or injected event is shared.

Search spaces (default):
- PhaseNet (SeisBench weights `original` and `instance`; 190703-214543 as the reference of R0 and R1): peak distance
  in [0.05, 0.5] s (log-uniform), probability threshold in [0.03, 0.5] (log-uniform), weights;
- PhaseNO: the same peak distance and threshold, its published weights;
- GaMMA: minimum picks {3, ..., 8}, time sigma or tolerance in [0.3, 2] s, method {BGMM, GMM};
- PyOcto: minimum picks {3, ..., 8}, tolerance in [0.3, 2] s, association cutoff in [0.5, 2] s;
- REAL: minimum P picks {3, ..., 6}, minimum total picks {5, ..., 12}, window in [1, 5] s;
- QuakeMigrate: detection threshold in [1.2, 3], STA/LTA windows {(0.2, 1.0), (0.5, 5.0)} s, marginal window in
  [0.3, 1] s;
- MALMI: migration threshold in [0.1, 0.5], picker {PhaseNet, EQTransformer}, stack window in [0.3, 1] s;
- EQNet: event threshold in [0.05, 0.7];
- EQcorrscan: MAD threshold in [8, 12], minimum stations {3, ..., 6}, templates from the injection-disjoint library;
- BOMP-PK and MT-FW: their own conventions (deflation grid or fractional, E62; cap, Huber or ACAP) and thresholds.
Pick-based pipelines are tuned jointly (picker and associator parameters in one draw). Velocity model: the same 1-D
model for every method that takes one. Associator worker count fixed (GaMMA ncpu = 1, after the reproducibility
finding of the R1 pick stage). Pretrained weights: the tuning ledger lists the training sets, regions and periods of
every pretrained model, and an overlap with an atlas network and period is declared (CR-22).

## Methods and comparators
Core set: PhaseNet and PhaseNO with GaMMA and PyOcto; EQNet; template matching (EQcorrscan); BOMP-PK and MT-FW.
Extended set: EQTransformer, REAL, QuakeMigrate, MALMI. A method that cannot be installed or run is reported with the
reason; its predictions are "not tested".
Internal baseline (K6): BOMP-PK and MT-FW are run at the git tag `prototype-v1` (legacy grid deflation), which must
exist before any atlas run; the same code with the fractional deflation of E62 is reported apart, as "prototype-v1 +
E62".
Fine-tuned picker (CR-03): when the phase-4 model uses a picker fine-tuned on pairs, the best pick-based pipeline is
re-run with that picker and its associator re-tuned under the same budget, and it joins the comparator set of
ADR-0008, item 6. Phase 4 reports the 2 x 2 factorial (original or fine-tuned picker, x best associator or the model)
in T, and attributes a gain to the moment-tensor physics only against the fine-tuned-picker pipeline.

## Instrumentation (`ttmt.atlas.instrument`)
- Picks, per station and phase, against the observed true arrivals: matched one to one within 0.1 s (secondary 0.2 s);
  an arrival is "picked", "merged" (no pick of its own, while a pick of the same phase matched to another arrival within
  1 s at the same station lies within the span of the two arrivals widened by the tolerance), "wrong phase" (only a
  pick of the other phase within the tolerance) or "lost". Rates are reported against the separation bins and the
  station signal-to-noise ratio.
- Events: a detection's picks are traced to true events through the pick matching. A detection is "merged" when at
  least two true events each contribute at least 3 of its picks; a true event is "split" when at least two detections
  each hold at least 3 of its picks. A missed target is "picker-limited" when fewer of its arrivals were picked than
  the associator's minimum, and "associator-limited" otherwise. For waveform methods with no picks, a missed target is
  "merged" when a detection hits another event within 2 s and 5 km of it.
- Location: the fraction of LOC hits that fail LOC+T, and the origin and epicentre errors against distance.

## Data
Development partitions only (phase 3 is not confirmatory); no evaluation partition is read. Noise records: Alto
Tiberina 2010 (quiet days and the transient day of 2M), Ridgecrest 2019 (one hour of a sequence; spent as truth),
Hi-net 2012. All three are development-only (data cards). New real data enter only through the real-data thread, with
their data cards and the use ledger. Synthetic seeds are derived after the anchor (ADR-0004, item 4).

## Gate (reproduction, before any atlas data are read)
The harness reproduces published numbers of at least two comparators on their own example data, within 5 per cent
(relative) of the published recall or event count. Targets, fixed here:
1. PyOcto and GaMMA on the crustal synthetic scenario of Puente et al. (2025, Seismica), with the parameters of their
   Supplementary Tables S3-S7, against the recalls of their Tables S8-S9.
2. PhaseNet on the SeisBench benchmark of Münchmeyer et al. (2022, JGR), in-domain on ETHZ, against its published
   P-pick metrics, using the SeisBench `pick-benchmark` code.
3. QuakeMigrate on its published example (Winder et al., 2026, Seismica), against its stated event counts.
If fewer than two pass, the atlas does not run; the failure is reported with its cause. A second gate is the harness
itself: `tests/test_atlas.py` must pass, including the duplicator control under LOC+T-V.

## Cost and risks
PhaseNO and EQNet inference is run on the GPU machine. Sizing is per regime, not per stratum (ADR-0008); strata with
fewer than 100 targets are listed without intervals. A comparator that cannot be installed on the available
platforms (EQcorrscan on Windows) is run on Linux or reported as not tested.

## History of changes before the anchor
- 18 October 2026: S0 draft (separation 4 bins, SNR in dB, stations by count within 50 km, minimum 100 events per
  counted cell, a counting rule over cells).
- 19 October 2026: separation < 0.5 s split at 0.1 s (Appendix AB, Cor. A.7); station axis replaced by controlled
  subsets {4, 6, 8, 12} with a data-availability rule; distance axis added; SNR redefined as a linear amplitude ratio
  so that the generator's levels 6, 12 and 30 fall inside bins; mechanism predictions, tuning grids and reproduction
  targets added; associator worker count fixed.
- 24 October 2026: the counting rule over cells replaced by ADR-0008 (regimes T and C, LOC+T-V with the duplicator
  control, H1 then H2, IUT over comparators, G4 primary on semi-synthetic data); the 240 cells became strata for
  description; H-ATLAS restated on the pooled regime T; tuning grids replaced by a 60-trial random search with a
  ledger; prototype-v1 named as the internal baseline (K6); fine-tuned-picker comparator and 2 x 2 factorial (CR-03);
  domain gate per generator (CR-05); K_mec/E scope (CR-14); contamination stratum with 4 stations (CR-24); EGF
  correlation covariate (CR-06); pretrained-weight provenance (CR-22); Ridgecrest marked spent as truth (CR-23).
- 24 October 2026, later: duplicator shifted per detection (review of PR #12); ADR-0008 item 7 as amended by PR #13
  (H2 by the clustered score test at the level of the design check, at least 30 blocks; Holm threshold of the
  0.03 margin scaled by that level); truth-precision rule of 9 sigma_t for real-data pairs in T.

## Amendment 1 (ADR-0009; anchored as `reg/ATLAS-0/amendment-1`, before any tuning trial)
The registered text above is kept unchanged; these items replace it where they differ (search spaces of REAL and
PyOcto, tuning objective). Seeds stay those of registration 1.
1. REAL: `tint` (minimum time between two events) log-uniform in [0.1, 5] s, instead of "window in [1, 5] s", which
   kept REAL from outputting two events closer than 1 s in regime T. PyOcto: `min_interevent_time` log-uniform in
   [0.1, 5] s is added (its default of 3 s had the same effect); "tolerance" is the velocity model's tolerance and
   "association cutoff" is `pick_match_tolerance`. A fixed minimum time between output events of any other method is
   listed in the ledger.
2. Tuning objective: the unweighted mean of the development recall in T and in C (C holds every target outside T,
   the isolated events with separation above 3 s included, as in `ttmt.atlas.froc.gate`), each at 30 false
   detections per hour under LOC+T-V and weighted within its regime as in the endpoint; the ledger stores both and the
   mean; ties go to the lower trial number. If the tuning partition has no target in T or in C, the objective is
   undefined (no fallback to the other recall) and tuning stops until the partition is fixed.
3. CR-22: PhaseNet `instance` weights are trained on INSTANCE (Italy, 2005-2020), which covers Alto Tiberina 2010. On
   those records `instance` results are reported separately with a "training-period overlap" flag, the comparator is
   the better of `original` and `instance`, and no atlas claim rests on an `instance` result there alone.
4. Tuning and reading partitions: the unit is the noise block of 300 s, not the hour, because a set of one hour
   (Ridgecrest) or of 2,000 s (Hi-net) cannot be split by the hour. Blocks are the consecutive 300 s windows of a
   record, start = `rec.t0` + 300 i in seconds on the record's time axis (`rec.t0` = 0 for these sets), the last
   partial block dropped (`ttmt.synth.realdata.blocks`). Only noise-role blocks enter the split; EGF-role blocks (`realdata.block_roles`)
   are in neither partition. A noise block goes to tuning when
   `int.from_bytes(sha256(f"{dataset}|{start:.3f}|tune-read-v1".encode()).digest()[:8], "little") / 2**64 < 0.3`
   (`realdata.tune_read`). Per dataset, if no noise block falls in tuning, the one with the smallest value moves to
   tuning; if none falls in reading, the one with the largest value moves to reading. Blocks do not overlap and
   every realisation and injected event follows its block.
5. Seeds of semi-synthetic data, one rule, all from the anchored master of registration 1: realisation r on noise
   block i of set s draws its events from `ttmt.atlas.seeds.realisation_rng(s, i, r)` (stream "inject", key
   (first 4 bytes big-endian of sha256(s), i, r)) and its contamination stations from
   `realisation_rng(s, i, r, "subset")`; event library j (drawn whole: medium, event sequence, receiver effects;
   Ridgecrest j = 0, Hi-net j = 1) from `library_rng(j)` (stream "inject", key 1000000 + j). Seeds hashed from a
   commit or any other string are not used.

## Amendment 2 (erratum; to be anchored as `reg/ATLAS-0/amendment-2`)
Task ATLAS-0, amendment 2 (31 October 2026), written after registration 1 and amendment 1 and before any tuning trial
on atlas data; no comparator has read atlas data. The registered text above is kept unchanged; these items replace it
where they differ.
1. Gate (reproduction), target 1. Registration 1 says "against the recalls of their Tables S8-S9". In the
   supplement of Puente et al. (2025), Tables S8-S9 report the subduction scenario; the event-level results of the
   crustal scenario, which target 1 names, are in Table S10. The target becomes "against the event-level recalls of
   their Table S10". The scenario, the methods, the 5 per cent relative tolerance and the two-of-three rule are
   unchanged. Criterion: the scenario named in the registered sentence, not any recall; S8-S9 cannot serve a crustal
   target.
2. Gate (reproduction), target 1, parameters. Registration 1 says "with the parameters of their Supplementary Tables
   S3-S7". Tables S6 and S7 hold the parameters of PhaseLink and GENIE, which target 1 does not run; the parameters
   used are those of Table S3 (GaMMA), Table S4 (PyOcto) and Table S5 (REAL, run as an extra). Target 1 now reads
   "with the parameters of their Supplementary Tables S3-S5, against the event-level recalls of their Table S10".
   Criterion: which methods each table describes, not any recall.

Disclosure (items 1 and 2): the comparator thread had already read Table S10 in a cloud dry run of 24 October 2026 on a
stand-in station layout (`experiments/exploratory/COMPARATORS/README.md`, "not the gate"), and the reviewer and the
comparator thread confirmed that S10 is the crustal table and that S6-S7 are PhaseLink and GENIE. The gate itself has
not been run.
Freeze: none needed; the items change no code, data or environment (`repro_puente.py` and `gate.py` already read
Tables S3-S5 and S10).

## Amendment 3 (GaMMA method; draft, to be anchored as `reg/ATLAS-0/amendment-3`)
Task ATLAS-0, amendment 3 (1 November 2026), written after the registered tuning of 31 October 2026
(`tuning_ledger.csv`) and before any comparator has read atlas data. The registered text and the registered ledger
are kept unchanged; this item replaces the text where they differ.
1. GaMMA search space. Registration 1 says "method {BGMM, GMM}". In GaMMA 80394dd, the pinned version and the
   current head of AI4EPS/GaMMA, method GMM cannot run: `BaseMixture._initialize_parameters` (`gamma/_base.py:140`,
   initialisation "centers", the only one `gamma.utils.association` uses) reads `covariance_prior`, which only
   `BayesianGaussianMixture` sets (E63). All 37 registered GMM trials failed with that error before fitting. The
   method is pinned to BGMM: `space.GAMMA` holds `as_method = Pinned("BGMM", ("BGMM", "GMM"))`, which consumes the
   registered draw, so trial i keeps its seed and its registered minimum picks, time sigma and picker values, and only
   the method of the 37 GMM trials changes. The other ranges, the 60 seeds, the objective and the partition are
   unchanged. Criterion: a method that cannot run is not a configuration; patching GaMMA would tune a program that
   is not the published one.
2. GaMMA is re-tuned with the 60 trials of item 1 in a new ledger, `tuning_ledger_a3.csv`; its best trial is frozen as
   `frozen/phasenet+gamma_a3.json` and replaces `frozen/phasenet+gamma.json` as GaMMA's comparator. Check: the 23
   trials that ran BGMM in the registered ledger have the same configuration, so each must reproduce its registered
   objective to 1e-6 on the same partition and environment; a difference is reported, not corrected, and the trial
   keeps the new value.
3. Budget (CR-07): PyOcto keeps its 60 registered trials; GaMMA then has 60 effective configurations. The registered
   GaMMA rows stay as the provisional result of 31 October and are not used for any comparison after item 2 runs.

Disclosure: the registered GaMMA objectives (23 valid trials, best 0.2338, trial 28) and PyOcto's (best 0.2589) were
read before this amendment. The pin is forced by a failure of the program, not chosen from results; the owner decided
on 31 October, before any BGMM result on the 37 configurations existed, to repeat 60 BGMM trials. None of the 37 has
run with BGMM at the time of writing.
Freeze: code of this amendment (`ttmt.associate.space`, `ttmt.associate.gamma_assoc`, the E63 tests of
`tests/test_associate.py`); environment `ttmt-gpu` unchanged.

## Amendment 4 (GaMMA DBSCAN; draft, to be anchored as `reg/ATLAS-0/amendment-4`)
Task ATLAS-0, amendment 4 (4 November 2026), written after the gate run (`gate_v2.json`, puente_gamma failed) and
after the amendment-3 GaMMA run started, and before any GaMMA configuration of amendment 3 was frozen or read on atlas
data. The registered text and every ledger are kept unchanged; this item replaces the text where they differ.
1. GaMMA search space. Registration 1 tunes three GaMMA parameters (minimum picks, time sigma, method) and leaves its
   DBSCAN pre-clustering at the R0/R1 values (`dbscan_eps` 10 s, `dbscan_min_samples` 3); after amendment 3 two of
   them vary, against four for PyOcto. The G3a diagnosis (`experiments/exploratory/COMPARATORS/README.md`) shows
   DBSCAN sets GaMMA's recall more than any tuned parameter (0.00 to 0.93 on one station list as `min_samples` goes
   from 20 to 3). The space adds `dbscan_eps` log-uniform in [3, 20] s and `dbscan_min_samples` in {3, ..., 20}
   (ranges holding Table S3 of Puente et al., 7 s and 20, and the R0/R1 values), so GaMMA tunes four associator
   parameters, as PyOcto does. The method stays BGMM (amendment 3); seeds, objective and partition are unchanged.
   Criterion: an equal number of tuned associator parameters, each covering the published settings, not any result.
2. GaMMA is tuned with the 60 trials of item 1 in a new ledger, `tuning_ledger_a4.csv` (`ledger.require_a4` refuses
   any other); its best is frozen as `frozen/phasenet+gamma_a4.json` and is GaMMA's comparator. The amendment-3 run
   (`tuning_ledger_a3.csv`) was stopped on the owner's decision of 4 November 2026; its rows are kept, not frozen and
   not used. The registered GaMMA rows stay provisional as in amendment 3.
3. Budget (CR-07): 60 trials for each of GaMMA and PyOcto, four associator parameters each.

Disclosure: the registered GaMMA and PyOcto objectives, the gate results and the G3a DBSCAN diagnosis were known
when this was written; none has been read on atlas data. The amendment-3 run was stopped at 01:56Z on 4 November 2026
after 3 trials (0, 1, 2; objectives 0.1811, 0.1330, 0.2115, partition b60d99b3d0bbbbfa); its ledger, 3 rows,
SHA-256 8c1133f2..., stays on the device, not frozen and not used.
The change widens GaMMA's search and cannot be chosen to lower its result.
Freeze: `ttmt.associate.space`, `ttmt.associate.gamma_assoc`, `ttmt.associate.ledger`, `ttmt.associate.tune` and their
tests in `tests/test_associate.py`; environment `ttmt-gpu` unchanged.

## Amendment 5 (EQNet2 and HARPA; to be anchored as `reg/ATLAS-0/amendment-5`, before any of their tuning trials)
Task ATLAS-0, amendment 5 (16 November 2026; owner approval 15 November 2026, "verifica y apruebo todo lo que haya que
hacer"), written before any EQNet2 or HARPA configuration was tried on any partition.
The registered text, amendments 1 to 4 and every ledger are kept unchanged; these items add to them.
1. Comparator set. Two methods join the core set:
   - EQNet2: AI4EPS/EQNet, branch develop, commit 40a48ed1d9e8bc53fe7283c9c96bb8be535c3395 (14 October 2026), with the weights of the AI4EPS/models
     release "EQNet2-v0": the comparator uses `eqnet_base_noprompt_v0.pth` (192,090,382 B, SHA-256
     1547df1b83961729c9ee35796fbcc3514d6f74c99fc789c4b591f58256d255a1, epoch 32, `add_prompt=False`, the README's
     `--no-prompt` setting; swin2 + upernet2, 15,967,129 parameters). The other three files of the release are
     recorded by hash only in `environments/gpu_weights.sha256`; arXiv 2610.17404.
     The released EQNet code (7dd24ed) cannot run the 2022 model (`environments/DEVIATIONS.md`), so EQNet2 takes
     EQNet's place in the set.
   - HARPA: DaDaCheng/phase_association, commit 7adf66667eee66a2d5e34ceb47df584dba8ad1d2 (Shi et al., Nat. Commun. 17, 8140, 2026), on PhaseNet picks
     with the common PHASENET picker space.
   Adding comparators can only make the intersection-union rule of ADR-0008, item 6, harder to meet; it is not chosen
   on any result.
2. Search spaces (`ttmt.associate.space`), under amendment 1, item 1 (no fixed minimum time of 1 s or more between
   output events in regime T):
   - EQNet2: `wf_threshold` uniform in [0.05, 0.7], the EQNet range of the card; the minimum interval between events
     `wf_min_interevent` log-uniform in [0.1, 5] s, used for both of EQNet2's fixed intervals: the per-station minimum
     peak distance (published 2.56 s) and the origin-time bin of its clustering (`DT`, published 2 s); both under a new key `EQNET2`,
     leaving the 2022 `EQNET` entry unchanged; as `tint` of REAL and `min_interevent_time` of PyOcto in amendment 1, because the
     published grouping of 2 s (`DT` in `metrics_continuous.py`) cannot output two events in T.
   - HARPA: `min_peak_pre_event` integer in [3, 8] (the range of every associator), `max_time_residual` uniform in
     [0.3, 2.0] s (the range of PyOcto's tolerance), `dbscan_eps` log-uniform in [3, 20] s (GaMMA's range after
     amendment 4). Fixed: the common 1-D velocity model, P and S picks, ncpu 1, seed 42 and the "fast" schedule of
     the HARPA README (1,000 + 1,000 SGLD steps), as set in `COMPARATORS/README.md`, section "Comparators added after
     registration 1".
   Criterion: each range holds the published default and reuses a range already registered for another method; no
   range was chosen on a result.
3. Ledger and budget (CR-07). Each method gets 60 trials from `seeds.tuning_seeds(60)` over the space of item 2,
   scored on the tuning partition of amendment 1, item 4, with the objective of amendment 1, item 2. Every trial goes
   to a new ledger, `tuning_ledger_a5.csv` (the ledger module refuses any other for these methods), whose SHA-256
   enters the freeze; the best trial of each method is frozen in `experiments/exploratory/COMPARATORS/frozen/`.
4. CR-22. PhaseNet+HARPA adds no picker and no weights. It uses PhaseNet of SeisBench 0.12.6 with the common space
   (`original` or `instance`, SHA-256 in `environments/gpu_weights.sha256`), whose provenance and known overlap
   (`instance`: Italy 2005-2020, Alto Tiberina 2010 included) are declared in `ttmt.associate.provenance` and
   amendment 1, item 3. EQNet2 is end to end, and its internal picker is not replaced. The EQNet2-v0 weights are trained on
   the NCEDC subset of CEED through 2022, with NCEDC 2023 held out (arXiv 2610.17404, Section 2.4; about 325,000
   events). That is no declared overlap with Ridgecrest 2019, Hi-net 2012 or Alto Tiberina 2010
   (`provenance.overlaps` is empty for all four). Two caveats are declared. (a) Only Section 2.4 names the subset;
   the introduction says "California Earthquake Event Dataset" without one, so the absence of SCEDC data from training
   rests on that section. (b) Ridgecrest, 4 to 10 July 2019, is the authors' own continuous test case (Section 3.2).
   A design tuned while looking at it would favour EQNet2, not the model, so EQNet2's Ridgecrest results carry a
   "competitor's test set" flag.

Disclosure: the tuned objectives of PyOcto (best 0.2589) and GaMMA amendment 4 (best 0.2356) were known when this was
written. EQNet2 was smoke-tested on CPU with random weights and on the laptop with synthetic noise only; no EQNet2 or HARPA output has been read on
any partition.
Freeze, in two stages.
- At the tag: `ttmt.associate.space` (with `HARPA`), `ttmt.associate.ledger` (`LEDGER_A5`, `ADDED_METHODS`),
  `ttmt.associate.tune`, `ttmt.associate.harpa_assoc`, `ttmt.associate.provenance` and their tests in
  `tests/test_associate.py`; environment `ttmt-gpu` with HARPA 7adf666 and EQNet develop 40a48ed1 installed as
  recorded in `environments/DEVIATIONS.md`. HARPA trials may start after the tag.
- Before the first EQNet2 trial: one commit that only adds the `EQNET2` key of item 2 (`wf_threshold`,
  `wf_min_interevent`, ranges as written), the EQNet2 adapter (records to the input of `predict.py`, EQNet2's own
  peak distance and clustering `DT` both set to `wf_min_interevent`) and their tests, and changes nothing frozen at the tag. That commit is
  independently reviewed and its hash is recorded below this amendment as an erratum line before any EQNet2 trial
  runs.
Amendment 5, erratum (16 November 2026; second freeze stage, recorded after the tag and before any EQNet2 trial). The EQNet2 commit is merge
commit a080a66ea1dae21a0f95d9345024e8e62b205c28 on main (PR #62, independently reviewed at 2a733a7). Its diff
against its first parent 9e074d2 is the reviewed change only: `src/ttmt/associate/eqnet2_assoc.py` (new), the
`EQNET2` key in `ttmt.associate.space`, the `eqnet2` STATUS text in `ttmt.associate.pipeline`, tests in
`tests/test_associate.py` and the CHANGELOG; nothing frozen at the tag changes. One declared difference from the
published code: the adapter caps the candidate events per window at the top K = int(record length / 5), while
`metrics_continuous.py` (40a48ed1, lines 583, 590 and 605) takes K = int((t[-1] - t[0]) / 5) on the grid
t = arange(t0, t1, DT) over the span of candidate and pick times. EQNet2 trials may start after this line is merged.

Amendment 5, erratum 2 (17 November 2026; EQNet2 inputs, recorded before any EQNet2 trial; declares, changes no
registered criterion). The EQNet2 run script is `experiments/exploratory/COMPARATORS/eqnet2_stage1.py`, fixed by the
commit that merges PR #66 into main (its hash is added to this line by the next card change, before the first EQNet2
trial). It calls the adapter of a080a66 unchanged and writes to `tuning_ledger_a5.csv` through `ttmt.associate.tune.run`;
no file frozen at the amendment-6 tag changes. Its input choices, all fixed before any partition was read:
(a) windows: the adapter's 4096 samples (40.96 s at 100 Hz) with half overlap (hop 2048 samples), each output
sample (0.16 s) taken from the window in which it is most central; the published mseed command runs patches of up
to 360000 samples, so a 300 s tuning record would be one window; (b) components E, N, Z at 100 Hz, as the sets;
(c) amplitude in micrometres per second, as the published loader (m/s times 1e6), through one factor per dataset:
1e6 for the Ridgecrest sets, which are in m/s by a scalar sensitivity per channel (`stations.csv` "response",
flat band of the HH broadband sensors; the published loader removes the full response); the factor of the Hi-net
sets (counts) and its source (instrument sensitivity per station from the Hi-net channel table, or one shared value)
are recorded below this line before any Hi-net record enters stage 1; (d) station longitude and latitude from the
frame by inverting `ttmt.datasets.Dataset.to_xy` about the dataset centre, depth the frame's z; (e) stations in the
published `--sort` order (three groups by `optimal_transport_clustering` of longitude and latitude, then lexsort
by group, longitude, latitude; more than 5 stations).
Amendment 5, erratum 2, hash (18 November 2026). The commit that merges PR #66 is
5880ff1756a898497070bffd1d7c9bde5a751437 on main. Its diff against its first parent 73cc0f6 is the reviewed change
only (independent review at 267e03b; the head 3034e18 adds main's PR #69 and nothing of its own):
`experiments/exploratory/COMPARATORS/eqnet2_stage1.py` (new), erratum 2 in this card, tests in
`tests/test_associate.py` and the CHANGELOG, 242 lines added and none removed. The Hi-net amplitude factor of item
(c) is still to be recorded. Every EQNet2 trial reads the whole tuning partition (Ridgecrest and Hi-net sets, the
data of the other comparators), so no EQNet2 trial starts before that factor line is merged.
Amendment 5, erratum 2, Hi-net factor (23 November 2026; item (c), recorded before any Hi-net record enters EQNet2
stage 1; measured, not read from any result). The Hi-net sets are not in counts: their source SAC files (Match&Locate2
example, `realdata/MatchLocate2/example/Trace/20120902`, 7 stations N.ATKH, INWH, NAZH, ONIH, THTH, TSTH, YNZH; `idep`
IVEL) are velocity in nm/s. Check on the device: one raw minute of Hi-net (network 0101, 2012-09-02 03:47 JST, HinetPy
0.13.0, win32 parsed in Python) and its channel table `01_01_20120902.euc.ch` (LSB 1.023e-7 V, gain 0 dB, sensitivity
156.5 to 181.8 V/(m/s) per channel), converted with each channel's own factor LSB / (S 10^(G/20)) times 1e9, match
the SAC at lag 0 on all 21 channels with transfer gain 1.000 and coherence 1.00 between 3 and 5 Hz. So the factor
from the sets' units to um/s is one shared value, 1e-3, for every Hi-net channel (`--scale hinet_2012=1e-3`).
Declared, changes no criterion: (1) the SAC are band-limited, not broadband (transfer 0.41 at 1.95 Hz, 0.50 at 8 Hz;
a zero-phase 4-pole 2-8 Hz band-pass of the converted counts reproduces them, correlation 0.998 median; the exact
filter is a fit, not documented in the source), so EQNet2, like every comparator and the model, reads Hi-net velocity
in about 2-8 Hz, while the published loader removes the full response; (2) the SAC times are JST (UTC+9), as is the
local catalogue they are scored against; (3) the SAC carry no sensor depth (`stdp`), so the frame depth of the 7
borehole stations is 0. Raw files stay on the device (NIED policy) and are not in the repository. EQNet2 trials may
start after this line is merged.

## Amendment 6 (station terms; to be anchored as `reg/ATLAS-0/amendment-6`)
Task ATLAS-0, amendment 6 (16 November 2026), written after the exploratory runs of T420-CEILING (PR #47) and of
ST-RETUNE (PR #53), and before any tuning trial with station terms. The registered text, amendments 1 to 5, every
ledger and every frozen configuration are kept unchanged; these items add to them.

1. Station terms as a fixed preprocessing step. For a network with an independent calibration set, static
   per-station, per-phase terms are subtracted from the picks before association
   (`ttmt.associate.pipeline.run_pipeline`, argument `terms`), the same file for every method of the comparator set
   and for the model.
   - Ridgecrest: SCSN analyst picks of 9 to 15 July 2019 (days 190-196) from the SCEDC public bucket, selection of
     `tools/fetch_scedc_phases.py` (type eq, M >= 1.5, box 35.45-36.15 N, 117.95-117.25 W): 3133 events, 135 102
     picks, SHA-256 of `events.csv` aa87e042b84b47ad8a998b09816401ae92dba57966a051cf895d97bc20a061ed and of
     `picks.csv` 90a2146a986958ba4e341436d398411220d9037272b8fbfe48ee323e5ad860ff. Estimator
     `ttmt.associate.station_terms.from_catalogue` against the frame's model (Hadley-Kanamori): pick weight >= 0.5,
     epicentral distance <= 60 km, |residual| < 3 s, at least 30 picks per term, median; a missing term takes the
     median of its phase. Terms file `experiments/exploratory/ST-RETUNE/terms_ridgecrest_2019.json`, SHA-256
     1ba1719e07a6193ca490009a7d488efba8469a881d7007bdd91a50360ab898bc (22 terms, 677 to 2627 picks each).
   - Hi-net: no independent calibration set is available; no terms for any method, the model included.
   - Alto Tiberina: no terms for any method, the model included (no calibration set was sought; it is not part of
     the tuning partition).
   A network gains terms later only by a further amendment, before any run on it.
2. Ledger and budget. 60 trials per method (PyOcto, GaMMA; HARPA under amendment 5) from `seeds.tuning_seeds(60)`
   over the registered spaces (amendments 1, 4 and 5), on the tuning partition of amendment 1, item 4, with the
   objective of amendment 1, item 2. Every trial goes to `tuning_ledger_a6.csv`; the ledger module refuses any other
   ledger for a trial with terms and refuses a trial without terms in that one (`ledger.require_ledger`). A smoke run
   of the first 3 trials of each method comes first; its rows stay in the ledger and count in the 60. The best trial
   of each method is frozen as `frozen/<method>_a6.json`, next to the existing frozen files, which stay.
   HARPA's trials with terms also go to `tuning_ledger_a6.csv`, and none may run before amendment 5 is anchored and
   its 60 trials without terms are in `tuning_ledger_a5.csv` (`ledger.require_ledger` refuses them until then).
3. Use against the model. Each comparator runs with whichever of its two frozen configurations (without terms, and
   with terms under this amendment) has the higher tuning objective; an exact tie keeps the configuration without
   terms. The choice for each comparator is fixed and recorded in the card before any read-partition run. This can
   only raise the bar of ADR-0008. The model has a single configuration: terms on wherever an independent set exists
   (item 1), off elsewhere. It is not chosen among options.
4. Reporting. Results are reported per network. On Hi-net no method is corrected, the misfit of the comparators'
   1-D model is large there (PyOcto with oracle picks reaches 0.50 isolated recall), and the model is built to
   tolerate timing misfit, so leaving Hi-net uncorrected favours the model structurally: an advantage on Hi-net alone
   is not claimed as a gain without this caveat.
5. One search. This retuning is run once. If neither PyOcto nor GaMMA gains at least 0.01 in the tuning objective
   over its frozen value, the result is recorded as negative and the line closes: no second search space, no other
   estimate of the terms and no further retuning with terms for the comparators.

Disclosure. Known when this was written: the tuned objectives of PyOcto (0.2589) and GaMMA amendment 4 (0.2356).
The exploratory results of T420-CEILING on the tuning partition: terms estimated from the injected sources failed
their acceptance criterion (Hi-net isolated recall with oracle picks 0.54, needed 0.85), and with PhaseNet picks no
estimate or tolerance tried raised PyOcto above its frozen recall in T. The ST-RETUNE checks at the frozen PyOcto
configuration: with the terms of 9 July alone, T 0.202 and C 0.328 against 0.206 and 0.311; with the terms of this
amendment, T 0.215 and C 0.348; so a result of "no change" for PyOcto is a likely outcome. Days 190-196 were the
development days of M2-GP (PR #46) and days 197-203 its confirmation days; that use was for the model's own station
terms and involved no comparator. The M2-GP fetch of 9 November held 3095 events and 133 952 picks; the bucket has
since gained 38 events, and the hashes of item 1 fix the set used here. The three selection values (weight >= 0.5,
distance <= 60 km, at least 30 picks) were set when the one-day check was written, before any association result
with catalogue terms existed; no other values were tried, and the repository cannot prove the order because they
entered in the same commit as that check. The S term of TOW2 (-0.33 s, 677 picks) is the median of two groups of
residuals (about -0.54 s, 439 picks, and +0.77 s, 238 picks), so it is not a static delay; it is kept because the
rule was fixed before it was seen, and it is 1 of 22 terms.

Freeze: `ttmt.associate.station_terms`, `ttmt.associate.pipeline`, `ttmt.associate.ledger`, `ttmt.associate.tune`,
`experiments/exploratory/COMPARATORS/tune_cli.py`, the terms file of item 1 and their tests
(`tests/test_associate.py`, `tests/test_detectability.py`); environment as amendment 4.

Owner approval. On 14 November 2026 the owner approved retuning the comparators with station terms under an
amendment ("apruebo todo lo demás"). On 15 November 2026 (09:17 Bogotá) the owner approved the pending steps,
which the project coordinator reads as approval of this amendment: "verifica y apruebo todo lo que haya que
hacer". The anchoring and the tag remain the owner's own actions.

Choice under amendment 6, item 3 (17 November 2026, from `results/st_retune/retune_a6.json`; recorded before any
read-partition run). PyOcto: configuration with terms, `frozen/phasenet+pyocto_a6.json` (trial 57, objective 0.2814
against 0.2589 without terms). GaMMA: configuration with terms, `frozen/phasenet+gamma_a6.json` (trial 46, objective
0.2838 against 0.2356 under amendment 4). Item 5: both gain at least 0.01, so the line of station terms for the
comparators stays open. Terms apply to Ridgecrest only (item 1); Hi-net and Alto Tiberina run without terms for every
method.

HARPA under amendment 6 (25 December 2026). Ledger `tuning_ledger_a6.csv`. Trials 0-2 are the smoke of 7 December
2026, run at a10e0af, HARPA 7adf666, environment `ttmt-gpu`: trial 0 ok (objective 0.1890), trial 1 ok (0.1179), trial 2
error ("ValueError: min() iterable argument is empty"). Trials 3-59 run at 0d49579 (branch
`claude/project-thread-y1s6fd`, PR #92), started 25 December 2026, 21:45 UTC on the laptop; the code column of each row
says which. 0d49579 changes only the error path of `ttmt.associate.harpa_assoc`: HARPA 0.1.0 fails in
`utils.reindex_picks_and_events` when no slice associates an event, and the wrapper now returns no detections there.
Trials that return events take the same path in both commits, so trials 0 and 1 are kept. Trial 2 stays in the ledger
as an error and spends its place in the budget, as item 2 says. Re-running it under 0d49579 would be a deviation that
needs the owner's approval (rules 14 and 20). Until then, the same configuration is run under 0d49579 into a separate
check ledger (`ATLAS-0/harpa_a6_trial2_check.csv`: rows 0 and 1 copied from the smoke, row 2 new; not read by any rule), so the cost of the defect is
measured. Result (25 December 2026, 22:04 UTC, 1112 s, code 0d49579): objective 0.0098 (recall T 0.000, C 0.020, n 223 and 305), far below the best of a5 (0.188) and of the a6 smoke (0.189), so the defect did not change which configuration is best in a5 or in a6 so far. The same defect cost trial 2 of `tuning_ledger_a5.csv` (17 November
2026, same configuration: `as_min_picks` 7, `pk_threshold` 0.27). That error was not diagnosed when HARPA a5 was frozen
(objective 0.188, 59 successful trials of 60), and it stays an error there.

Pause of the HARPA a6 run (25 December 2026; owner's approval in the thread at 22:15 UTC: "Sí estoy de acuerdo para
usar ARPA entre ensayos y relanzarlo después"). The run was stopped at 22:34:38 UTC, one second after trial 3 wrote
its row (objective 0.1111, 1819 s); trial 4 had just started and wrote nothing. It was relaunched at 22:35:02 UTC
at 0d49579 and resumed at trial 4: no row lost or duplicated (rows 0-3 present once). Overlap: because amendment 7b
stopped after 18 s (wiring control (ii)), the relaunch came while GCAL (#93) was still running; GCAL used the CPU from
22:35:10 to 22:36:46 UTC, inside trial 4. The objective of a trial does not depend on timing (seeded, serial HARPA), so
only the wall_s of trial 4 is affected, by at most about 100 s; it is reported as such and not used for any rule.
Second pause (same approval), for amendment 7b attempt 2 (#89, 116e414): stopped at 22:58:57 UTC, one second after
trial 4 wrote its row (objective 0.0595, 1430 s); relaunched at 23:08:40 UTC at 0d49579, after every job of the gap had
ended, resuming at trial 5 (rows 0-4 present once). No overlap.

HARPA a6 run complete (27 December 2026, 07:57:52 UTC; recorded 1 January 2027). `tuning_ledger_a6.csv` holds 60
HARPA rows, trials 0-59, each once: 59 ok, trial 2 an error (kept as an error, amendment 6; its cost was measured in
`harpa_a6_trial2_check.csv`, above). Rows 0-2 are the smoke of 7 December at a10e0afd5f14; rows 3-59 ran at
0d495793cc0e (which changes only the error path of the wrapper). Environment `ttmt-gpu terms:ridgecrest:1ba1719e07a6`
and partition b60d99b3d0bbbbfa on every row. Mixing the two codes was checked before the ledger was committed: trial 0
was run again at 0d49579 into a separate ledger (`ATLAS-0/harpa_a6_trial0_repeat.csv`, 27 December, 07:59-08:30 UTC,
src clean, not read by any rule) and gave objective 0.18900977725501727 against 0.18901 in the ledger (the check
registered on 25 December: equal to 0.1890098 within 1e-6; difference about 2e-8). Best trial 49, objective 0.2129
(recall T 0.157, C 0.269), frozen as `COMPARATORS/frozen/phasenet+harpa_a6.json` (ledger sha256 71e5fa7a...). The
frozen files of PyOcto and GaMMA a6 keep the ledger hash of 17 November (a0ace05f...): appending the HARPA rows changed
the file's hash but not one of their rows (the non-HARPA rows are byte-identical to those on main before this change).
Which of `phasenet+harpa_a5.json` and `phasenet+harpa_a6.json` enters the read partition follows amendment 6, item 3,
and is not decided here.

Stops of the run after the two pauses above, all at 0d49579, each after a trial had written its row and before the next
one wrote anything (no row lost or duplicated; the resume script skips trials already in the ledger). The objective of
a trial does not depend on timing (seeded, serial HARPA), so only `wall_s` can be affected; `wall_s` is reported and not
used by any rule.
- Interruption 1: process gone during trial 7 (session pause, about 00:10 UTC 26 December) after trial 6 (00:00:04
  UTC); relaunched 04:27:10 UTC. Before the relaunch GCAL select2 (06b967b) and `eqnet2_frame_check` (adaed33) ran.
- Pause 4: 05:57:13-06:07:14 UTC 26 December, after trial 10, amendment 7b attempt 3 (0a45b12).
- Interruption 2: process gone after trial 20 (10:20:58 UTC); relaunched 11:27:16 UTC from trial 21.
- Pauses 5-12 (26 December), after trials 34, 35, 36, 37, 38, 42, 43, 44: GCAL d10 (a5e376d) 17:32:11-17:36:34;
  Hi-net confirm_ext smoke 1 (09b4d16) 18:03:29-18:03:34; smoke 2 (da5f164) 18:33:14-18:33:57; Hi-net unit probe 1
  (2f06fd0) 19:05:02-19:05:08; amendment 7b attempt 4 (afd4168) 19:39:29-19:51:35; unit probe 2 (87fd090)
  22:25:11-22:25:18; smoke 3 (5aa5ae5) 22:52:44-22:53:31; smoke 4 (2d090ff) 23:46:44-23:47:52.
- Pauses 13-16 (27 December), after trials 49, 51, 52, 53: smoke 5 (59dbd03) 03:06:30-03:07:54; Hi-net real reading
  (8ceede9) 03:55:57-04:09:55; V6 Hi-net attempt 1 (52f74730) 04:40:18-04:40:25; Hi-net drop-one (b21689f)
  05:05:26-05:35:57.
- Concurrent load (not a stop): the TOW2 retune of the comparators ran on the CPU (nice 19, 2 threads) from 18:52 to
  21:53 UTC on 26 December, during trials 37-41, and another thread's Hi-net download ran in the same period. `wall_s`
  of trials 40 and 41 (2791 s, 3148 s) and of trials 44-47 (2314-3185 s) is above the 1134-2054 s of the other trials;
  the causes of the second group were not identified.

## Amendment 7 (draft, 7 December 2026; needs the owner's approval before any run; to be anchored as `reg/ATLAS-0/amendment-7`)
EQNet2 signal check: noise reference. Written after the stage-1 run of 6 December 2026, whose check could not be
evaluated in Ridgecrest, and before any EQNet2 score on a noise-only block has been computed or read.

What failed. The positive signal check of the laptop runbook (`comparadores-corridas/corridas-portatil-eqnet2-harpa.md`,
step 1; script `COMPARATORS/eqnet2_signal_check.py`) takes noise windows of 10 s more than 30 s from every true
origin inside the tune records. Ridgecrest has none (0 windows in 10 records; largest gap between origins 38.5-43.3
s), and Hi-net has exactly one per record, the record's last 10 s (`COMPARATORS/eqnet2_signal_gaps_out.txt`). The
rule cannot be read in Ridgecrest and rests on 10 edge windows in Hi-net. Stage 2 was not run.

Change (replaces the noise side of that check for both sets; the near side, the stop rule and everything else stay):
1. Noise reference: the real noise block each set's tune realisations are built on (Ridgecrest `noise_02100.0.npz`,
   Hi-net `noise_00000.0.npz`; 300 s each, tune partition, no injection), scored by EQNet2 with the stage-1
   checkpoint, scale, station order and frame. No read-partition block and no new data are touched.
2. Noise statistic: the largest score over the whole block (stations and samples), that is, the maximum over its 30
   non-overlapping 10 s windows. It follows the structure of the recorded rule (largest score over the noise windows
   of a record, then the median over records) and is at least as strict: all tune records of a set share the one
   block, each record's noise windows would be a part of it, so their median over records cannot exceed the block's
   maximum; it is also at least as strict as any per-window summary.
   The set passes if the near statistic of the recorded check (median over the 10 tune records of the largest score
   within +-3 s of a true origin: Ridgecrest 0.940, Hi-net 0.904) exceeds it. Script
   `COMPARATORS/eqnet2_signal_noiseblock.py`, exit 1 if a set does not pass.
   (Changed on 7 December 2026 after the independent review of PR #89, before any run: the first draft used the
   median of the window maxima, which is easier to pass than the recorded rule.)
3. Descriptive, not in the rule: the median and the 95th percentile of the window maxima and the share of windows
   above the near statistic. The noise blocks are real continuous data and may hold small uncatalogued events, which
   can only raise the noise side; if the check fails for that reason it is reported as failed and the owner decides
   (no change of the statistic after the run).
4. Controls (rule 40): positive, the near statistic of the injected records (recorded); negative, the noise block
   itself, whose largest score must stay below the near statistic for the check to pass; wiring, the script
   refuses a set without `--scale`.

Alternatives considered. (a) Continuous data before the 2019 sequence at the same stations: a new download, other
noise conditions and a new data-use entry, for the same question. (b) Shorter guard (for example 10 s from every
origin): a looser rule chosen after seeing the gaps. (c) Dropping the check: no positive control of the signal.
The noise block is the same noise the records carry, at no data cost; it is the simplest choice that keeps the rule.

Approval: given by the owner on 7 December 2026, 01:37 UTC, in the project chat, in his words: "Apruebo la enmienda
7. Pero no. eh, si alguna cosa retomamos la original, pero pues todo depende." (He may return to the original rule
depending on the outcome; that is his decision.) The run follows.

Result of amendment 7 (7 December 2026, 01:38 UTC; `COMPARATORS/eqnet2_signal_noiseblock_out.txt` and `.json`).
**Fails in both sets**, as registered: Ridgecrest near 0.940 against block maximum 0.957; Hi-net near 0.904 against
0.938 (30 windows each; descriptive: window-maximum median 0.883 and 0.723, q95 0.943 and 0.928, share of windows
above near 0.17 and 0.23). The wiring control (no `--scale` is refused) passes. Stage 2 of EQNet2 is not run.
Rule 39 audit, second correction after the review of 1f745fd (7 December 2026); it replaces the paragraph written
after the review of e11177a.
(a) `COMPARATORS/eqnet2_noiseblock_audit.py` (`_out.txt`): record and noise block agree exactly only far from
injected events (Hi-net windows 27-29); elsewhere, even more than 5 s from every origin, they differ by up to 0.54
(Ridgecrest) and 0.44 (Hi-net), and the full record lowers far windows (Hi-net median 0.723 on the block, 0.504 on the
record). EQNet2 scores 41 s windows with moving normalisation, so a window's score depends on what else is in its
input. "Scoring is consistent" (e11177a) is withdrawn.
(b) Caveat, for this amendment and for any isolated noise reference (option A included): the near statistic is
computed in the record's context (many injected events, which change the scores around them) and is compared with a
reference scored in isolation. The bias of that comparison has unknown sign and size: in the record the real block's
far windows go down (above), while injected signals on Gaussian noise push far windows up in Ridgecrest (median 0.502
against 0.091 without them, 2 windows) and leave them unchanged in Hi-net (0.065 against 0.062, 5 windows).
(c) Known-truth control `COMPARATORS/eqnet2_context_control.py` (`_out.txt`; first tune record of each set, seed
20261207). Gaussian noise uses the robust sd (1.4826 MAD) of the block: the plain sd, used in the first run
(`_plainsd_out.txt`), is inflated by the block's events (Hi-net: 62 times the robust sd), and there the Hi-net event
was 1.6 times the noise sd and invisible; with the robust sd it is 101 times (Ridgecrest 152). Results, Ridgecrest /
Hi-net: Gaussian noise alone, window-maximum median 0.098 / 0.068 (max 0.467 / 0.482), the same at 100 times the
amplitude; the chosen event alone 0.960 / 0.949 in its window and 0.036 elsewhere; on the Gaussian noise 0.955 /
0.932; with every other injected signal of the record on the same noise 0.955 / 0.931, so this event's own score does
not depend on the context; the noise block alone 0.883 / 0.723. The chosen events are the targets farthest from any
other origin, which is 8.3 s (Ridgecrest) and 1.4 s (Hi-net): no target is isolated. Catalogued events inside the
blocks, printed: 8 (2100-2400 s) and 14 (0-300 s), all true origins of the records.
Reading: EQNet2 separates an event from Gaussian noise at the blocks' noise floor, an event's own score is stable
against context, and the high scores of the noise blocks come from their content (catalogued and probably
uncatalogued events), not from amplitude scaling. Context dependence affects the windows without events and is not
small. Not shown: the split of the blocks' high scores between uncatalogued events and non-Gaussian noise.
Process error: the premise of the amendment (an earthquake-free block) was not measured before it was written.

Proposal for the owner, amendment 7b (draft; revised after the reviews of 98e28be and 33a4bcc; nothing run with it but the wiring
check of the rebuild). A reference in the same context, counterfactual per target.
1. Statistic. For every injected target e of the 10 + 10 tune records: near_e = largest EQNet2 score (over stations)
   within +-3 s of e's origin on the record; ref_e = the same on the counterfactual record without e's own signal
   (record - s_e), scored the same way. d_e = near_e - ref_e. Script `COMPARATORS/eqnet2_same_context.py`.
2. Rebuild of s_e. The set's injection is re-run with the anchored seed of each realisation and the inputs of
   `tools/build_semisynth.py`, capturing each event's scaled waveform. Wiring control (i), run on 2 records per set (`COMPARATORS/eqnet2_same_context_wiring_out.txt`):
   the rebuilt waveforms sum to the stored signal within a relative max error of 3.0e-8 to 5.0e-8 and the origin
   times agree exactly (threshold 1e-5, else the run stops). Wiring control (ii), at run time: the record re-scored
   by the script against the stage-1 scores (max absolute difference printed; must be <= 1e-4).
3. Rule, per set (rule 36, three outcomes, fixed before the run; revised after the review of 33a4bcc). Bootstrap of
   the median of d_e by record (10 000 resamples, seed 20261207), over the targets of item 4.
   - Validity (not renegotiable after the run): the 2.5th percentile is > 1e-4 (EQNet2 responds to the injected
     signal; 1e-4 is the float32 tolerance of wiring control (ii)).
   - Goal (ambition): the median of d_e is >= 0.10.
   - **pass**: validity and goal. **near, useful effect**: validity without goal; the report gives the median and its
     interval and the owner decides whether EQNet2 is read as fed correctly. **fail**: no validity.
   - Descriptive, printed with the result: median of ref_e per set, headroom 0.96 - ref_e and relative effect
     d_e / (0.96 - ref_e) where the headroom is > 0.01 (0.96 = largest score of an event alone in the context
     control). The relative effect is a hypothesis of the reviewer, not part of the rule.
   Why 0.10 is only a goal, and figures already seen (rule 14). The first draft (a9be0a2) set median >= 0.10 as the
   pass rule, justified by a gap of about 0.5 between Gaussian noise at the blocks' floor (window-maximum median
   0.07-0.10, maximum up to 0.48) and an injected event alone (0.95-0.96). That gap is the wrong floor: the reference
   here is the real block plus the other injected events, not Gaussian noise. The context control (item (c) above),
   seen before this rule was written, already gives a one-record proxy of d_e: in the chosen event's window the score
   with the event on the block against the block alone is 0.954 against 0.923 in Ridgecrest (d about +0.031) and
   0.828 against 0.876 in Hi-net (d about -0.048); the block's window-maximum median is 0.883 and 0.723, and no score
   seen in any condition exceeds 0.960. In Ridgecrest the headroom above a typical reference is about 0.08, so a
   median of 0.10 may be out of reach by the ceiling of the score, whatever EQNet2 does; 0.10 would measure the
   ceiling. Change: 0.10 goes from the pass rule to the goal, and "responds" (bound > 1e-4) becomes the validity rule
   that the first draft offered the owner as an alternative. The change is declared here after those figures were
   seen and needs the owner's approval with the rest of 7b.
4. Targets near catalogued events. Targets within +-3 s of a catalogued event of the block are excluded from the rule
   (a real event in the same window makes ref_e high by construction) and reported with the statistic including
   them, descriptive. Counted before any score: Ridgecrest 5 of 118 targets, Hi-net 56 of 111 (the rule uses 113 and
   55). Trace (rule 17): `COMPARATORS/eqnet2_same_context.py --only-wiring` at 3a46f3a on the laptop, output
   `COMPARATORS/eqnet2_same_context_counts_out.txt` (scores nothing), confirms both counts and the wiring control (i)
   on all 10 + 10 records (rebuild relative max error <= 5.75e-8, origin times identical). Every record still
   contributes: Ridgecrest 9-14 targets used per record, Hi-net 3-7.
5. Controls (rule 40), with the same counterfactual. Positive: all injected signals on Gaussian noise at the block's
   robust sd (1.4826 MAD, seed 20261207); near and ref as in item 1 (must pass the same rule). Negative: near and ref
   read at the target's time shifted by 150 s, circularly within the 300 s record (t0 + ((t - t0 + 150) mod 300)),
   on the same two scored arrays; must give fail (bound <= 1e-4). The positive control must give pass. Known-truth check
   of the rule code, without data (`COMPARATORS/eqnet2_same_context_rule_check.py`, `_out.txt`): five synthetic cases,
   all classified as expected. If a control fails,
   the main result is not read.
6. Cost: about 2 inferences per target and 2 per record (about 500 of 1-2 s on the GPU), run after the HARPA trials
   or between them, never during a trial whose wall time enters a ledger.
The context caveat of (b) shrinks but does not vanish: ref_e keeps the other injected and real events, so the
comparison isolates e's own contribution, which is what the check asks.

Approval of amendment 7b: given by the owner on 25 December 2026, 21:55 UTC, in this thread, in his words: "de acuerdo
a mis reglas y a lo que te he dicho, obviamente sin ser exageradamente estricto, pero tampoco tan flexible, elige qué
se debe hacer en este caso. Y pues el 0.10 puede, es una probabilidad. Como bien lo dijiste, no está demostrado de que
no se pueda alcanzar. Así que intentemos alcanzarlo. Ya si no, pues hacemos lo que propones." Reading, fixed before
the run: the rule of item 3 stands as written (0.10 is the target to reach; it is not shown to be out of reach). The
decision for the near outcome is taken in advance by the owner: if a set gives near (bound > 1e-4, median < 0.10),
EQNet2 is read as fed correctly for that set, the report says that the goal of 0.10 is not met and gives the median
with its interval, and stage 2 goes on. fail stops stage 2 for that set and opens a rule-39 audit. If a control fails,
nothing is read.

Run of 7b at f46d9d0 (25 December 2026, 22:35 UTC, laptop; `COMPARATORS/eqnet2_same_context_out.txt`): **stopped by
wiring control (ii)** on the first record (max |diff| 1.15e-4 against the stage-1 scores, tolerance 1e-4), as
registered; not repeated, no statistic computed. Cause found in the code (rule 39), not yet measured: stage 1 casts
the record to float32 and then multiplies by the scale (float32 product under numpy 1.26), the 7b script multiplied
in float64 and then cast, so about a quarter of the input samples differ by one float32 unit (checked offline on random
data). Fix (implementation, the rule is unchanged): the 7b script uses the stage-1 cast order. Measurement that closes
it before any rerun, `COMPARATORS/eqnet2_score_repro.py` (first tune record of each set; stage-1 path twice, f46d9d0
path, deterministic cuDNN without TF32 twice; positive control S1 = S1, sensitivity reference: noise of 1e-2 robust sd added; a global rescaling is not used because EQNet2 normalises amplitude); its
reading is written in the script before the run. Only reading R-a (stage-1 path reproduces the stored scores within
1e-6, the f46d9d0 path does not) lets the 7b run go on, with tolerance and EPS unchanged at 1e-4; R-b (GPU
non-determinism) or any other reading stops, and a tolerance derived from the measured noise would be a declared
change for the owner.

Run of 7b, attempt 2 at 116e414 (25 December 2026, laptop; `COMPARATORS/eqnet2_score_repro_out.txt`,
`eqnet2_same_context_out.txt`, `.json`). Diagnostic: VERDICT R-a (stage-1 path reproduces the stored scores exactly,
repeat and deterministic differences 0; the f46d9d0 path differs by 1.1e-4 / 7.7e-5; sensitivity reference 1.9e-2 /
8.6e-2). Wiring control (ii) then 0 on all 20 records. **Controls fail, so nothing is read** as registered:
positive Ridgecrest -0.0012 [-0.0072, +0.0011] (fail), Hi-net +0.078 [+0.017, +0.168] (near, required pass);
negative 0 [0, 0] in both (fail, as required). The main statistic is not read and nothing is concluded about EQNet2;
stage 2 does not start.
Rule-39 audit (25 December 2026, from the stored rows, no new run). Hypothesis H, from the code: EQNet2's score is an
event-centre score per station in station time; the origin is peak time minus EQNet2's travel time tt (how stage 2
reads it, `eqnet2_assoc.candidates`). The signal check, amendment 7 and 7b all read the score within +-3 s of the true
origin in station time, which misses every station whose peak comes more than 3 s after the origin. Evidence in the
stored rows: for targets with no other target within 6 s, the positive control's d is -0.020 in Ridgecrest (n 22)
and +0.505 in Hi-net (n 25); Ridgecrest stations lie 16-44 km from the frame origin, Hi-net 12-30 km, so in Hi-net
the nearest stations peak within 3 s and in Ridgecrest almost none do. Not yet measured: the lag of the peaks and
the origin error of EQNet2's tt. `COMPARATORS/eqnet2_frame_check.py` measures them (revised after the review of cf6f1a9:
no target is isolated, so a peak search could catch a neighbour) on each target's own rebuilt waveform alone on
Gaussian noise, the first 3 targets of each record in time order (30 per set, one inference each; at least 20 per set
with finite reads, else the set is not read); its reading (H supported / refuted / unresolved) and controls are written in it before the run. If H is
supported, 7, 7b and the first signal check share an implementation error (wrong time frame), the failures stay
recorded as such, and the fix is to read the score in EQNet2's origin frame; the rule of 7b is not changed.
Process error: the statistic was written without checking how EQNet2 places its score in time, although the
adapter's docstring says it.

Result of the frame check (26 December 2026, laptop, run at adaed33; `COMPARATORS/eqnet2_frame_check_out.txt`):
**VERDICT H supported**. Each target alone on Gaussian noise, medians, Ridgecrest / Hi-net: station-time reading
(7b) 0.053 / 0.542; origin-frame reading 0.948 / 0.737; peak lag after the origin +7.73 / +6.01 s; origin error of
EQNet2's tt 0.10 / 1.24 s; shifted negative control 0.072 / 0.060 (passes). Self-test passes. Implementation slip of
the check, declared: the manifests list each record more than once, so each of the 30 targets per set was scored 3
times (Ridgecrest) or 2 times (Hi-net) on independent noise draws; n 90 / 60 are draws, the distinct targets are 30 per
set, above the minimum of 20, and every median clears its threshold by a wide margin, so the verdict stands.
Scope of the error (rule 19). Affected, all reading EQNet2's score at the origin in station time: (1) the first signal
check (`eqnet2_signal_check.py`, 6 December): Hi-net "passes" and Ridgecrest "near 0.940" rest on the wrong frame; in
records this dense the +-3 s station-time window mostly catches the arrivals of earlier neighbours, so the pass is
withdrawn as evidence (it is not shown false either); its noise windows (> 30 s from every origin) are not affected,
since peaks come at most about 15 s after an origin. (2) Amendment 7: the near statistic is the same; its failure
stays recorded, now with two causes (catalogued events in the block, wrong frame). (3) Amendment 7b attempts 1 and
2: recorded as stopped and not read. (4) The context control's event-window figures (0.955 / 0.932) used 10 s
windows in station time, wide enough to hold the peak; they stand, but the "near" proxy of +0.031 / -0.048 quoted in
item 3 is a station-time figure and is not evidence on the origin-frame d. Not affected: EQNet2 as a comparator.
Stage 2 (`eqnet2_assoc.candidates`) places each candidate at peak time - tt, the origin frame; no EQNet2 tuning
trial has been run (no EQNet2 row in any ATLAS-0 ledger), so no ledger or comparator figure carries the error.
Fix (implementation; the rule, goal and controls of 7b are unchanged): `eqnet2_assoc.near_origin_max` (one source,
the frame of stage 2) and `eqnet2_same_context.near_max` reads through it; test
`tests/test_associate.py::test_eqnet2_signal_reads_score_in_origin_frame` passes with the fix and fails with the
code of attempt 2.
Attempt 3 of 7b, declared before it is run (rule 14). Two attempts were seen: attempt 1 stopped before any statistic,
attempt 2 printed the main statistic in station time (Ridgecrest -0.040, Hi-net -0.012, descriptive, not read
because a control failed). Attempt 3 measures a different quantity (origin frame) with the same rule, goal, controls,
seeds and targets; the figures of attempt 2 do not inform it and no criterion moves. It runs only with the owner's
go-ahead.
Go-ahead: given by the owner on 26 December 2026, 05:36 UTC, on a decision card ("¿Corremos el intento 3 de la
enmienda 7b de EQNet2?"), option "Sí, entre dos ensayos de HARPA": run between two HARPA trials, never during one.

Run of 7b, attempt 3 (26 December 2026, laptop at 0a45b12; `COMPARATORS/eqnet2_same_context_attempt3_out.txt`,
`.json`). Wiring controls pass. **Positive control fails in both sets, so nothing is read**, as registered:
positive Ridgecrest +0.0024 [+0.0007, +0.0078] (near, pass required), Hi-net -0.0016 [-0.018, +0.010] (fail);
negative 0 [0, 0] (fail, as required). The main statistic is not read and stage 2 does not start.
Rule-39 reading (descriptive, stored rows; `COMPARATORS/eqnet2_attempt3_strata.py`, `_out.txt`). Probable cause (a
hypothesis until a counterfactual that removes every target within +-3 s confirms it): a design defect of the 7b
statistic, not of EQNet2 or of the code. The targets are, by construction of the sets, members of
close pairs: 96 of 118 (Ridgecrest) and 86 of 111 (Hi-net) have another target within 3 s. The counterfactual removes
only e, so e's partner stays and its origin estimate falls inside the same +-3 s, and ref_e stays as high as near_e:
positive-control d is +0.000 / -0.001 for targets with a partner within 1 s and -0.002 / -0.001 within 1-3 s. For
targets with no other target within 6 s it is +0.858 (n 22) and +0.557 (n 25): EQNet2 responds strongly to a target with
no other target within 6 s (the rows hold neither non-target injected events nor catalogued ones), in line with the
frame check (0.948 / 0.737). The main
statistic on those targets is +0.538 (Ridgecrest) and +0.031 (Hi-net): a post hoc subset, a hypothesis, not a result.
What can be said: EQNet2 is fed correctly (units, channels, geometry, frame) by the frame check (known truth); the
7b statistic, as hypothesised above, cannot measure an event's own contribution when another target lies within the
reading window, which is
the regime this project studies. No negative about EQNet2 is recorded. Process error: the counterfactual was designed
without checking how many targets have a partner inside the reading window.

Decision of the owner (26 December 2026, 11:18 UTC, decision card "¿Cerramos el chequeo de señal de EQNet2 o hacemos
un intento 4?", option "Cerrar y pasar al ajuste (60)"). Declared change to a registered prerequisite (rule 14): the
signal check before stage 2 (first check, amendment 7, amendment 7b) is closed without a pass; its purpose, that
EQNet2 is fed correctly, is taken as shown by the frame check (known truth: each target alone on Gaussian noise read
in EQNet2's origin frame, 0.948 / 0.737; origin error of tt 0.10 / 1.24 s; units, channels, station order and
geometry as in stage 1). Not shown, and recorded as a risk: EQNet2's response on the real noise of the blocks (the
7b hypothesis subset suggests it is weak in Hi-net, +0.031, n 25). [Update 26 December 2026: attempt 4, run afterwards under rule 44,
PASSES in both sets; see its result below. The decision above stands; the check is no longer 'without a pass'.] Stage 2 (60 trials in `tuning_ledger_a5.csv`, as
in the runbook) runs when HARPA frees the laptop. If EQNet2's tuned recall in Hi-net is far below the other
comparators', its input on Hi-net is audited before that figure is used (rules 26 and 39). The cause of the 7b failure
stays a hypothesis; no attempt 4.

Attempt 4 of 7b, group counterfactual (declared 26 December 2026 before any run; rule 44). The owner's rule of 26
December 2026, 18:44 UTC ("de todas las tarjetas que me has entregado, en realidad siempre conviene probar todas ... a
excepción de las opciones que descartan de una"), relayed with his request to test the options set aside since 25
December, reopens the option of the card of 26 December not taken ("Intento 4 quitando el grupo"). It is added to the
60 tuning trials of EQNet2, not a substitute and not a gate on them.
- Change (rule 14, declared): ref_e is read on the record without every injected event, target or not, whose origin
  lies within +-3 s of e's origin (e included; `eqnet2_same_context.py --group`, `group_of`), instead of without e
  alone. Everything else is as registered for 7b: origin-frame reading (`near_origin_max`), targets near catalogued
  events excluded, rule (validity bound > 1e-4, goal median >= 0.10, pass / near / fail, near decided in advance by
  the owner), positive control on Gaussian noise with the same counterfactual (must pass), negative control shifted
  by 150 s (must fail), seeds, bootstrap by record. Seen before this was written: attempts 1-3 and the descriptive
  subset of attempt 3 (targets with no other target within 6 s: positive d +0.858 / +0.557, main d +0.538 / +0.031).
- What it can conclude: whether EQNet2's score responds to the presence of an event group (a pair at 0.1-3 s counts
  as one group), which is the unit EQNet2 detects; not the contribution of one member of a pair. Limit: an injected
  event 3-4.5 s away stays in the counterfactual and its origin estimate can fall inside +-3 s (origin error of tt
  0.10 / 1.24 s, frame check), which biases d toward 0; the group size per target is printed.
- Power: n 113 / 55 targets in 10 records each; with the isolated-subset effect (+0.5 to +0.9 on Gaussian noise) the
  positive control has ample margin; on the real blocks the main statistic is open (Hi-net subset +0.031).
- Cost: about 500 inferences of 1-2 s on the laptop GPU (about 10 min), in a gap between HARPA trials, after the work
  that leads to P1. Known-truth test of `group_of` in `tests/test_associate.py`.
- The original demand, reported and not lowered (rule 44 audit, 26 December 2026, row 7: moving 0.10 from rule to
  goal lowered the yardstick after the context control was seen). The output also gives, per set, (i) the original
  rule of a9be0a2 (pass if median d >= 0.10 and bootstrap bound > 0, else fail) for the main statistic and both
  controls, with the median and interval; (ii) a relative measure with the same demand: r_e = d_e / (0.96 - ref_e)
  over targets with headroom >= 0.10, pass if median r >= 0.20 and bound > 1e-4, labelled "relative measure, not
  equivalent to 0.10": it is laxer where the headroom is small and stricter where it is large, and 0.20 restates the
  original demand on the mean gap (0.10 was a fifth of a gap of about 0.5, item 3) after the ceiling was seen (rule
  14); next to it, the ratio of sums sum(d) / sum(0.96 - ref) and the median absolute d of the targets that pass r,
  so the owner sees whether passing r is a real effect or saturation (review of efab7a3);
  (iii) the number of targets whose headroom 0.96 - ref_e is below 0.10, where the absolute 0.10 cannot be reached
  by construction. If (i) fails while (ii) passes and (iii) is large, the ceiling is shown by the run itself rather
  than assumed; if (ii) fails too, the demand is not met and the report says so. The positive control must pass (ii)
  as well. These are reported next to the registered outcome; which one stands is the owner's decision with the
  figures in front of him (rules 14, 36 and 44). Bootstraps of (ii) use seed 20261208, so every figure of the
  registered outcome is unchanged.

Attempt 4 of 7b, result (run on the laptop at afd4168, output ba864ef:
`experiments/exploratory/COMPARATORS/eqnet2_same_context_attempt4_out.{json,txt}`, exit 0). Read by the rule above,
unchanged. Controls hold in both sets (positive passes, negative median 0.0 [0.0, 0.0] fails as it must), so the main
statistic is read.
- Ridgecrest (n 113 used of 118, 5 near catalogue): main median d 0.549 [0.530, 0.578] -> PASS (validity bound >
  1e-4 and goal 0.10 met). Positive 0.865 [0.844, 0.880].
- Hi-net (n 55 used of 111, 56 near catalogue): main median d 0.133 [0.049, 0.376] -> PASS (bound 0.049 > 1e-4,
  median 0.133 >= 0.10). Positive 0.773 [0.689, 0.860]. The interval is wide and its lower end is below 0.10, so the
  goal is met by the median, not with margin.
- Original rule of a9be0a2 (i): main pass in both sets, positive pass, negative fail. Relative measure (ii), not
  equivalent to 0.10: Ridgecrest r 0.927 [0.899, 0.956] n 86 (ratio of sums 0.837, median |d| of passers 0.620),
  Hi-net r 0.352 [0.082, 0.751] n 52 (ratio of sums 0.327, median |d| of passers 0.463); both pass, and the absolute d
  of the passers is large, so passing r is not saturation. (iii) headroom below 0.10: Ridgecrest 27 of 113, Hi-net 3
  of 55.
- Descriptive, not part of the rule: with the near-catalogue targets kept, Hi-net median d 0.049 [0.009, 0.179]
  (below the goal) and Ridgecrest 0.541 [0.390, 0.560].
What this supports: EQNet2, read in the origin frame with the whole group removed, responds to injected events in
both networks; together with the frame check this closes the input-validity question that attempts 1-3 left open,
and the cause of attempt 3 (a partner within 3 s left in the counterfactual) is consistent with this result
(measured fact for the outcome; the mechanism stays a hypothesis because attempt 4 changed only that, not a
contrafactual on the same rows). What it does not support: the response of one event in the presence of its close
partner (the group is removed together), and anything on Hi-net near catalogued events. Limits stated before the
run still apply (events 3-4.5 s away remain; four attempts on the same targets, declared under rule 14). The owner's
decision of 26 December (signal check closed, 60 tuning trials) stands; this result removes the Hi-net
weak-response risk recorded then for the 55 Hi-net targets away from catalogued events; for the other 56 of 111
(half the set) the risk stays open, and P1 will have catalogued events nearby (review of bbe61b4, rule 22).

EQNet2 under amendment 5, stage 2 (run on the laptop at 84c0352, ledger rows in 53b1009; read 1 January 2027).
60 trials of `space.trials("eqnet2")` in `tuning_ledger_a5.csv` (trials 0-59 once each, all `ok`, code
84c035270cc0, env `ttmt-gpu`, partition b60d99b3d0bbbbfa, 0.4-0.5 s per trial on stored stage-1 scores). Controls of
the runbook: the negative (any other ledger refused) and the positive (seeds and parameters equal to
`space.trials`, max difference 0) hold. sha256 of the checkpoint, of both `tune_eqnet2.json` and of the 20 score
files are in `COMPARATORS/logs/eqnet2_a5.log` (no earlier hash existed for the score files; they are the baseline).
Registered step (item 3): the best trial is frozen, `COMPARATORS/frozen/eqnet2_a5.json` (ledger sha256 48834812...).
- Best: trial 5, objective 0.286143 (recall T 0.201794 of 223, recall C 0.370492 of 305); trial 15 ties at
  0.286143 and `ledger.best` keeps the lower trial, as written. Median of the 60: 0.2601; range 0.139-0.286.
- Boundary: `wf_threshold` 0.090 in [0.05, 0.7] and `wf_min_interevent` 1.81 s in [0.1, 5] s; neither is at an
  edge. The objective is flat in the threshold (Spearman -0.01) and rises with the interval (Spearman +0.87; best
  by tercile 0.239 / 0.281 / 0.286), with a plateau from about 1 s to 4.2 s (trials at 4.0-4.2 s give 0.278-0.281).
  That an interval above 1 s scores best, when regime T holds events less than 1 s apart, is a measured fact; why
  (merged pairs still hitting one target of the pair) is a hypothesis, checked by the per-regime numbers below.
- Not in the ledger, descriptive (`COMPARATORS/eqnet2_a5_read.py`, written before it is run; laptop CPU, minutes):
  bootstrap interval of the frozen trial, recall per network at the joint operating point and each network alone
  (Ridgecrest carries the "competitor's test set" flag, item 4), and the optimism of taking the best of 60
  (Efron's bootstrap estimate; reported as a figure of EQNet2 only, never set against the uncorrected best-of-60 of
  the rivals unless the same script is run on their a6 ledgers; review of 9f1c460), with a positive control (all 60 objectives reproduced to 1e-6) and a negative one
  (detections moved 150 s: recalls below 0.05). Figures (run on the laptop at eb802f9, output 51be1c4,
  `COMPARATORS/eqnet2_a5_read_out.{json,txt}`): the 60 objectives reproduce to 1e-6 and the shifted detections give
  recall T and C 0.0. Frozen trial 5: objective 0.2861 [0.237, 0.329], recall T 0.202 [0.150, 0.252], recall C
  0.370 [0.302, 0.431] (n 223 / 305). Per network at the joint operating point: Ridgecrest T 0.248 (n 165), C 0.513
  (n 189); Hi-net T 0.069 (n 58), C 0.138 (n 116). Each network alone: Ridgecrest objective 0.365, Hi-net 0.112.
  EQNet2's score comes mostly from Ridgecrest, the authors' own test case (flag of item 4), and is lower on Hi-net;
  no method has station terms on Hi-net, and the rivals' per-network figures (`COMPARATORS/PER_NETWORK.md`, branch
  comparadores/desglose-por-red, laptop run dfe51de, all four frozen totals reproduced) show it is not a trait of
  EQNet2: on Hi-net every method finds 4 of 58 T targets (0.069) and 0.10-0.14 of C; on Ridgecrest EQNet2 (T 0.248,
  C 0.513), GaMMA (0.291, 0.476) and PyOcto (0.267, 0.497) are close, with overlapping intervals. The Ridgecrest tuning records are
  built from the hour 2019-07-04 19:00-20:00 UTC (`data/README.md`), inside the authors' test window of 4-10 July
  2019: the same data EQNet2 was evaluated on by its authors, not merely the same sequence.
  Training or test only: by arXiv 2610.17404, Section 2.4, the EQNet2-v0 weights are trained on the NCEDC subset of
  CEED through 2022 (northern California), and Ridgecrest, 4-10 July 2019 (SCSN, southern California), is their
  continuous test case (Section 3.2): test only, on that source. Caveat of item 4 (a): the introduction names CEED
  without the subset, so the absence of SCEDC data from training rests on Section 2.4 alone; and the design was
  tuned while its authors looked at Ridgecrest, which can favour EQNet2 there without any data in training.
  Selection, EQNet2's figure only: optimism 0.0053 (95th percentile 0.041), objective minus optimism 0.2808; trial 5
  ranks first in 30 % of draws (median rank 2).
Next to the other comparators. All four share the tuning partition, the objective, the seeds and the budget of
60 (equal in trials, not in search: EQNet2 tunes 2 post-processing parameters on fixed scores of a pretrained
network, the pick-based rivals 6-7 parameters of picker and associator), so the tuning objectives are on one scale: GaMMA 0.2838 and PyOcto 0.2814 (a6, with terms), EQNet2 0.2861 (a5),
HARPA 0.2129 (a6, with terms). They differ in one declared way: the station terms of amendment 6 correct picks on
Ridgecrest and EQNet2 uses neither picks nor a 1-D model, so it has no a6 configuration (amendment 6, items 1-2;
runbook note of 1 January 2027); without terms the others reached PyOcto 0.2589, GaMMA 0.2356 and HARPA 0.1881.
Reading, descriptive: EQNet2 is level with the best comparators (0.0023 above GaMMA, against an interval of its own
objective of [0.237, 0.329]: the difference is far inside it; the rivals' per-network figures are not computed
here, so whether EQNet2's lead on Ridgecrest and weakness on Hi-net differ from theirs is not known), not above them, and it is a strong rival without any correction. Under amendment 6,
item 3, each comparator enters P1 with its higher configuration, so EQNet2 enters with this one; the
intersection-union rule of ADR-0008 requires the model to beat each comparator, EQNet2 included.
