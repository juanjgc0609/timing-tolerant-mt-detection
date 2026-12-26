# Experiment card: M6-SPLIT-PRECAL (D6 of the ARM-S-EGF card, rule 44)

Declared 26 December 2026 before any run (`../P1-ARM-S/egf_card.md`, "D4-D6", and review addenda 22-24).
Simulation only, development: the seeds are M6-SPLIT3's (spent), so every number is descriptive. The comparison is
paired with M6-SPLIT3's registered result, which stays as recorded (fixed: 57/200 control scenes split, fails).

- **Question:** did the pre-calibrated splitting of M6-SPLIT3 fail because of the estimator defects found later
  (EST, EST2), the one-event start defect (23 November audit) and the generator's interpolated delay, or because
  of the design?
- **Arms** (`run.py`):
  - fixfixed0: negative control, data without splitting. Control splits must stay near arm i's 1/200.
  - fixfixed: all the fixes on.
  - fixoracle: the true splitting held fixed.
- **Reported:** control scenes split (CP interval), near-pair recall per delay and pooled, and AUC, against
  M6-SPLIT3's arms i and fixed.
- **Reading, written before the run.**
  - If fixoracle meets M6-SPLIT3's validity limit (<= 12/200) and fixfixed does not, the remaining failure is
    the estimator's.
  - If fixoracle also fails, pre-calibration fails by design.
  - Nothing here changes P1.
