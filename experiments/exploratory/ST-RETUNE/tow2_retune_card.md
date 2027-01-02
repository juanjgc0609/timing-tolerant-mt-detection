# Retune of PyOcto and GaMMA with the corrected TOW2 S term (exploratory card, written 26 December 2026 before any run)

Why (rule 44, owner, 26 December 2026, 18:44 UTC: try every reasonable path with the same yardstick, not only the
recommended one). `tow2_s_card.md` re-scored the frozen a6 configurations with the corrected term and found
-0.013 / -0.008 in the objective, not resolved. Those configurations were chosen with the registered term, so the
re-score cannot say whether the corrected term gives a stronger rival once each method is tuned with it (selection,
hypothesis of that card). This card tunes them with it. The registered file of amendment 6 stays in force meanwhile;
nothing registered is changed and no ATLAS-0 rule reads these rows.

## What runs (`tow2_retune.py`)
- Same budget and search as amendment 6: the 60 trials of `space.trials(method, 60)` per method (the seeds and
  parameters of `tuning_ledger_a6.csv`; `check` confirms all 120 match, `tow2_retune_check_out.txt`), same tuning
  partition (b60d99b3d0bbbbfa), same objective, Hi-net without terms; only TOW2 S changes
  (`terms_ridgecrest_2019_tow2fix.json`, sha 4f5d9b2a...). Rows go to `results/tow2_retune/ledger_tow2fix.csv`;
  the script refuses any registered ledger as `--ledger`.
- Positive control (rule 40), before any trial: the frozen a6 trial of the method with the registered file must
  reproduce its objective within 1e-6, else nothing runs. Negative control: `check` refuses if any trial differs from
  the a6 list (pairing lost).

## Reading, fixed now (same yardstick as amendment 6, item 5: GAIN 0.01)
Per method, gain = best objective of the 60 corrected trials minus the registered frozen a6 objective (PyOcto
0.2814, GaMMA 0.2838).
- gain >= +0.01: a stronger rival exists with the corrected term. Proposal to the owner: an amendment so that P1
  compares against that configuration (rule 26: the best reasonable rival), and HARPA retuned with the corrected
  file after its a6 run (about 25 h of laptop GPU).
  Symmetry (rule 26): arm D of P1 takes the comparators' terms (`ttmt.p1.arm_d`), so under that amendment arm D
  also receives the corrected file; the model and every comparator use the same terms.
- -0.01 < gain < +0.01: not stronger; the registered file stays, no HARPA retune.
- gain <= -0.01: weaker with the corrected term; the registered file stays.
Descriptive: trial-by-trial paired difference with the a6 row (median, mean, counts up / down / equal).
Limit: a best-of-60 difference carries selection noise of its own (no interval is claimed for it); the paired
per-trial differences show whether a change is systematic. The threshold 0.01 is the one amendment 6 used for the
same question with and without terms.

## Cost and place
Laptop CPU (the tuning partition lives there): PyOcto about 1 h (60 x ~1 min), GaMMA about 8 h (60 x ~8 min),
resumable, low priority, alongside HARPA's GPU run, after the work that leads to P1. Nothing here runs in the cloud
except `check`.

## Result (run on the laptop at afd4168 / ba864ef, output 1a2f85f; read 1 January 2027 by the rule above, unchanged)
Both positive controls reproduced the frozen a6 objectives with the registered file (PyOcto trial 57 0.281394,
GaMMA trial 46 0.283805). 120 rows, all `ok`, partition b60d99b3d0bbbbfa, env `terms:ridgecrest:4f5d9b2a8c13`.
Seeds and parameters equal the a6 list (three parameters differ only in the last printed digit, about 1e-16).
The code stamp changes from afd4168 to ba864ef after PyOcto trial 40 (resumed run); the diff between the two is
output files only, no code. `read` reproduces `tow2_retune_read_out.txt` exactly in the cloud from the ledger.
- PyOcto: best corrected 0.288988 (trial 31; recall T 0.2108, C 0.3672) minus 0.281394 = +0.0076 -> NOT STRONGER
  (-0.01 < gain < +0.01).
- GaMMA: best corrected 0.279152 (trial 14; recall T 0.2108, C 0.3475) minus 0.283805 = -0.0047 -> NOT STRONGER.
Consequence, as fixed before the run: the registered file of amendment 6 stays; no HARPA retune; no amendment; arm
D keeps the registered terms.
Descriptive, not part of the rule: PyOcto's paired per-trial difference is systematic, mean +0.0107, median
+0.0095, 45 trials up, 12 down, 3 equal; GaMMA's is not (mean +0.0049, median 0.0, 23 up, 11 down, 26 equal). So the
corrected term helps PyOcto by about 0.01 per configuration, but its best configuration gains less than the
threshold (measured fact). Whether a gain of this size matters for P1 is for the owner; the rule does not call it a
stronger rival. Together with the re-score (`tow2_s_card.md`, -0.013 / -0.008 on the frozen configurations) there is
no evidence that the registered term weakens these two rivals; whether it favours our model was not measured in
arm D (inference, not a measured fact; review of 6751de4).
Added after the reading (review of 6751de4), descriptive only, not part of the rule: a paired block-bootstrap
interval of each best-of-60 gain (`tow2_retune.py gainci`, seed 20270101, 2000 draws, same resampling as
`tow2_s_term.py rescore`; positive control: both arms reproduce their objectives within 1e-6; identity check, not a
negative control (it gives 0 by construction): the registered run against itself gives 0 in every draw). It is
conditional on the configuration chosen and does not include the choice of the best of 60, so it understates the
uncertainty of the gain (review of afaabfb). Laptop CPU, about 20 min (two runs per method). Figures (run on the laptop at afaabfb,
output 0a4eedb, `tow2_retune_gainci_out.{json,txt}`): both arms reproduced their objectives (positive control) and the
identity check gave 0.0 in every draw. PyOcto +0.0076 [-0.015, +0.024], GaMMA -0.0047 [-0.043, +0.021]: neither
change is distinguishable from zero, in line with the reading above; and these intervals understate the
uncertainty, since the best-of-60 choice is not in them.
