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
