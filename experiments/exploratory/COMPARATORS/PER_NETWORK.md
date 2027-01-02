# Per-network reading of the four frozen comparators (2 January 2027; descriptive)

Script `per_network.py` (written before the run, 159cb7b), run on the laptop at 8f601db with the stored PhaseNet
probabilities (manifest `prob_manifest_laptop.json`, PR #110), output dfe51de (`per_network_out.{json,txt}`). "Light-mode" in that commit means only resource limits (at most one
core, Idle priority, no GPU), not a change of data, configuration or code; exit code 0.
Tuning partition only (b60d99b3d0bbbbfa), already used; nothing on the read partition. Controls: each total
reproduces its frozen objective within 1e-6 (PyOcto |diff| 1.9e-7; all four reproduced) and detections moved 150 s
give recalls below 0.05 for all four. Intervals: stratified block bootstrap, seed 20270104, 2000 draws.

Recall at the joint operating point (30 false detections per hour on both networks together), [95 % interval]:

| Frozen | Objective | Ridgecrest T (n 165) | Ridgecrest C (n 189) | Hi-net T (n 58) | Hi-net C (n 116) |
|:--|:--|:--|:--|:--|:--|
| EQNet2 a5 | 0.2861 | 0.248 [0.189, 0.310] | 0.513 [0.456, 0.566] | 0.069 [0.017, 0.125] | 0.138 [0.059, 0.204] |
| GaMMA a6 | 0.2838 | 0.291 [0.236, 0.341] | 0.476 [0.446, 0.511] | 0.069 [0.000, 0.121] | 0.103 [0.030, 0.171] |
| PyOcto a6 | 0.2814 | 0.267 [0.205, 0.323] | 0.497 [0.452, 0.539] | 0.069 [0.017, 0.125] | 0.103 [0.043, 0.156] |
| HARPA a6 | 0.2129 | 0.188 [0.143, 0.251] | 0.360 [0.308, 0.409] | 0.069 [0.017, 0.125] | 0.121 [0.057, 0.204] |

Each network alone, at its own operating point (objective / recall T / recall C): Ridgecrest EQNet2 0.365 / 0.248
/ 0.481, GaMMA 0.349 / 0.242 / 0.455, PyOcto 0.366 / 0.267 / 0.466, HARPA 0.257 / 0.170 / 0.344; Hi-net EQNet2
0.112 / 0.069 / 0.155, GaMMA 0.095 / 0.069 / 0.121, PyOcto 0.112 / 0.069 / 0.155, HARPA 0.103 / 0.069 / 0.138.

Reading (measured facts unless labelled):
- Hi-net is low for every method, not for EQNet2 alone: recall T is 0.069 (4 of 58) for all four, and recall C is
  0.10-0.14. No method has station terms there. P1 has the same two networks, so a Hi-net comparison will rest on
  about 58 T and 116 C targets with rivals near the floor.
- On Ridgecrest the three best are close: EQNet2 leads in C, GaMMA in T, with overlapping intervals; HARPA is lower
  in both. EQNet2's Ridgecrest figures are on its authors' test data (ATLAS-0 amendment 5, item 4).
- The intervals are conditional on the frozen configurations (best of 60, selection not included).
