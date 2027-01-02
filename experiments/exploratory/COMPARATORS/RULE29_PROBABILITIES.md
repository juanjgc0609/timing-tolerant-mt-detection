# Rule 29 and the stored PhaseNet probabilities (2 January 2027; descriptive)

Tolerance and outcomes were written before any cloud run
(`/mnt/project-files/comparadores-corridas/regla29-repro-nube-2027-01-01.md`): |diff| <= 1e-6; else a measured
cause ("explained difference") or a failure; the ledger value counts in every case.

What was done in the cloud (Linux, Python 3.12.3, torch 2.13.0 CPU, seisbench 0.12.6, numpy 2.5.2): the tuning
partition rebuilt from the public data at 0d49579 (same partition hash b60d99b3d0bbbbfa, fingerprints within 1e-6;
every noise_*.npz byte-identical to the manifest, 102 / 64 realisation files differ in bytes only) and PhaseNet
`original` recomputed on CPU.

Measured:
- PyOcto a6 and GaMMA a6 with the recomputed probabilities: 0.284672 against 0.281394 (|diff| 3.3e-3) and 0.288723
  against 0.283805 (4.9e-3): not reproduced (`per_network_cloud_recomputed_phasenet.json`).
- Cause: the probabilities differ between the laptop (stored set of 30 October 2026, device not recorded, probably
  GPU) and the cloud CPU. Sums differ by 1e-5 to 1e-4 (relative) in all 20 realisations and the pick lists at
  HARPA 49's picker settings differ in 9 of 20, mostly by one sample (`pick_digest_compare_out.txt`). PyOcto is
  deterministic on fixed probabilities (two reruns identical). Outcome: explained difference; the ledger values stand.
- With the same stored probabilities the frozen numbers do reproduce across environments: PyOcto a6 is frozen
  "cloud-cpu" and the laptop reproduces it within 1e-6 with its stored files (TOW2 controls), so the November cloud
  run read the laptop's stored set (inference).
- Sensitivity of PyOcto a6 to Gaussian noise on the stored-in-cloud probabilities (`prob_sensitivity_pyocto_cloud.json`,
  3 seeds): sigma 1e-6, 0 change; 1e-5, up to 2.2e-3; 1e-4, up to 7.2e-3.

The 0.01 of "stronger" (amendment 6, item 5; TOW2 card). It stays above the environment noise measured here (at most
4.9e-3 when PhaseNet is recomputed) by a factor of about 2, and above the perturbation noise up to sigma 1e-5; at
sigma 1e-4 the objective moves by 0.007, close to it. The threshold is not changed. This noise enters only when
methods read different probability sets; comparisons on one stored set (every ATLAS-0 ledger, the TOW2 retune,
P1 under the rule below) are paired on identical picks and do not carry it. The same roughness bears on any
best-of-60 difference below about 0.007, which is reported as not distinguishable from numerical noise.

Rule proposed (coordinator's agreement, 2 January 2027; owner to confirm): every probability manifest records the
device, the torch and seisbench versions and the sha256 of each prob_*.npz (`prob_manifest.py`); every method, P1
included, reads that one set; any figure from recomputed probabilities is labelled so. The current set's device is
"not recorded, probably GPU".
