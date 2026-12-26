# Data card: Ridgecrest 2019, isolated events for D-3 / V-3

- Purpose: calendar task D-3 (isolated real events, not reserved, for calibration) and V-3 (generator realism).
  Selection rule and analysis fixed before any waveform was read: `experiments/exploratory/V3-GEN-REALISM/card.md`.
- Source: SCEDC open dataset on AWS (`s3://scedc-pds`, read over HTTPS without credentials): `event_phases` (analyst
  picks and hypocentres) and `continuous_waveforms` (day files). Network CI (SCSN, Caltech/USGS). Cite SCEDC (2013),
  doi:10.7909/C3WD3xH1, and the network. Terms: open with citation [to verify, as the R0 row of `LICENCES.md`].
  Raw files never enter the repository; checksums do.
- Window: 2019-07-25 00:00 to 2019-08-08 00:00 UTC (days 206-219). No overlap with R0 (07-04 19-20 h), M2-GP
  (07-09 to 07-22) or the EQNet2 test window (07-04 to 07-10). `ttmt.registry.check_read` passed for all 11 stations.
- Stations: CI CCC, CLC, JRC2, LRL, MPM, SLA, SRT, TOW2, WBM, WCS2, WRC2, channels HH (the stations of
  `ss_ridgecrest_2019_egf_v1`). Coordinates from the analyst phase files. Centre = station centroid
  (35.80308 N, 117.64063 W). 18 of 462 station-day files absent in the bucket (CLC on day 213, and others:
  `missing_day_files.txt`); events whose window falls there lose that station.
- Catalogue: 5,243 phase files; 5,242 parsed, 1 empty placeholder (`38940832.phase`, origin 1970, no picks).
- Counts: 3,127 events within 30 km of the centre and with no other catalogued origin within +-30 s; 3,121 with at
  least 8 stations of complete three-component data in [t - 60 s, t + 90 s]; **2,491 with SNR_med >= 8** (glossary
  SNR_med on the card SNR). Magnitudes of the kept events: see `isolated_events.tsv`.
- Manifests: `data/manifests/d3_ridgecrest_2019/` (`phases.sha256`, `fetched.sha256`, `missing_day_files.txt`, `isolated_picks.tsv` (analyst picks at the 11 stations),
  `isolated_events.tsv`). Rebuild: `python tools/data/ridgecrest_isolated.py {catalogue,select,fetch,snr} --work W`.
- Truth: analyst picks (independent of every method in the project). Station metadata: coordinates only; response
  not used (V-3 compares two arms of the same counts).
- Status: development data, first used by V-3 (25 December 2026); entered in `docs/DATA_USE_LEDGER.md`.
- Limits: one region and one network; aftershock sequence (background seismicity high, the +-30 s isolation removes
  catalogued neighbours only).
- Split (26 December 2026, before GCAL reads any waveform), column `split` of `isolated_events.tsv` and
  `isolated_picks.tsv`, made by `tools/data/d3_split.py`. Exact rule: u = the little-endian integer of the first 8
  bytes of sha256(f"{scsn_id}|d3-split-v1"), divided by 2^64; u < 0.5 -> `gcal` (1,266 events), otherwise `v3`
  (1,225). sha256: `isolated_events.tsv` 88add3d480a7439bc2fc42365530241cb23bf62a7a63e6b0c45b059ffa4cdfe2, `isolated_picks.tsv`
  390ae9ef15a1c690852db723cc13bcd97a58e264df8b536d138bd9801caa8237. Use: GCAL
  (#93) measures on 150 events of the gcal half (seed 20261229, >= 6 picks and snr_med >= 5) and chooses nothing
  with them; V-3 uses both halves for the generator only. See `docs/DATA_USE_LEDGER.md`.
