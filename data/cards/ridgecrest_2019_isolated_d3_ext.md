# Ficha de datos: Ridgecrest 2019, aislados de la ampliación (V4-GEN-FIX)

- **Para qué:** datos nuevos con los que se validó el generador arreglado (V4-GEN-FIX). La ampliación ya estaba
  declarada en `experiments/exploratory/V3-GEN-REALISM/card.md` y la regla se fijó antes de leer nada, en
  `experiments/exploratory/V4-GEN-FIX/card.md`.
- **Fuente, licencia, red y estaciones:** las de `ridgecrest_2019_isolated_d3.md` (SCEDC `scedc-pds`, red CI, las 11
  estaciones HH).
- **Ventana:** 2019-08-08 00:00 a 2019-08-22 00:00 UTC. Nada la había leído antes. La reserva sellada lista
  Ridgecrest 2019 (CI) como desarrollo, y `check_read` dio paso a las 11 estaciones.
- **Catálogo:** 4,209 ficheros de fases, 4,208 analizados (1 sin la cabecera documentada).
- **Selección:** 2,345 candidatos por región y aislamiento; 2,341 con al menos 8 estaciones completas; **1,811 con
  SNR_med ≥ 8**. Se bajaron 462 de 462 ficheros estación-día.
- **Oferta de ruido:** contada antes de leer ninguna forma de onda, con solo el catálogo. Hay 3,232 tramos tranquilos
  de 150 s.
- **Manifiestos:** en `data/manifests/d3_ridgecrest_2019_ext/`: `phases.sha256`, `fetched.sha256` e
  `isolated_events.tsv` (sha256 a2888df0db133b129d04ecc6209336a58920f637f892e5289963b0ef72da6c62).
  Reconstrucción: `python tools/data/ridgecrest_isolated.py {catalogue,select,fetch,snr} --work W --day0 2019-08-08`.
- **Verdad:** picks de analista.
- **Estado:** desarrollo. Primer uso en V4-GEN-FIX, el 26 de diciembre de 2026 (libro de uso). Las formas de onda
  crudas no están en el repositorio.
