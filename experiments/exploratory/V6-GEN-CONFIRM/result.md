# V6-GEN-CONFIRM: resultado

## Ridgecrest 2019-09-05..09-18 (corrida única, 2026-12-27 04:00-04:41 UTC; semilla 20261233)
Salida en `out/report_ridgecrest.txt` (bootstrap completo, 10 000 réplicas), recuento en `out/count_ridgecrest.txt`,
sha256 de los picks en `out/sha256_ridgecrest.txt`. Copias en /mnt/project-files/v3-realismo/v6/.

**Zona: Pasa** (regla registrada y aclarada en card.md). 795 objetivos con donante, 310 sin donante (28.1 %).
- **Controles:**
  - positivo y negativo pasan;
  - modelo 1-D: mediana P 0.148 s, y el 0.1 % de los bloques S fuera de la semiventana;
  - sesgo de la referencia 1-D: diferencias de −0.010 en P y −0.010 en S, las dos ≤ 0.03 (con la limitación descrita
    en card.md).
- **Medida 1, todas las estaciones** (17 224 bloques): todas las celdas dentro. La peor es S ≤ 5, con +0.038
  [+0.002, +0.076], 0.38 × la tolerancia. En S ≤ 5 el generador queda por encima de lo real (el IC excluye el 0),
  pero dentro de la tolerancia. P ≤ 5 da +0.001 [−0.025, +0.027], con n 2267.
- **Medida 2, razón de sd en los bloques comunes de analista** (7673): todas dentro. La peor es S ≤ 5, con 0.69
  [0.51, 0.96], 0.73 × la tolerancia. **P ≤ 5: n 164, razón 1.43 [0.84, 2.08]**, dentro por la estimación puntual,
  aunque el IC llega más allá de 2.0. En la prueba del arnés había dado 2.07 con n 76.
- **Medida 3, f_an_w:** −0.042 [−0.100, +0.013], 0.42 × la tolerancia.
- **Descriptivo:** la tasa de pick en los bloques comunes de analista sigue mostrando la brecha por selección (P ≤ 5
  −0.091, S ≤ 5 −0.145). La razón de sd con todas las estaciones da 1.33 × la tolerancia en su peor celda, pero con
  referencia 1-D es en buena parte el residuo de picks de ruido, así que no entra en la zona.
- **Cobertura:** el 28.1 % de los eventos queda sin donante. Supera el 25 % de la etiqueta "cobertura parcial" de V4,
  así que se informa como **Pasa con cobertura parcial**, por coherencia con V4 (regla 19). **Esta etiqueta no estaba
  registrada en la ficha de V6: se añadió después de la corrida.** No cambia la zona, que es Pasa según la regla
  registrada. Las variantes de
  cobertura (V5) siguen abiertas para eso.
- **Lo que prueba:** en Ridgecrest, con la SNR de registro y todas las estaciones, el generador reproduce la tasa de
  pick, la dispersión de tiempos y la fracción de energía de datos reales nuevos en todas las franjas, incluida ≤ 5.
  Vale para eventos aislados con donante y PhaseNet.
- **Lo que falta:** Hi-net, la segunda región que pide la regla 35. Se detuvo antes de leer ningún pick por una ruta
  fija (corregida en b42fc7c) y queda pendiente con la orden nueva.
