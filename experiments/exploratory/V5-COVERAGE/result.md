# V5-COVERAGE: resultados (en curso)

## Paso 1: recuento de cobertura (sin PhaseNet), `out/coverage.txt`
La base B reproduce la confirmación: 1114 de 1868 eventos con donante, la misma cifra que `confirm.py`.

| Variante | V4 08-08..08-22 | Confirmación 08-22..09-04 | Bloques ≤ 5 perdidos, P / S (confirmación) |
|:--|:--|:--|:--|
| B | 62.6 % | 59.6 % | 38 % / 40 % |
| R5 | 72.5 % | 74.3 % | 22 % / 24 % |
| R8 | 77.2 % | 80.5 % | 16 % / 17 % |
| U20 | 74.0 % | 75.4 % | 20 % / 19 % |
| Uinf | 77.5 % | 79.9 % | 15 % / 15 % |
| **D+** | **91.4 %** | **93.1 %** | **3 % / 3 %** (quitaría la etiqueta) |
| Q3 | 72.0 % | 70.1 % | 26 % / 29 % |
| S3 | 44.3 % | 41.6 % | 58 % / 59 % |
| Bst | 27.6 % | 30.7 % | 71 % / 77 % |

Según la ficha, el paso 2 mide las variantes que suben al menos 10 puntos la cobertura de eventos sobre B en la ventana
de V4: R5, R8, U20, Uinf y D+. Bst se mide también porque es el punto (h) de la auditoría.

Q3 sube 9.4 puntos, por debajo del umbral, así que no se mide. S3 baja la cobertura, así que no se mide; su control
de fidelidad de la pila tampoco hace falta.

En S3, el grafo donante–objetivo forma una sola componente porque cada pila enlaza tres donantes. El bootstrap por
componentes no tendría grupos.

## O-desc (punto h; descriptivo), `out/odesc.txt`
Criterio original de V4, sin reponderar, sobre los 10 775 bloques comunes de la confirmación: **Falla**.
- P ≤ 5: −0.177 [−0.254, −0.097]
- S ≤ 5: −0.202 [−0.280, −0.122]
- El resto de celdas y las medidas 2 y 3, igual que con el criterio corregido.

**Lectura (corregida tras la revisión, 2026-12-26 21:54 UTC):** dentro de la franja ≤ 5, los bloques inyectados se
concentran en SNR mucho más baja que los reales. En la subfranja 0-2 hay 325 inyectados en P frente a 5 reales, y 234
en S frente a 10. La reponderación iguala esa mezcla, así que el criterio corregido es menos exigente en este aspecto.

La primera versión de este párrafo atribuía la diferencia a que el generador "reparte la SNR de forma más dispersa".
**Eso queda retirado:** la medida de la sección siguiente da la misma dispersión entre estaciones (IQR de log10 de
1.03 en los dos brazos). La causa candidata es la definición de la SNR, que se trata abajo.

## ¿Es O-desc un problema de definición de SNR? (diagnóstico en curso, 2026-12-26 ~19:30 UTC)
- **Hecho medido** (`out/snr_spread_confirm_pairs.txt`): la dispersión de la SNR entre estaciones del evento
  inyectado (IQR de log10, mediana 1.03) es **igual** a la del evento real cuando se cuentan todas las estaciones con
  datos (1.03). Lo que cambia es la fracción de estaciones con SNR < 2: 17 % en los inyectados frente a 1.5 % en los
  reales.
- **Hecho del código** (`src/ttmt/synth/inject.py`): la SNR real es `card_snr(registro, registro)`, cuyo numerador es
  el pico de señal más ruido, así que una estación con solo ruido marca alrededor de 3. La SNR de etiqueta es
  `card_snr(sc·unit, ...)`, cuyo numerador es el pico de la señal sola y puede acercarse a 0. Son dos definiciones
  distintas de SNR en el mismo eje: un incumplimiento de la regla 27.
- **Hipótesis:** el exceso de bloques inyectados en 0-2, y con él la Falla de O-desc, se debe sobre todo a esa
  diferencia de definición y no a la forma de onda.
- **Prueba que la cerraría:** `record_snr.py`. Repite exactamente la inyección de la confirmación, con la misma
  semilla y sin PhaseNet, y calcula la SNR de cada bloque inyectado con la definición real. Está en cola.
- **Error de proceso:** un primer intento corrió a la vez que la medida de D+ y el sistema mató la medida por falta de
  memoria, en el evento 33. Se relanza entera.

## Resultado de `record_snr.py` (2026-12-26 ~22:50 UTC; `out/record_snr_confirm.txt`, `out/record_snr_subbands.txt`)
Se repitió exactamente la inyección de la confirmación (1114 eventos) y a cada bloque inyectado se le midió la SNR con
la definición del brazo real.

**Hechos medidos:**
1. **La definición explica el montón en 0-2.** Con la SNR de etiqueta, el 4.6 % de los bloques P comunes inyectados
   cae en 0-2; con la SNR de registro, el 0.5 % (en los reales, 0.1 %). De los bloques con etiqueta ≤ 5, la SNR de
   registro tiene mediana 3.67, y el 84 % sigue en ≤ 5.
2. **Pero no explica la Falla.** Con una sola definición (la de registro en los dos brazos), el criterio original
   sobre los bloques comunes da **Falla, y peor**: P ≤ 5 −0.215 [−0.291, −0.135] y S ≤ 5 −0.233 [−0.312, −0.151].
   La medida 2 en P ≤ 5 queda en 1.95, al borde.
3. **Por subfranja de SNR de registro, el inyectado se pica menos que el real con la misma SNR:**

| Subfranja | P real | P inyectado | S real | S inyectado |
|:--|:--|:--|:--|:--|
| 2-3 | 0.31 (n 35) | 0.14 (n 188) | 0.57 (n 82) | 0.34 (n 130) |
| 3-4 | 0.59 (n 106) | 0.36 (n 283) | 0.84 (n 146) | 0.53 (n 192) |
| 4-5 | 0.68 (n 114) | 0.63 (n 214) | 0.87 (n 96) | 0.81 (n 113) |
| 5-7 | 0.91 (n 226) | 0.78 (n 314) | 0.93 (n 132) | 0.91 (n 132) |

**Consecuencia (regla 15).** El "Pasa" del criterio corregido descansaba en reponderar por la SNR de etiqueta, que
infravalora la SNR en el extremo bajo. Con una definición única, la confirmación no pasa en SNR ≤ 5. Esto hay que
llevárselo al dueño: reaplicar el criterio con una sola definición es un cambio de criterio (regla 14).

**Dos hipótesis compiten, y ninguna está probada:**
- **H1, fidelidad:** a igual SNR baja, el donante escalado es de verdad más difícil de picar que un evento real.
  Posibles causas: el contenido espectral de un evento grande frente a uno pequeño, o la coda.
- **H2, selección:** los bloques reales de SNR baja solo entran si el analista picó esa estación, es decir, si el
  arribo era visible. Los inyectados no pasan por ese filtro. Esto sesga a favor del brazo real justo en SNR baja.

**Prueba que las separa:** repetir la comparación con todos los bloques de las estaciones con datos, picados o no
por el analista. La llegada de referencia de los no picados sale del modelo 1-D, en los dos brazos, y la SNR se mide
con una sola definición. Si la brecha desaparece, era H2. Si queda, es H1, y la cura apunta a la forma del donante
(por ejemplo, elegir donantes de magnitud parecida al objetivo).

## Prueba H1 frente a H2: se sostiene H2, la selección del analista (2026-12-27, diagnóstico sobre datos ya usados)
Guion `allblocks.py`, ficha b39f2ab. Salida en `out/allblocks_confirm.txt`. Los picks están guardados en
/mnt/project-files/v3-realismo/v5run/. Se usaron 1114 eventos y 24 508 bloques, con la SNR de registro en los dos
brazos y la semilla 20261231.

**Controles (todos pasan):**
- Positivo, pos frente a real: P −0.001 y S −0.000 en todas las estaciones; +0.008 y −0.000 en los bloques de
  analista. Todo dentro de |d| ≤ 0.02.
- Modelo de llegada 1-D frente al analista: mediana P 0.149 s y S 0.350 s, por debajo de 0.5 s. Fuera de la
  semiventana queda el 0.1 % de los bloques en P y el 0.0 % en S, así que no hace falta la lectura con 2.5 s.
- Sesgo de la referencia 1-D (600 eventos, bloques de analista ≤ 5): P real +0.000 frente a inyectado +0.000, y S
  +0.000 frente a −0.011. Diferencias de 0.000 y 0.011, ambas ≤ 0.03: simétrico.

**Lectura** (franjas ≤ 5 por SNR de registro, reponderadas a la mezcla real):

| Conjunto | P real | P brecha iny − real | S real | S brecha iny − real |
|:--|--:|--:|--:|--:|
| Solo bloques con pick de analista en los dos brazos | 0.585 | −0.075 | 0.772 | −0.127 |
| **Todas las estaciones con datos** | 0.245 | **−0.008** | 0.381 | **+0.016** |

- **Predicción de H2** (escrita antes de correr): |d| ≤ 0.05 en P y en S, y que la tasa real baje ≥ 0.10. **Se
  cumple:** las brechas son −0.008 y +0.016, y la tasa real baja 0.34 en P y 0.39 en S.
- **Predicción de H1** (brecha ≤ −0.10 en todas las estaciones): no se cumple.
- **Hecho medido sobre datos ya usados:** con todas las estaciones, el generador da la misma tasa de pick que los
  datos reales en SNR ≤ 5. La falla en ≤ 5 venía de comparar solo los bloques que el analista eligió: un bloque real
  débil entra solo si era visible, mientras que el inyectado entra por el pick del donante.
- **Lo que no prueba (regla 18):** es un diagnóstico, no una confirmación. Confirmarlo exige una corrida única, con
  este criterio escrito antes, sobre datos nuevos no reservados. La ventana Ridgecrest 09-05..09-18 queda sin usar
  hasta que el dueño lo decida.
- **Consecuencia para las variantes:** Mmag (prevista para el caso H1) no hace falta. Las variantes de cobertura
  siguen teniendo sentido: el 40 % de eventos sin donante no depende de H1 ni de H2.

## Variantes en el marco de V6 (ventana V4, ya usada; solo elección)
- D+ (semilla 20261232; picks, sesgo 1-D con 600 eventos e informe; `out/v6frame_D+_report.txt`, sha256 en
  `out/v6frame_D+_sha256.txt`): **Pasa**, con el 8.6 % de eventos sin donante (cobertura completa). Los controles pasan y
  el sesgo 1-D queda en +0.000 en P y −0.005 en S.
  - Medida 1 (todas las estaciones): la peor es S ≤5, +0.021 [+0.000, +0.041] (0.21 × la tolerancia); P ≤5 −0.008.
  - Medida 2: la peor es S ≤5, 0.63 [0.47, 0.83] (0.79 × la tolerancia); la versión con todas las estaciones, descriptiva,
    da 1.12 ×.
  - Medida 3: −0.005.
- Regla de elección aplicada: D+ es la primera Pasa del orden declarado, así que se para ahí. Corrió 1 variante de las 5
  posibles; Uinf se detuvo al empezar sus picks, sin ninguna salida.
- Las dos lecturas: con el criterio original (marco V4, solo bloques del analista) fallan todas las variantes, D+ incluida
  (P ≤5, 2.97 × la tolerancia). En los bloques del analista del marco V6, la brecha descriptiva de P ≤5 es −0.170.
- Avisos de la revisión (bfac4bc):
  - En la medida 2, el IC de S ≤5, [0.47, 0.83], baja de 0.5, aunque la estimación puntual (0.63) pasa. Si el IC decidiera,
    esa celda no pasaría.
  - En los bloques del analista, la brecha de P ≤5 es −0.170 [−0.230, −0.111]. Es descriptiva en el marco V6, pero es el
    mismo hueco por el que falla el criterio original.
- Picks intermedios: no van al repositorio (19 MB). Hay copia en /mnt/project-files/v3-realismo/v5run/v6frame/, con sus
  sha256 en `out/v6frame_D+_sha256.txt`. Se regeneran desde la ventana V4 con:
  `python experiments/exploratory/V5-COVERAGE/run.py prep --variant D+` (carpeta de donantes), luego
  `python experiments/exploratory/V5-COVERAGE/v6frame.py picks --variant D+`,
  `... picks --variant D+ --ref model --limit 600` y `... report --variant D+`.
- Esto es elección sobre datos ya usados, no evidencia. La ganadora se confirma una sola vez en Ridgecrest 2019-09-19..10-02,
  ventana apartada en el libro y no leída, si el dueño aprueba gastarla.

## Confirmación única de D+ (Ridgecrest 2019-09-19..10-02, semilla 20261234, 2027-01-02 03:16 UTC)
Aprobada por el dueño el 2027-01-01 a las 23:12:01 UTC. Regla fijada en 0053bdc, sin cambios. Salida:
`out/dplus_confirm_report.txt`, sha256 en `out/dplus_confirm_sha256.txt`. Corrida una sola vez. Un corte de uso llegó
antes de PhaseNet y no leyó nada; la corrida se reanudó desde el recuento.
- **Pasa.** 745 objetivos con donante; 80 de 825 quedan sin donante (9.7 %), así que la cobertura es completa según la
  regla (frente al 28 % sin donante de V6 base). Pasan los controles positivo y negativo y la comprobación de llegadas
  1-D. Sesgo 1-D: −0.006 en P y +0.000 en S, dentro de 0.03.
- Medida 1 (todas las estaciones, SNR de registro): la peor es P ≤5, −0.022 [−0.047, +0.002] (0.22 × la tolerancia).
  S ≤5 da +0.003.
- Medida 2 (bloques del analista): la peor es P ≤5, 1.66 [1.21, 2.63] (0.83 × la tolerancia). Su IC pasa de 2, así que
  el cumplimiento es por la estimación puntual, no por el intervalo. La versión con todas las estaciones, descriptiva,
  da 0.91 ×.
- Medida 3: +0.017 [−0.017, +0.052].
- Avisos que siguen en pie: en los bloques del analista, la brecha descriptiva de P ≤5 es −0.208 y la de S ≤5 −0.125.
  Con el criterio original (solo bloques del analista) D+ fallaría, igual que todas las variantes en la elección.
- Qué sostiene: con todas las estaciones y la SNR de registro, el generador D+ reproduce en Ridgecrest las tasas de pick
  reales en todas las franjas, cubriendo el 90 % de los eventos. No dice nada de Hi-net, que sigue pendiente (camino A).
