# V4-GEN-FIX: resultado en Ridgecrest (26 de diciembre de 2026)

Corrida única según `card.md` (revisada en ad8b83a; el punto F de pares no toca esta validación). Código en
`run.py` (etapas `count`, `picks` y `report`), semilla 20261228 y bootstrap 20261128 por grupos de donante.
Salidas en `out/`: `report_ridgecrest.txt` (se reproduce byte a byte), `picks_ridgecrest.json.gz`,
`count_ridgecrest.txt` y `noise_supply.txt`. Datos: `data/cards/ridgecrest_2019_isolated_d3_ext.md`.

## Lectura según la ficha

**Zona: Falla con cobertura parcial** (solo Ridgecrest). **Registro (revisión de b63bb71): Falla del criterio
registrado; causa medida: diseño de la comparación; fidelidad del generador sin decidir.** El resto de −0.05 en los
bloques comunes reponderados es un hallazgo a posteriori.

- **Controles: pasan los dos.**
  - Positivo (identidad): |Δ tasa| ≤ 0.009, cociente de 0.94 a 1.02 y Δf −0.002.
  - Negativo: P fuera de [0.5, 2] en todas las franjas (7.7, 10.9 y 29.7).
- **Cobertura:** 580 de 1811 eventos tienen donante. El 68 % queda sin donante, por encima del 25 % que fija la ficha.
  Las celdas ≤ 5 pierden el 60 % (P) y el 70 % (S) de sus bloques reales.
- **Potencia:** las celdas ≤ 5 tienen 178 (P) y 227 (S) bloques reales, por encima del mínimo de 150, así que no se
  amplió la ventana.
- **Escala:** 109 eventos tocaron el tope de 0.25 sin alcanzar el objetivo. La etiqueta registra la SNR conseguida.
  Ningún tramo de ruido se usó dos veces.

| Medida | Resultado |
|:--|:--|
| 1, tasa de picks | **Fuera**: P ≤ 5 −0.337 [−0.413, −0.260], 3.37 veces la tolerancia; S ≤ 5 −0.309 [−0.375, −0.238]. Dentro: P 5-15 −0.019, P > 15 −0.001, S 5-15 −0.040, S > 15 −0.010 |
| 2, cociente de desviaciones | Dentro: 0.99 a 1.39 |
| 3, f_an_w | Dentro: 0.409 real frente a 0.389 inyectado, −0.021 [−0.072, +0.030] |

La ficha no permite repetir sin una decisión nueva del dueño.

## Error de proceso propio (regla 22)

El ensayo de cobertura (`coverage_power.py`, que daba un 81 %) no aplicaba dos reglas de la propia ficha: el límite de
3 usos por donante y la exigencia de SNR finita en todas las estaciones del evento. Sin el límite, la cobertura real
habría sido del 78 %; con él, quedó en el 32 %. El límite es el que manda: 398 donantes posibles, emparejados con el
más cercano por orden de tiempo. La regla de la ficha no se cambió.

## Desviación declarada después de la corrida (revisión de 48fdedc)

La ficha decía que "el sorteo usa la semilla 20261228" para los donantes. En `run.py` la asignación es determinista:
se toma el donante más cercano, recorriendo los eventos por orden de tiempo. Con el límite de 3 usos, ese orden
influye en qué eventos se quedan sin donante. La semilla solo se usa para el ruido, el desplazamiento y el error del
control negativo.

## Error de proceso propio (2): el arnés no se revisó antes de correr

`run.py` entró en el mismo commit que los resultados, sin revisión independiente previa. Ya había pasado en HARPA a6.
La ficha sí se revisó; el arnés, no. Regla: el arnés de una corrida única se revisa antes de lanzarla.

## Diagnóstico (descriptivo; no cambia la lectura; corregido tras la revisión)

**1. Los dos brazos no comparan los mismos bloques [hecho medido; lo encontró la revisión].** Un bloque real existe
donde el analista picó el evento real. Uno inyectado existe donde el analista picó al donante, que es más fuerte y
tiene picks en estaciones donde el evento débil no los tiene.

| Fase | Comunes | Solo inyectados | Solo reales |
|:--|--:|--:|--:|
| P | 3594 | 1737 | 306 |
| S | 1892 | 1966 | 545 |

En P, 1159 de los 1625 bloques inyectados ≤ 5 son "solo inyectados", con SNR media 1.75 y tasa 0.21. La tasa real
está condicionada a que el analista pudiera picar, que es una selección por detectabilidad; la inyectada no lo está.
En V-3 esto no pasaba, porque se re-inyectaba el mismo evento con sus propias llegadas.

**2. En los bloques comunes, la brecha sigue siendo sobre todo de composición [hecho medido, a posteriori].**
| Fase | Real ≤ 5 | Inyectado ≤ 5 | Reponderado a la mezcla real de subfranjas |
|:--|:--|:--|:--|
| P | 0.649 (n 148, SNR media 3.87) | 0.408 (n 466, SNR media 2.58) | 0.601, brecha −0.047 |
| S | 0.774 (n 159, SNR media 3.51) | 0.519 (n 260, SNR media 2.38) | 0.726, brecha −0.048 |

Retiro la frase de la versión anterior "a igual SNR de bloque, el generador ya coincide (−0.001)". Esa cifra mezclaba
los bloques "solo inyectados". Con los bloques comunes, el resto a igual SNR es de unos −0.05, parecido al de V-3.

**3. Auditoría con verdad conocida del brazo de donante [hecho medido; regla 39].** Guion `audit_donor.py` (semilla
20261230, 150 eventos fuertes, salida `out/audit_donor.txt`). Tolerancias fijadas en el guion antes de correr.
- **A, equivalencia:** la ruta de donante a escala 1 reproduce exactamente la inyección de V-3 (diferencia máxima 0).
- **B, dos brazos sintéticos del mismo evento sobre ruidos distintos (verdad: sin diferencia):**
  - P: |d| de 0.033 en ≤ 5, 0.004 en 5-15 y 0.003 en > 15.
  - S: |d| de 0.042 en ≤ 5, 0.011 en 5-15 y 0.004 en > 15.
  - Todo dentro de 0.05: **pasa**.
- **Hallazgo menor, explicado:** la etiqueta se separó del objetivo en 1 de 300 casos (−50 %; evento 38956320). Allí la
  escala tocó el tope de 1.0 de la auditoría, porque el tramo de ruido nuevo era mucho más fuerte, y el objetivo no
  era alcanzable. En los 299 restantes, la separación es ≤ 0.2 %. Es el mismo mecanismo que los 109 eventos topados
  de la corrida principal, donde el tope es 0.25.
- **Conclusión:** el arnés no fabrica una brecha cuando no la hay. La Falla no se explica por un error de
  implementación, sino por la comparación: bloques distintos y composición de SNR.

**4. Qué significa [hipótesis]:**
- Tal como está escrito, el criterio compara conjuntos de bloques distintos y franjas anchas sin igualar la mezcla.
- Un criterio que compare solo las estaciones picadas en los dos eventos y a igual SNR de bloque (subfranjas o
  reponderación) mediría la fidelidad de la forma de onda. Aquí daría un resto de unos −0.05, dentro de la tolerancia
  de 0.10.
- Cambiarlo es un cambio de criterio posterior a los datos (regla 14): lo decide el dueño y debe confirmarse con datos
  nuevos.

## Propuesta para el dueño: criterio corregido y confirmación (no corrida; requiere su decisión, regla 14)

Intentos hasta ahora con este criterio: 3 corridas (V-3 el 25-12, la repetición de V-3 y V4), las tres en Falla.

**Criterio corregido (escrito antes de cualquier dato nuevo):**
1. **Mismos bloques en los dos brazos:** solo cuentan las estaciones y fases con pick de analista tanto en el evento
   real como en su donante.
2. **A igual SNR de bloque:** en cada celda (fase × franja ≤ 5, 5-15, > 15), la tasa inyectada se repondera con la
   mezcla real de subfranjas: 0-2, 2-3, 3-4 y 4-5 en ≤ 5; 5-7, 7-10 y 10-15 en 5-15; una sola en > 15.
3. **Lo demás, sin cambio:** tolerancias (0.10, [0.5, 2] y 0.10), zonas, controles, bootstrap por grupos de donante
   y reglas de donante (≥ max(32, 4 × objetivo), ≤ 3 km, tope 0.25). El límite de usos sube de 3 a 10 para tener
   potencia.
4. Si alguna celda juzgable tiene menos de 150 bloques comunes reales, se informa su potencia.

**Datos nuevos:** Ridgecrest del 2019-08-22 al 09-05 (14 días que nada ha leído). Se amplía una sola vez, hasta el
09-19, si con los recuentos (antes de PhaseNet) alguna celda ≤ 5 queda por debajo de 150.

**Tamaño y potencia, con la cobertura real** (`plan_confirm.py`, salida `out/plan_confirm.txt`; usa la misma función
`choose_donor` que la corrida, sobre la ventana de V4). El efecto de diseño ya no se supone en ×1.2: se midió en V4
como la desviación bootstrap (por grupos de donante) de la brecha reponderada en bloques comunes dividida por la
fórmula del plan. Sale 0.91 en P y 1.08 en S con 3 usos. Con 10 usos los grupos crecen. En el lado real, eso infla el
efecto en 1.05 (P) y 1.07 (S), así que el efecto para el plan queda en 0.95 y 1.16.

| Límite de usos | Eventos con donante | Bloques comunes ≤ 5 (P / S) | Potencia conjunta de las dos celdas ≤ 5 con brecha −0.05 |
|:--|:--|:--|:--|
| 3 | 32 % | 148 / 159 | 0.70 |
| 10 | 63 % | 256 / 347 | 0.84; con el efecto inflado por los grupos mayores, **0.82** |

Una ventana nueva con una tasa de eventos parecida daría cifras parecidas. Coste: unas 2 h en la nube, sin el
portátil.

**Alcance del criterio corregido (revisión de b05f2d2).** Solo valida la forma de onda inyectada a igual SNR de
bloque y en las estaciones que el analista picó, tanto en el evento como en su donante. P1 también inyecta en
estaciones débiles, sin pick de analista. Allí, aunque el criterio corregido pase, el realismo queda sin validar y
esas estaciones se etiquetarían así en P1.

**Procedencia de los datos de planificación.** `plan_confirm.py` lee ficheros de trabajo de la nube, que no están en
el repositorio:
- `/home/user/v4work/isolated.json`, sha256 feb09fb4f0da95f91abc2fb574d169e003230d7e92c41e5184ee522a51ef30ce. Su lista de eventos está en
  `data/manifests/d3_ridgecrest_2019_ext/isolated_events.tsv`.
- `/home/user/v3work/isolated.json`, sha256 1d6549857e98cbf792fd25048134a5a4939737334b21f4e32abda9f4c9bdab6a. Su lista está en
  `data/manifests/d3_ridgecrest_2019/isolated_events.tsv`.

Los dos se reconstruyen con `tools/data/ridgecrest_isolated.py` (etapas catalogue, select, fetch y snr). La ventana
08-22 a 09-05 queda apartada en el libro de uso y nada la ha leído.

## Confirmación con el criterio corregido: **Pasa con cobertura parcial con la SNR de etiqueta; Falla en ≤ 5 con la SNR de registro** (Ridgecrest 2019-08-22..09-04, corrida única, 2026-12-26)

Decisión del dueño (2026-12-26 11:18 UTC): "Criterio corregido y confirmar". Lectura con la regla registrada en
`card.md` ("Confirmación"), sin cambios después de ver el dato. Salida: `out/confirm_report_ridgecrest.txt`. Picks:
`out/confirm_picks_ridgecrest.json.gz`. Semilla de inyección 20261231. Recuento previo: a650549.

- **Muestra:** 1114 eventos con donante, de 1868 aislados; 178 grupos de donante; 10 775 bloques comunes.
- **Controles:** el positivo y el negativo pasan.
- **Medida 1 (tasa de pick, reponderada; tolerancia 0.10):**

| Celda | n real | Brecha [IC 95 %] |
|:--|:--|:--|
| P ≤ 5 | 260 | +0.055 [−0.029, +0.143] |
| P 5-15 | | −0.029 |
| P > 15 | | −0.004 |
| S ≤ 5 | 334 | +0.026 [−0.051, +0.099] |
| S 5-15 | | −0.025 |
| S > 15 | | −0.002 |

  La peor celda es P ≤ 5, con 0.55 × la tolerancia.
- **Medida 2 (razón de desviaciones de los residuos; tolerancia [0.5, 2]):** la peor es P ≤ 5 con 1.85 [1.30, 2.41],
  que queda en 0.92 × la tolerancia. P > 15 da 1.37 [1.22, 1.58]. Las demás celdas están entre 0.93 y 1.11.
- **Medida 3 (f_an_w):** −0.023 [−0.076, +0.025], 0.23 × la tolerancia.
- **Zona: Pasa con cobertura parcial**, solo para Ridgecrest y solo con el criterio corregido. **Corrección a la
  vista (revisión de 5ed3500):** la primera versión de este informe decía "Pasa" a secas. La regla de la ficha
  ("Etiqueta cobertura parcial") estaba registrada, pero faltaba en `confirm.py`. Se añadió después de la corrida y se
  regeneró el informe con los mismos picks: solo cambian las tres últimas líneas.
  - El 40.4 % de los eventos (754 de 1868) queda sin donante, por encima del 25 %.
  - En las celdas ≤ 5 se pierde el 38.3 % de los bloques reales en P (194 perdidos, 313 conservados) y el 40.3 % en
    S (300 perdidos, 444 conservados), por encima del 15 %.
  - Pérdidas en el resto de celdas: P 5-15 829/1535, P > 15 5009/5316, S 5-15 583/858, S > 15 3251/3409.
  - La pérdida no se concentra en una franja de SNR, porque es parecida en todas las celdas (hecho medido). Afecta a
    los eventos sin un donante fuerte a ≤ 3 km. Que sean sobre todo los alejados de los grupos de eventos grandes de
    la mitad v3 es una hipótesis, sin probar: se cerraría con un mapa de los eventos con y sin donante. **El "Pasa" vale para los eventos con donante,
    no para toda la ventana.**

**Criterio original sobre los mismos bloques: Falla (V5-COVERAGE, O-desc, descriptivo; regla 19).** Con el
criterio original de V4 sin reponderar, sobre los mismos 10 775 bloques comunes, la confirmación da **Falla** en las
celdas ≤ 5: P −0.177 [−0.254, −0.097] y S −0.202 [−0.280, −0.122] (`../V5-COVERAGE/out/odesc.txt`, rama
claude/v5-coverage).
- Dentro de ≤ 5 hay 325 bloques inyectados en 0-2 en P, frente a 5 reales (hecho medido). La primera explicación,
  "el generador reparte la SNR de forma más dispersa", queda retirada: la dispersión entre estaciones es la misma.
- **Hipótesis en prueba** (`../V5-COVERAGE/record_snr.py`): las dos SNR tienen definiciones distintas (regla 27). La
  real tiene en el numerador señal más ruido, con un suelo de unos 3 en una estación con solo ruido. La etiqueta tiene
  solo la señal y puede bajar casi a 0.
- **Resultado de esa prueba (V5-COVERAGE `record_snr.py`, `out/record_snr_confirm.txt`):** con la SNR de registro
  en los dos brazos, el criterio original sigue dando **Falla** en ≤ 5: P −0.215 [−0.291, −0.135] y S −0.233
  [−0.312, −0.151], razón de sd P ≤ 5 1.95. La definición de SNR explica el montón de bloques en 0-2, pero no la falla.
- **Alcance que queda (regla 19, corregido 2026-12-26 ~22:45 UTC):** el "Pasa con cobertura parcial" vale **solo**
  con la SNR de etiqueta y en bloques comunes reponderados. Con la SNR de registro, que es la que se ve en datos
  reales, el generador **falla en SNR ≤ 5 y no sostiene afirmaciones ahí**. Por encima de 5 no hay celda fuera de
  tolerancia con ninguna de las dos definiciones. Se informa con las dos definiciones hasta que el dueño elija una
  (punto a, por el coordinador). La causa, fidelidad (H1) o selección del analista (H2), está en prueba (V5-COVERAGE,
  "Prueba H1 frente a H2").

**Lo que no prueba y lo que queda cerca del límite (regla 15):**
- El alcance es el declarado: forma de onda a igual SNR, en las estaciones que el analista picó en el evento y en el
  donante. No valida las estaciones débiles sin pick en las que P1 también inyecta.
- Es una red y una región. Hi-net sigue pendiente, porque la descarga está parada por los cortes de NIED.
- La dispersión temporal de los picks inyectados en P ≤ 5 es 1.85 veces la real. Pasa la tolerancia, pero su IC
  llega a 2.41, por encima del límite. Lo mismo, más moderado, ocurre en P > 15 (1.37). Es un hecho medido: el
  generador da más dispersión de tiempos en P que los datos reales. Cualquier número de P1 que dependa de la
  precisión del tiempo de P con SNR baja debe citarlo.
- Este criterio llega tras tres Fallas del criterio original (V-3, su repetición y V4). El cambio de criterio fue
  declarado y aprobado por el dueño antes de esta ventana (regla 14), pero el registro debe mostrar los cuatro
  intentos (regla 28).

**Descriptivo sin S de TOW2 (declarado antes):** S 5-15 pasa de −0.025 a −0.004, después de quitar 2 bloques reales y
21 inyectados de TOW2. S ≤ 5 y S > 15 no cambian de forma apreciable. Es el mismo patrón que se vio en V4.
