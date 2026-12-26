# V4-GEN-FIX: resultado en Ridgecrest (26 de diciembre de 2026)

Corrida única según `card.md` (revisada en ad8b83a; el punto F de pares no toca esta validación). Código en
`run.py` (etapas `count`, `picks` y `report`), semilla 20261228 y bootstrap 20261128 por grupos de donante.
Salidas en `out/`: `report_ridgecrest.txt` (se reproduce byte a byte), `picks_ridgecrest.json.gz`,
`count_ridgecrest.txt` y `noise_supply.txt`. Datos: `data/cards/ridgecrest_2019_isolated_d3_ext.md`.

## Lectura según la ficha

**Zona: Falla con cobertura parcial** (solo Ridgecrest).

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
| P | 0.649 (n 148, SNR media 3.87) | 0.408 (n 466, SNR media 2.58) | 0.601, brecha −0.048 |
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
- **Hallazgo menor:** la etiqueta llegó a separarse hasta un 50 % del objetivo en algún evento. La mediana del informe
  principal es 1.0000, y la causa está sin investigar [pendiente].
- **Conclusión:** el arnés no fabrica una brecha cuando no la hay. La Falla no se explica por un error de
  implementación, sino por la comparación: bloques distintos y composición de SNR.

**4. Qué significa [hipótesis]:**
- Tal como está escrito, el criterio compara conjuntos de bloques distintos y franjas anchas sin igualar la mezcla.
- Un criterio que compare solo las estaciones picadas en los dos eventos y a igual SNR de bloque (subfranjas o
  reponderación) mediría la fidelidad de la forma de onda. Aquí daría un resto de unos −0.05, dentro de la tolerancia
  de 0.10.
- Cambiarlo es un cambio de criterio posterior a los datos (regla 14): lo decide el dueño y debe confirmarse con datos
  nuevos.
