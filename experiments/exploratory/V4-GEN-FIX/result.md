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

## Diagnóstico (descriptivo; no cambia la lectura)

Guion `diag.py`, salida `out/diag_ridgecrest.txt`. Solo lee los picks de esta corrida.

- **A igual SNR de bloque, el generador arreglado ya se parece al dato [hecho medido].** Si la franja ≤ 5 inyectada se
  repondera con la mezcla real de subfranjas, la brecha es −0.001 en P y −0.000 en S, frente a −0.053 en V-3. Por
  subfranja, las diferencias van de −0.07 a +0.13, con muestras reales pequeñas.
- **La brecha viene de la composición, más fuerte que en V-3 [hecho medido]:**
  - La franja ≤ 5 inyectada tiene 1625 bloques P de SNR media 1.99. La real tiene 178 bloques de SNR media 3.84.
  - El 58 % de los bloques inyectados ≤ 5 cae en (0, 2], donde casi no hay bloques reales: 4.
  - El arreglo iguala la SNR de red (mediana), pero no la de cada estación. Por bloque, la etiqueta inyectada vale
    0.63 veces la SNR real (cuartiles 0.30 y 1.25).
  - Quitar los 109 eventos topados no cambia el cuadro.
- **Causa de la dispersión por estación [hipótesis]:** el donante tiene otro patrón de radiación y otros efectos de
  sitio, y el ruido nuevo de cada estación no es el del evento real. Lo cerraría una comparación por estación de las
  SNR de donante y objetivo.
- **Lectura:** el criterio compara franjas anchas sin igualar la mezcla dentro de ellas, como ya anotó el registro de
  aprendizaje el 26-12. Tal como está escrito, el criterio mide la composición de SNR por estación del generador, no
  solo la fidelidad de la forma de onda. Cambiarlo ahora sería cambiar un criterio después de ver los datos (regla 14):
  lo decide el dueño y necesitaría datos nuevos para confirmarlo.
