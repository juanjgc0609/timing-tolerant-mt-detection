# V5-COVERAGE: cubrir los eventos sin donante sin bajar la vara (regla 44)

Ficha escrita el 2026-12-26 a las ~18:55 UTC, antes de correr nada.

**Motivo.** La confirmación V4 dio "Pasa con cobertura parcial" (`../V4-GEN-FIX/result.md`): el 40 % de los eventos
quedó sin donante y se perdió cerca del 40 % de los bloques reales ≤ 5.

**Pedido del dueño (2026-12-26 18:44 UTC, regla 44):** "todos los posibles caminos y ver cuál sirve... no
simplemente ir reduciendo el nivel o la vara". Limitar a SNR > 5, o dejarlo solo como simulación, reduce lo que se
afirma, así que no está entre las variantes.

## La vara no cambia
- Criterio corregido de V4, idéntico al de `../V4-GEN-FIX/card.md` ("Confirmación"): bloques comunes, reponderación
  por subfranjas, tolerancias 0.10, [0.5, 2] y 0.10, mismas zonas y controles, bootstrap por grupos de donante.
- Etiqueta "cobertura parcial", también idéntica: más del 25 % de eventos sin donante, o más del 15 % de los bloques
  reales de una celda ≤ 5 perdidos.
- Regla de escala sin cambio: el donante se escala para igualar la SNR_med de la etiqueta, con tope c ≤ 0.25, salvo
  en la variante Q, que lo declara.

## Variantes (todas se miden; regla 28)
| Id | Qué cambia respecto de V4 (radio 3 km, 10 usos, SNR ≥ max(32, 4 × objetivo), donantes de la mitad v3 de D-3) |
|:--|:--|
| B | Ninguno (base, para comparar) |
| R5, R8 | Radio horizontal y vertical de 5 km y de 8 km |
| U20, Uinf | Tope de usos por donante de 20, o sin tope |
| D+ | Más donantes de otros periodos: también los aislados de 2019-08-08..08-22 y 08-22..09-04, que ya se usaron como objetivo, siempre distintos del evento objetivo |
| Q3 | Razón 3 en vez de 4 (tope c ≤ 0.33). Arriesga volver a mezclar ruido doble, y las medidas lo dirán |
| S3 | Donante apilado: media de los 3 eventos más cercanos de la mitad v3, alineados en el P de analista por estación, con su SNR propia medida en la pila |
| C | Combinación de las variantes que pasen, si mejora la cobertura |

## Datos y orden
1. **Recuento de cobertura sin PhaseNet** para cada variante, con los datos ya leídos. Objetivos: los aislados de
   2019-08-08..08-22 (V4) y de 08-22..09-04 (confirmación). Datos: eventos con donante, bloques reales perdidos por
   celda y número de grupos.
2. **Medidas con PhaseNet** sobre los objetivos de V4 (2019-08-08..08-22, ya usados), con la semilla 20261232, para
   las variantes que suban la cobertura de eventos al menos 10 puntos sobre B. Si D+ usa como donantes eventos de la
   ventana de confirmación, estos se tratan como datos de desarrollo ya usados.
3. **Elección**, con regla fijada aquí: entre las variantes con zona "Pasa" y controles en orden, gana la de mayor
   cobertura de bloques reales ≤ 5 (la peor de P y S). Si hay empate a 2 puntos, gana la más simple, en el orden
   B < U < R < D+ < Q3 < S3 < C. Todas se informan.
4. **Confirmación de la ganadora** con datos nuevos: Ridgecrest 2019-09-05..09-18. Esa ventana se apartó en el libro
   de uso como ampliación de V4 y no se leyó; no está reservada (red CI, de desarrollo). Corrida única, con el
   recuento en un commit antes de PhaseNet. Se lee "Pasa", "Cerca" o "Falla", con o sin cobertura parcial.

## Potencia
Se calcula con `plan_confirm.py` para la ganadora y con su cobertura real, antes de la confirmación.

## Controles (regla 40)
Los mismos positivo y negativo de V4 en cada variante. Para S3, además, una comprobación con verdad conocida antes de
medir: una pila de tres copias del mismo evento debe reproducir el evento, con correlación ≥ 0.999.

## Sin efecto sobre P1
P1 no espera a esto. Si una variante gana y se confirma, el alcance del generador se amplía mediante una enmienda.
