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

## Ajustes de la revisión de a4a8e04 (escritos antes de correr)
- **A. Bootstrap y dependencia.** En todas las variantes, el bootstrap se agrupa por componente conexa del grafo
  donante–objetivo. Esto importa en D+, donde un evento puede ser a la vez objetivo y donante dentro de la ventana de
  medida. Cada variante informa también el número de componentes y el efecto de diseño de la medida 1 en las celdas
  ≤ 5, medido como en `plan_confirm.py`.
- **B. Q3.** Informa la fracción de potencia de ruido propio del donante (c²; 6 % con c = 0.25 y hasta 11 % con c =
  0.33) en la mediana y el p90 de los eventos. El tope c ≤ 0.25 es una regla registrada del generador, así que si Q3
  gana necesita el visto bueno del dueño **antes** de la confirmación (regla 20).
- **C. S3, controles que pueden fallar.**
  1. **Código de la media:** tres copias del mismo evento deben dar correlación ≥ 0.999. Esto solo comprueba la media.
  2. **Fidelidad de la pila:** sobre 30 tríos de eventos reales de la mitad v3 con S−P de analista conocido, en cada
     estación con P y S picados, la pila alineada en P se compara con cada miembro. Pasa si la mediana de la
     correlación es ≥ 0.6 en la ventana P [−0.5, 2] s y en la ventana S, y si el desfase de la S de la pila respecto
     del S−P medio del trío es ≤ 0.1 s.
  3. Si (2) falla, se prueba **S3b**, que alinea P y S por separado: el tramo P en el P y el tramo S en el S, empalmados
     en el punto medio. (2) se repite para S3b. Si también falla, S3 y S3b quedan fuera sin medir y se informa.
  4. Si S3 o S3b gana, la tarjeta al dueño dirá que el donante es un **promedio sintético de eventos reales**, no la
     forma de onda de un evento real.
- **D. Si nadie gana.**
  - Si ninguna variante sube 10 puntos la cobertura de eventos, o ninguna de las medidas sale "Pasa", se queda B,
    se informa "Pasa con cobertura parcial" (lo de V4) y no hay confirmación.
  - C solo puede ganar si se mide en el paso 2 como las demás; nunca gana solo por cobertura.
  - El umbral de 10 puntos y el número de variantes probadas (10: B, R5, R8, U20, Uinf, D+, Q3, S3/S3b, Bst, C) van
    al libro de uso de datos.
- **E. Cobertura que quita la etiqueta.** Con los datos de V4, la etiqueta desaparece si quedan sin donante menos del
  25 % de los eventos (hoy 40 %) y se pierde menos del 15 % de los bloques reales de cada celda ≤ 5 (hoy 38 % en P y
  40 % en S). El recuento del paso 1 dirá de antemano si alguna variante puede llegar; si ninguna llega, el objetivo
  pasa a ser la mayor cobertura que mantenga "Pasa", y se informa.

## Punto (h) de la auditoría de la regla 44: criterio original con donantes de la misma estación
Comprueba que el criterio corregido no es más laxo que el original. Se mide de dos formas, ambas con la vara original
de V4 (tasa por franja sin reponderar, tolerancias 0.10, [0.5, 2] y 0.10):
1. **O-desc (descriptivo, ya, sin PhaseNet nuevo):** sobre los picks de la confirmación ya leídos
   (`../V4-GEN-FIX/out/confirm_picks_ridgecrest.json.gz`), el criterio original restringido a los bloques comunes, es
   decir, a las estaciones con pick de analista en el objetivo y en el donante, **sin reponderar**. Se informa la zona.
2. **Bst (variante medida en el paso 2):** el donante debe tener pick de analista de P y de S en todas las estaciones
   donde el objetivo lo tiene. Así los dos brazos contienen los mismos bloques por construcción. Se juzga con el
   criterio original **y** con el corregido. Entra en la regla de elección como las demás; con ella el número de
   variantes sube a 10.
- **Adenda de la revisión de d73d301.** Si Bst falla con el criterio original y pasa con el corregido, el informe da
  la mezcla de subfranjas de cada brazo en las celdas afectadas. La diferencia puede deberse a la composición y no a
  la fidelidad.

## Variante nueva tras O-desc (declarada el 2026-12-26 ~19:20 UTC, después de ver O-desc y antes de medirla)
O-desc mostró que, con el mismo SNR_med de red, el donante escalado reparte la SNR entre estaciones de forma más
dispersa que el objetivo. Por la regla 44, se añade una variante que ataca esa causa sin bajar la vara:
- **Mprof:** entre los donantes elegibles de D+ (radio 3 km, mismas reglas de SNR y usos), se elige el que minimiza
  la distancia entre perfiles de SNR por estación, no el más cercano. Distancia = mediana de |log10(SNR_d·c) −
  log10(SNR_e)| en las estaciones comunes. Se juzga con el criterio corregido **y** con el original; el objetivo es
  que también pase el original.
- **Control (regla 40):** si el donante elegido es el propio evento, con c = 1, la distancia vale 0. Se comprueba con
  una prueba unitaria.
- Con ella son 11 variantes. Como la añadí después de ver O-desc, si gana su confirmación con datos nuevos es la única
  prueba que cuenta.

## Prueba H1 frente a H2 (diagnóstico; escrita el 2026-12-26 ~22:40 UTC, antes de correrla)
**Pregunta.** Con una sola definición de SNR (la de registro), el inyectado se pica menos que el real en ≤ 5 (ver
`result.md`). Hay dos explicaciones posibles:
- **H1, fidelidad:** el donante escalado es de verdad más difícil de picar.
- **H2, selección:** los bloques reales débiles solo entran si el analista los picó.

**Diseño** (`allblocks.py`). Repite la inyección de la confirmación con la misma semilla (20261231), los mismos
eventos y PhaseNet. La diferencia es que se evalúan **todas** las estaciones con datos:
- La llegada de referencia es el pick de analista si existe y, si no, la del modelo 1-D (`media.first_arrival`, P y
  S), en los dos brazos (objetivo y donante).
- La SNR se mide con la definición de registro, `card_snr(x, x)`, en los dos brazos.
- Cada bloque lleva una marca: con pick de analista o predicho.

**Predicciones**, escritas antes de correr. Se miran sobre todos los bloques, en las celdas ≤ 5 reponderadas a la
mezcla real de subfranjas de registro:
- **H2 se sostiene** si la brecha en ≤ 5 queda en |d| ≤ 0.05 en P y en S, y la tasa real en ≤ 5 baja al menos 0.10
  respecto de la tasa con solo picks de analista.
- **H1 se sostiene** si la brecha en ≤ 5 sigue siendo ≤ −0.10 en P o en S.
- Entre las dos, el resultado es mixto y se informa tal cual.

**Controles:**
- **Positivo:** el brazo pos frente al real, en todos los bloques, con |d| ≤ 0.02 por celda.
- **Del modelo de llegada:** en los bloques con pick de analista, se mide el residuo del modelo 1-D (mediana de
  |modelo − analista|) en P y en S. Si en P pasa de 0.5 s, la parte predicha no es interpretable y se informa así.

**Memoria:** corre después de la medida de D+, nunca a la vez que otra corrida de PhaseNet.

## Variante preparada por si sale H1: donante de magnitud parecida (Mmag)
- Mismas reglas que D+, pero entre los donantes elegibles se elige el de |M_d − M_e| mínima, y la distancia solo
  desempata.
- Como la SNR propia exige un donante fuerte, se relaja la razón solo dentro de lo ya permitido: SNR ≥ max(32, 4 ×
  objetivo), sin cambios.
- Se juzga con los dos criterios y con las dos definiciones de SNR.
- Otras opciones razonables si H1 persiste, pendientes de diseño: un filtro de corrección espectral por la diferencia
  de magnitud (cociente de espectros tipo Brune) y donantes de la misma familia de eventos.

### Ajustes tras la revisión de c2847ae (antes de correr)
1. **Dónde va el donante.** La inyección coloca el registro completo del donante en una ventana de ruido, sin moverlo
   por estación (`V4-GEN-FIX/run.py`, `V3.place` con un solo desplazamiento de red). Su llegada verdadera en cada
   estación es, por tanto, la del propio donante. La referencia del brazo inyectado es el pick de analista del donante
   o, si no lo hay, **la llegada 1-D del donante**, con el mismo tipo de error de modelo que en el brazo real. Por
   construcción, la referencia 1-D no es exacta en ningún brazo. Esto no se da por supuesto: se mide en el punto 2.
2. **Medida del sesgo.** Segunda corrida `--ref model`, con la llegada 1-D en todas las estaciones, sobre los
   primeros 600 eventos (mismo orden y semilla). En los bloques con pick de analista en los dos brazos y SNR de
   registro ≤ 5, se calcula la tasa con referencia de analista menos la tasa con referencia 1-D, por brazo. Si las
   dos diferencias difieren en más de 0.03, la lectura de los bloques predichos no se interpreta.
3. **Tolerancia.** Las semiventanas de pick son 1.0 s en P y 1.5 s en S, mayores que la mediana del error 1-D en S
   (0.41 s en la prueba de 3 eventos; p90 0.84 s). El informe da la fracción de bloques de analista con error mayor
   que la semiventana. Si en S pasa del 10 %, se da también una lectura con semiventana S de 2.5 s, valor fijado
   ahora.

## Variantes en el marco de V6 (declarado 2027-01-01, antes de correrlas)
Las corridas de variantes de arriba usan la SNR de etiqueta y los bloques del analista (marco V4). El dueño fijó una sola
SNR, la de registro (2026-12-26 23:35Z), y V6 juzga con todas las estaciones y la regla A. Para que las variantes se
comparen con la misma vara que V6:
- Guion `v6frame.py`: reutiliza las etapas count/picks/report de `V6-GEN-CONFIRM/run.py` sin tocarlas (mismos
  umbrales, controles, regla A y zonas), y solo cambia el radio, el tope de usos y el conjunto de donantes de la variante,
  como en V5.
- Datos: ventana V4 (Ridgecrest 08-08..08-22), ya usada. Sirve SOLO para elegir variante y nunca es evidencia.
- Semilla 20261232 (la de selección de V5).
- Orden: primero D+, la única con cobertura completa en el marco V4 (8.6 % sin donante). Después, cualquier otra variante
  que en el marco V4 quede Pasa o Cerca. Bst queda fuera porque su regla de donante no es compatible con V6.
- Regla de elección, escrita antes de correr: gana la variante con zona Pasa y menos eventos sin donante. Si ninguna
  pasa, se informa y no se elige ninguna. La ganadora se confirma una sola vez en una ventana nueva, que se anota antes
  en el libro de uso de datos, porque 09-05..09-18 ya la gastó V6.
- Comprobación hecha: `count` para D+ da los mismos 156 eventos sin donante que el marco V4.
- Control de sesgo 1-D (revisión de cc46e4d): cada variante corre también `picks --ref model --limit 600`, como V6. Sin
  esa corrida el informe de V6 declara la zona no válida.
- Donantes de D+: como en V5, un objetivo de la ventana V4 puede donar a otro objetivo de la misma ventana, nunca a sí
  mismo. El conjunto es la mitad v3 de D-3 más los aislados de V4 y de la confirmación de V4.
- Número de comparaciones sobre la ventana V4 en este marco: como máximo 5 variantes (D+, Uinf, R8, U20, R5). Solo corren
  las que en el marco V4 quedaron Pasa o Cerca. Se informa cuántas corrieron.
- Ventana de la confirmación única de la ganadora: Ridgecrest 2019-09-19 a 10-02 (14 días UTC, red CI, de desarrollo,
  no reservada según `data/reserved/reservation.json`). Su fila ya está en el libro de uso de datos como apartada y no leída.

### Resultado de la cola en el marco V4 y orden en el marco V6 (escrito 2027-01-01 19:30 UTC, antes de leer nada del marco V6)
Sobre la ventana V4 (ya usada), con el criterio corregido todas las variantes dan Pasa: D+ con cobertura completa
(8.6 % sin donante), y Uinf, R8, U20 y R5 con cobertura parcial (22.5, 22.8, 26.0 y 27.5 % sin donante). Con el
criterio original todas fallan. Bst da Cerca con cobertura parcial. Las cinco primeras cumplen la condición de correr en
el marco V6. Como la regla de elección premia la Pasa con menos eventos sin donante, se corren en ese orden (D+, Uinf,
R8, U20, R5) y se para en la primera que dé Pasa, porque ninguna de las siguientes podría ganarle. Se informa cuántas
corrieron.
Precisiones de la revisión de 40d1d73 (escritas antes de leer el informe de D+):
1. "Pasa con cobertura parcial" cuenta como Pasa para esta regla.
2. Solo se para en una Pasa. Con Cerca, Falla o "no válido" se corre la siguiente variante.
3. Antes de correr cada variante se comprueba que su recuento sin donante en el marco V6 es igual al del marco V4. Ya
   está comprobado para las cinco (`count`): D+ 156 (0.086), Uinf 407 (0.225), R8 413 (0.228), U20 470 (0.260) y
   R5 498 (0.275). Todas coinciden con sus informes del marco V4.
El informe final da las dos lecturas: el marco V6 y el criterio original, con el que fallan todas las variantes.


## Confirmación única de D+ (escrita 2027-01-01 23:20 UTC, antes de bajar ningún dato; corre solo si el dueño dice que sí)
**Aprobación del dueño:** eligió "Sí, gastar 09-19..10-02 en D+" en la tarjeta "¿Confirmamos la variante D+ del simulador
con una ventana nueva de Ridgecrest?", el 2027-01-01 a las 23:12:01 UTC. Queda anotado antes de leer ningún resultado.
- Datos: Ridgecrest 2019-09-19 a 10-02 (14 días UTC, red CI), apartados en el libro y no leídos. Catálogo, selección y
  descarga con `tools/data/ridgecrest_isolated.py --day0 2019-09-19 --ndays 14`, con los mismos filtros que V4 y V6
  (aislados ±30 s y 30 km, SNR_med ≥ 8, las 11 estaciones), en la carpeta /home/user/v7work. La cuenta de objetivos y de
  bloques sale antes de PhaseNet.
- Generador: D+ tal como se eligió. El conjunto de donantes es la mitad v3 de D-3 más los aislados de la ventana V4
  (08-08..08-22) y de la confirmación de V4 (08-22..09-04), todos ya usados y solo de lectura. Radio 3 km, tope de 10 usos,
  cociente 4, SNR de registro, pares por amplitud. Ningún objetivo de la ventana nueva es donante.
- Criterio: el de V6 sin ningún cambio (medidas 1-3, tolerancias, controles, regla A, zonas, cobertura parcial > 25 % de
  eventos sin donante o > 15 % de bloques ≤5 perdidos). Comandos: `V6-GEN-CONFIRM/run.py count|picks|report --net ridgecrest
  --work /home/user/v7work --donors <carpeta D+>`, más la corrida de sesgo `--ref model --limit 600`. Semilla 20261234.
- Potencia (regla 30): V6 Ridgecrest tuvo EE ≈ 0.012 en la medida 1 en las celdas ≤5, con todas las estaciones. Con un
  número de eventos parecido (1,105 en V6), P(Pasa | brecha 0) ≈ 1 y P(Pasa | brecha −0.12) ≈ 0. El n real se escribe
  tras la cuenta y antes de PhaseNet. Si alguna celda ≤5 baja de 150 bloques, se juzga igual y se informa su potencia.
- Lectura: Pasa sostiene que D+ reproduce las tasas de pick reales con todas las estaciones y SNR de registro en
  Ridgecrest, cubriendo casi todos los eventos. No dice nada de Hi-net. Cerca: decide el dueño. Falla: se registra como
  negativo para D+, y el resultado V6 (72 % de cobertura) sigue siendo el que vale. Se informan también los avisos de la
  elección: el IC de la medida 2 en S ≤5 y la brecha descriptiva de P ≤5 en los bloques del analista.

### Recuento de la confirmación de D+ (2027-01-02 ~02:15 UTC, antes de PhaseNet; la regla no cambia)
`out/dplus_confirm_count.txt` (guion `dplus_confirm.py`, que aplica el conjunto de donantes de D+): de 825 objetivos
aislados, 80 quedan sin donante (0.097). Bloques ≤5 con donante: los de ese archivo. Ningún objetivo de la ventana nueva
está en el conjunto de donantes: el guion lo comprueba con un assert.
**Corrección (regla 19):** el commit 40b0d2b decía 202 sin donante (0.245) y sacaba de ahí un "hallazgo". Era un error
mío: ese recuento se hizo con `V6-GEN-CONFIRM/run.py count` sin el conjunto de donantes de D+, es decir, con el conjunto
base. El hallazgo queda retirado. La cobertura de D+ en la ventana nueva (90 %) es parecida a la de la ventana V4 (91 %).
Potencia: con este n, el EE de la medida 1 en las celdas ≤5 es ≈ 0.012-0.014 y P(Pasa | brecha 0) ≈ 1. El corte de uso
de las 23:20-02:00 UTC llegó antes de PhaseNet, así que no se leyó nada.
