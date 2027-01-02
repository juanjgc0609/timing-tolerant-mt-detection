# V6-GEN-CONFIRM: confirmar el generador con todas las estaciones y la SNR de registro (BORRADOR, 2026-12-27)

**Estado:** el dueño eligió "Sí, Ridgecrest y Hi-net" (tarjeta, 2026-12-27 03:32 UTC). **No se lee ningún dato nuevo
hasta que la revisión apruebe esta ficha.** No se ha descargado ni leído ningún dato nuevo para escribirla.

## Por qué
- La confirmación de V4 (Ridgecrest 08-22..09-04) falla en ≤ 5 con la SNR de registro cuando se comparan solo los
  bloques con pick de analista.
- La prueba H1/H2 (`../V5-COVERAGE/result.md`, diagnóstico sobre esos mismos datos) mostró que, con todas las
  estaciones, la brecha en ≤ 5 es P −0.008 y S +0.016, con todos los controles pasando. La falla venía de la selección
  del analista.
- Eso es un diagnóstico sobre datos ya usados. Esta ficha lo confirma una sola vez sobre datos nuevos, en dos regiones
  (regla 35).

## Cambio de criterio declarado (regla 14; necesita el visto bueno del dueño)
1. **La medida 1 (tasa de pick) se calcula sobre todas las estaciones con datos**, no solo sobre los bloques que el
   analista picó en los dos brazos.
   - Referencia: el pick de analista donde existe y, si no, la llegada 1-D, en los dos brazos. En el inyectado, la del
     donante.
   - Semiventanas sin cambio: P 1.0 s y S 1.5 s.
2. **SNR de registro (SNR_rec) en los dos brazos**, la única definición desde el 27-12 (decisión del dueño del 26-12
   23:35 UTC).
3. **Generador:** `snr_def="record"` y `pair_scale="amplitude"`, declarados aunque aquí solo haya eventos aislados.
   Los topes de escala se informan por subfranja, con la mezcla alcanzada.
4. **Sin cambio:**
   - las tolerancias (medida 1: |Δ| ≤ 0.10; medida 2: razón de sd en [0.5, 2]; medida 3: |Δf_an_w| ≤ 0.10);
   - las zonas Pasa / Cerca (fuera por menos de 1.5 × tolerancia; decide el dueño) / Falla;
   - la reponderación a la mezcla real de subfranjas (0-2, 2-3, 3-4, 4-5; 5-7, 7-10, 10-15; > 15);
   - el bootstrap agrupado por donante (10 000 réplicas);
   - el donante (mitad v3, SNR_med ≥ max(32, 4 × objetivo), ≤ 3 km, tope de escala 0.25, hasta 10 usos por donante).
   - Las medidas 2 y 3 se siguen calculando sobre los bloques comunes con pick de analista, como estaban registradas,
     porque necesitan el tiempo del analista. Como descripción se informan también con todas las estaciones.

## Datos (comprobados en `docs/DATA_USE_LEDGER.md`, 2026-12-27)
- **Ridgecrest 2019-09-05..09-18** (14 días UTC, CI, las 11 estaciones de D-3). No figura en el libro: sin usar. No
  está reservada (la reserva es Kīlauea 2024 y Magna 2020). Se baja de scedc-pds como las ventanas anteriores.
- **Hi-net 2012, 93 aislados de la mitad v3** (D-3 Hi-net, 2012-09-03..09-17 JST; isolated.json sha256 67f81c8e…).
  - Para V-3: sin usar. Solo se corrieron la descarga, la SNR por estación y la comprobación de que las ventanas
    están completas.
  - La mitad gcal (80) es de GCAL y aquí no se toca.
  - No se solapa con el registro gastado "Hi-net 2012 swarm, evaluation" (otro registro, 2012-09-02).
  - Los donantes de Hi-net salen de la misma mitad v3 (SNR_med ≥ max(32, 4 × objetivo), ≤ 3 km); el objetivo nunca es
    su propio donante. Corre en el portátil.

## Potencia (regla 30)
Regla de decisión: la estimación puntual de cada celda dentro de la tolerancia. Para una celda ≤ 5 reponderada, con n
bloques reales por brazo y tasa p, el error típico de la brecha es ≈ √(2p(1 − p)/n · deff), con deff de 0.95 a 1.16
medido en la confirmación.
- **Ridgecrest.** En la H1/H2 (1114 eventos) hubo unos 3650 bloques ≤ 5 por fase en todas las estaciones, con
  p ≈ 0.25-0.38. Para 14 días nuevos se esperan del mismo orden. El error típico es ≈ 0.012 y P(|Δ̂| ≤ 0.10) ≈ 1,
  tanto si la brecha es 0 como si es −0.05.
- **Hi-net.** Supuesto declarado: el 30 % de los bloques estación-fase en ≤ 5, como en Ridgecrest. Eso da
  93 × 7 × 0.30 ≈ 195 bloques por fase. Con p ≈ 0.25 y deff 1.16, el error típico es ≈ 0.047.
  - P(|Δ̂| ≤ 0.10) = 0.97 si la brecha es 0, y 0.85 si es −0.05.
  - Las dos fases a la vez: 0.93 y 0.73.
  - **El n real se cuenta antes de correr PhaseNet**, solo con la SNR de registro por estación (no son picks). Si
    alguna celda ≤ 5 queda por debajo de 150 bloques, la celda se juzga igual y se informa su potencia. Ampliar a
    10-01 exige bajar más datos, y eso necesita otro visto bueno del dueño.
- **Corrección por dos pruebas.** La conclusión conjunta ("el generador es realista en las dos regiones") exige Pasa
  en las dos. Es una prueba de intersección-unión, así que el riesgo de un Pasa conjunto falso no crece y no hace falta
  corregir el nivel. Lo que baja es la potencia conjunta: ≈ 0.93 si la brecha es 0, y ≈ 0.73 si es −0.05 en Hi-net. Se
  informa cada región por separado.

**Riesgo de un Pasa falso** (revisión de f7474b5). Es la probabilidad de que una celda dé |Δ̂| ≤ 0.10 cuando la
brecha verdadera es Δ, con la misma aproximación normal:

| Δ verdadera | 0 | −0.05 | −0.08 | −0.10 | −0.12 | −0.15 | −0.20 |
|:--|--:|--:|--:|--:|--:|--:|--:|
| Hi-net (EE 0.047) | 0.97 | 0.86 | 0.66 | 0.50 | **0.34** | 0.14 | 0.02 |
| Ridgecrest (EE 0.012) | 1.00 | 1.00 | 0.95 | 0.50 | 0.05 | 0.00 | 0.00 |

En Hi-net, una brecha real de −0.12 pasaría con probabilidad 0.34. Por eso **cada celda se informa con su IC del 95 %
(bootstrap agrupado por donante) junto a la zona**. Si el IC de una celda que pasa llega más allá de ±0.10, el informe
dice que esa celda pasa por la estimación puntual, pero que el IC no descarta una brecha fuera de tolerancia. La zona
no cambia por eso: la regla registrada es la estimación puntual.

## Controles (regla 40), antes de que cuente la cifra
- Positivo: pos frente a real, |d| ≤ 0.02 por celda.
- Negativo: neg, el donante con tiempos alterados, tiene que salir fuera.
- Modelo de llegada: mediana de |1-D − analista| ≤ 0.5 s en P, y fracción fuera de la semiventana ≤ 10 % en S (si no,
  lectura con S 2.5 s).
- Sesgo de la referencia 1-D: corrida `--ref model` sobre los primeros 600 eventos (todos en Hi-net). La diferencia
  entre brazos tiene que ser ≤ 0.03.

## Si fallan solo las medidas 2 o 3 (escrito antes; revisión de f7474b5)
**Aprobada por el dueño** (2026-12-27 03:34 UTC, respondiendo a la pregunta del coordinador sobre esta regla:
"siiii"). Es un cambio de criterio (regla 14), aprobado antes de leer ningún dato nuevo.
Las medidas 2 (razón de sd del residuo) y 3 (Δf_an_w) se juzgan, como estaban registradas, sobre los bloques comunes
con pick de analista. Ahí pesa el mismo sesgo de selección que encontró la H1/H2. Si la medida 1 pasa y falla solo la
2 o la 3:
- Si su versión con todas las estaciones (descriptiva, con la referencia 1-D) queda dentro de tolerancia, la zona es
  **Cerca**, no Pasa. El informe la etiqueta como posible efecto de selección: es una hipótesis, no un hecho. El dueño
  decide.
- Si su versión con todas las estaciones también queda fuera, la zona es **Falla**, por esa medida.
- **Aclaración antes de leer datos nuevos** (2026-12-27 ~04:00 UTC, pendiente de revisión y del dueño). La línea
  anterior es más dura que la regla registrada en un caso: una sola medida fuera por menos de 1.5 × su tolerancia da
  Cerca con la regla registrada y Falla con esa línea. Además, la tarjeta del dueño decía "si fallan solo esas, queda
  cerca". Por eso se propone que, si la versión con todas las estaciones también queda fuera, se aplique la regla
  registrada sin cambio (Cerca si es una sola medida y queda por debajo de 1.5 ×; Falla en otro caso). Así la regla A
  no endurece ni relaja nada fuera de su propio caso. Se detectó con la comprobación del arnés sobre datos ya usados
  (`out/harness_check_v4confirm_data.txt`), no con datos nuevos.

## Qué se concluye
- **Pasa en las dos:** el generador reproduce la tasa de pick real en todas las franjas de SNR_rec, incluida ≤ 5, en
  eventos aislados de dos redes. Así puede sostener afirmaciones por franja con la SNR de registro. Alcance: tasa de
  pick con PhaseNet, eventos aislados, Ridgecrest y Hi-net.
- **Pasa en una y Cerca o Falla en la otra:** realismo demostrado solo en la red que pasa. Las afirmaciones en la otra
  red y en ≤ 5 quedan sin respaldo, y el dueño decide.
- **Cerca:** el dueño decide con las cifras.
- **Falla:** H2 no basta para explicar la brecha en esa red. Eso no refuta H2: solo dice que, con todas las
  estaciones, en esa red queda una brecha. Antes de registrar el negativo se hace una auditoría del arnés con verdad
  conocida (regla 39). El generador no sostiene afirmaciones en ≤ 5 en esa red, y se prueba H1 con la variante Mmag ya
  declarada.

## Semillas y salidas
- Semilla 20261233.
- Guiones: `../V5-COVERAGE/allblocks.py` (modo de confirmación, que se añade antes de correr) y el informe con las
  zonas.
- Salidas en `out/`. Copias de los picks en /mnt/project-files/v3-realismo/v6/.

## Hi-net: potencia con el n real, escrita antes de leer ningún pick (2026-12-27 ~08:00 UTC; la regla no cambia)
Recuento del portátil (paso a, commit 52f74730): 93 objetivos v3, 21 sin donante (0.226) y **59 bloques ≤ 5 por
fase**, por debajo de 150. v6/isolated.json tiene sha256 48eec9a4bc9e48c3c0e15a9f2d490fde56e7290c3922efc7a95ea6cc6c0ee458:
93 eventos v3 y ninguno gcal. La celda se juzga igual, como dice la ficha. Cálculo con la fórmula de `confirm.power`,
n = 59, P p ≈ 0.25 deff 0.95 y S p ≈ 0.40 deff 1.16. Los valores son P(|Δ̂| ≤ 0.10 | Δ verdadera):

| Δ verdadera | 0 | −0.05 | −0.10 | −0.12 | −0.15 | −0.20 |
|:--|--:|--:|--:|--:|--:|--:|
| P ≤ 5 (EE 0.076) | 0.81 | 0.72 | 0.50 | 0.39 | 0.25 | 0.09 |
| S ≤ 5 (EE 0.105) | 0.66 | 0.61 | 0.47 | 0.41 | 0.31 | 0.17 |

**Qué se podrá concluir en Hi-net.**
- Las celdas 5-15 (104 bloques) y > 15 (341) tienen potencia razonable y sostienen lo que digan.
- En ≤ 5 la potencia es baja y el riesgo de un Pasa falso es alto: con una brecha real de −0.12 pasaría con
  probabilidad 0.39 a 0.41. Por eso, un **Pasa en Hi-net solo respalda ≤ 5 si el IC de esas celdas queda dentro de
  ±0.10**. Si no, el informe dirá "Pasa en Hi-net según la regla registrada; ≤ 5 sin precisión suficiente: el
  realismo en señales débiles queda demostrado solo en Ridgecrest".
- Un Falla o un Cerca en ≤ 5 se informa con su IC. Con este n tampoco es concluyente por sí solo.
- La zona sigue siendo la de la regla registrada. Esto solo fija, antes de leer, cómo se interpreta.

## Corrección de rutas (2026-12-27; ningún resultado de Hi-net leído)
El paso b se detuvo en el portátil porque `allblocks.patch` tenía fija la ruta de la nube `/home/user/v3work`. Ahora
`patch` recibe la carpeta de los donantes y V6 le pasa la suya. `--donors` deja de tener ruta por defecto y es
obligatorio en Ridgecrest. No hay más rutas fijas en los guiones que usa V6.
- Para Ridgecrest es la misma carpeta, así que el resultado no cambia.
- Modo Hi-net probado de a a d con una carpeta falsa (`fake_hinet.py`, en /tmp): corre sin errores. Las cifras son de
  ruido y no significan nada.
- **Limitación del control de sesgo, vista en esa prueba:** en la corrida `--ref model` también cambia la llegada que
  usa la escala del inyectado (tPn). El brazo inyectado de esa corrida queda escalado un poco distinto. En Ridgecrest
  el efecto es pequeño (la referencia 1-D se aparta 0.15 s de mediana en P), pero el control compara dos inyecciones
  algo distintas. Se informa como limitación y la regla no cambia.


## Propuesta para Hi-net, camino A + A′ (escrita 2027-01-01 23:25 UTC, antes de bajar la extensión; solo se aplica si el dueño la elige)
Borrador completo, con costos y potencia: /mnt/project-files/v3-realismo/tarjeta-hinet-borrador.md (v4). Regla interna:
Controles que dependen de n con la referencia sacada de la propia red Hi-net. La referencia de R1 desarrollo no alcanza, y está medido: 4 eventos JMA, 3 aislados, ningún pick de analista. Regla interna, declarada antes de los datos: el control positivo pasa si el IC de pos−real contiene 0 en las 13 comparaciones (6 celdas × d_rate y cociente de sd, más f_an_w), con Bonferroni (IC al 1 − 0.01/13 ≈ 99.92 %, bootstrap por eventos). **Condición de validez:** en la misma corrida y con el mismo n, dos defectos inyectados en el brazo pos deben dar un IC que excluya 0. El primero quita en cada celda los picks necesarios para bajar la tasa en 0.10, el límite de la medida 1. El segundo añade ruido gaussiano a los residuos hasta duplicar su sd, el límite 2 de la medida 2. Se eligen así porque son el defecto más pequeño que el criterio registrado considera inaceptable. Alcance: se juzga por celda, y no se juzgan las celdas con n < 10. Una celda donde algún defecto no se detecta queda como no informativa. El control vale si en cada medida (tasa, cociente de sd y f_an_w) informa al menos una celda, y se declara cuáles. Si en alguna medida no informa ninguna, la lectura es "no válido por falta de potencia", no "pasa". En la conclusión, las celdas no informativas figuran como sin validar, no como aprobadas. El 30 % y los 0.10 s de d2f9370 detectaban defectos mayores que ese mínimo; estos los sustituyen. 
Datos: la mitad v3 de la extensión Hi-net 2012-09-17..10-01 JST, según el reparto anotado en el libro (339ed16).
Control de sesgo 1-D en el camino A (revisión de 73fcc66, 2027-01-02): sigue siendo el registrado, |diferencia| ≤ 0.03.
El IC interno del sesgo es solo descriptivo. Con el n de Hi-net es probable que el control registrado falle por azar
(probabilidad 0.20 en P con los recuentos de la primera tanda). Si falla, la corrida queda no válida, como dice la regla.
