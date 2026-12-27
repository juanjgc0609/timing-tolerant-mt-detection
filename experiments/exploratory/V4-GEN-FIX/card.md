# V4-GEN-FIX: generador con EGF de SNR alta, validado con datos nuevos (reglas 14, 24, 35, 36, 40)

Ficha escrita el 26 de diciembre de 2026, **antes de bajar o abrir ninguna forma de onda** de la ventana nueva.
Origen: V-3 quedó en **Falla** en Ridgecrest (repetición 0971412: P ≤ 5, −0.183). El diagnóstico descriptivo
(`../V3-GEN-REALISM/result.md`, 81448ff) atribuye el 71 % de la brecha a la mezcla de SNR dentro de la franja.
La etiqueta inyectada vale 0.68 veces la SNR real del mismo bloque, y que eso venga del ruido doble es una hipótesis.
El dueño eligió el 26 de diciembre (tarjeta, 05:36 UTC) **"Arreglar y validar con datos nuevos"**. Hasta que esta
ficha pase, toda cifra del generador sigue siendo "solo simulación" y P1 no la usa.

## Qué cambia en el generador (el arreglo que se valida)

- **La fuente se elige por objetivo** (cambio D de la revisión, 26-12, antes de leer datos; así el generador hace lo
  mismo que se valida). Una EGF solo sirve para un objetivo T si su SNR de red propia (SNR_med de ficha en su propio
  registro) es ≥ max(32, 4 × T). Si la fuente sorteada no cumple, se toma la EGF más cercana en hipocentro que sí
  cumpla. Si ninguna cumple, el objetivo se descarta (sin inyectar), y el conjunto debe informar cuántos.
- La escala queda topada en c ≤ 0.25 (`max_egf_scale` = 0.25), que con la regla de 4 veces no se alcanza. El ruido
  propio queda atenuado por c, y la desviación del ruido total sube como mucho un 3 % (√(1 + c²)).
- Consecuencia declarada: en el uso (ARM-S-EGF, P1), los objetivos altos tienen menos fuentes posibles. Con D-3, solo
  el 49 % de los eventos de SNR_med ≥ 50 tendría donante a ≤ 3 km. Lo que se pierde son objetivos, no SNR: ningún
  evento queda por debajo de su objetivo.
- La escala se resuelve con la etiqueta corregida (`label_snr` con `egf_noise_in_snr`, ya revisada en ccb383c), de
  modo que la SNR_med de etiqueta del evento inyectado sea igual a la objetivo.
- Todo lo demás del generador queda igual: ventana de EGF [origen − 5, origen + 35] s, `_taper` 0.5 s, `_shift`
  sub-muestra y suma sobre ruido real.
- Pares (punto F de la revisión, 26-12):
  - Si un miembro de un par se queda sin fuente, se descarta el par entero. `dropped_targets` en la verdad cuenta los
    descartes.
  - El segundo miembro nunca toma la EGF del primero, salvo en los pares propios que el plan ya fija (p_self).
  - La fuente usada queda en la verdad, así que las cuentas por fuente (ARM-S-EGF) se hacen después de la sustitución.
  - Nada de esto entra en la validación V4, que empareja eventos sueltos con su donante.
- Código en `ttmt.synth.inject`: opciones `egf_own_ratio` (`pick_source`) y `egf_min_own_snr` (`eligible_sources`),
  apagadas por defecto para que los conjuntos congelados no cambien. Configuración del arreglo: `egf_own_ratio` = 4,
  `egf_min_own_snr` = 32, `max_egf_scale` = 0.25 y `egf_noise_in_snr` = verdadero. Los tests de verdad conocida
  (`tests/test_v4_gen_fix.py`) se escribieron **antes** de bajar los datos nuevos.

## Criterio

**Medidas, tolerancias y zonas: las de V-3, copiadas sin cambio** (`../V3-GEN-REALISM/card.md`, "Criterio"):
1. Tasa de picks |inyectado − real| ≤ 0.10 por fase y franja (≤ 5, 5-15, > 15).
2. Cociente de desviaciones robustas del residuo en [0.5, 2].
3. |Δ mediana f_an_w| ≤ 0.10.

Zonas: Pasa (las tres dentro), Cerca (una fuera por menos de 1.5 veces su tolerancia; decide el dueño) y Falla. El
juicio va sobre la estimación puntual. El intervalo va al lado: 10 000 remuestreos, semilla 20261128, **por grupos**.
Un grupo es el conjunto de eventos reales unidos por compartir donante (componentes conexas del grafo
evento–donante), de modo que la dependencia por donante repetido queda dentro del remuestreo.
Pick, PhaseNet, medida 2 y medida 3: idénticos a "V-3: detalles de interfaz". Pick sub-muestra como en la repetición.

**Lo único que cambia frente a V-3, declarado (regla 14).** En V-3 el brazo inyectado re-inyectaba el mismo evento a
escala 1. Aquí eso es imposible: el arreglo exige bajar la escala de una EGF fuerte, y un evento débil no tiene su
versión fuerte. Por eso el brazo inyectado es lo que el generador fabricará de verdad:
- Para cada evento real e de la ventana nueva se elige como fuente un evento donante d de la mitad v3 del conjunto D-3
  (07-25 a 08-08), ya leída por V-3. La mitad gcal queda para la confirmación de GCAL. Hay 398 donantes posibles. El donante debe cumplir tres condiciones:
  - SNR_med propia ≥ max(32, 4 × SNR_med real de e), para que la escala no llegue al tope.
  - Estar en el mismo grupo de estaciones leídas que e.
  - Ser el más cercano a e en hipocentro, con ≤ 3 km en horizontal y ≤ 3 km en profundidad.
  Un donante se usa como mucho 3 veces, y el sorteo usa la semilla 20261228.
  Con D-3 como ensayo (`coverage_power.py`: la mitad gcal como objetivos, sin formas de onda nuevas), el 81 % de los eventos tiene
  donante, y el 91 % de los que tienen SNR_med ≤ 12, que son los que llenan las franjas bajas.
- La escala del donante deja su SNR_med de etiqueta igual a la SNR_med real de e. El donante se suma sobre ruido
  tranquilo de la ventana nueva en las mismas estaciones.
- Las franjas se asignan por bloque: el real por su SNR real y el inyectado por su etiqueta. Como el donante está cerca
  y la escala iguala la SNR_med, se espera que la mezcla dentro de cada franja se parezca. Esto es una **hipótesis**:
  la mezcla por subfranjas (0-2, 2-3, 3-4, 4-5) y la brecha reponderada se informan como diagnóstico, pero **el juicio
  va sobre la franja tal como la define el criterio**, sin reponderar.
- Si e no tiene donante que cumpla, e queda fuera de los dos brazos. El informe da cuántos eventos quedan sin donante
  y cuántos bloques reales pierde cada celda (fase × franja).
- **Etiqueta "cobertura parcial"** (fijada ahora): se aplica si queda sin donante más del 25 % de los eventos, o más
  del 15 % de los bloques reales de alguna celda ≤ 5. En ese caso la salida se lee "Pasa (o Cerca, o Falla) con
  cobertura parcial", y vale solo para el rango de SNR cubierto. El ensayo con D-3 da un 19 % de eventos y un 9 % de
  los débiles sin donante.
- **Por qué 4 veces y no c > 0.25** (punto A de la revisión): con c ≤ 0.25, el ruido propio de la EGF sube la
  desviación total como mucho un 3 %, que es lo que corrige el arreglo. Permitir c > 0.25 volvería a mezclar ruido
  doble (con c = 0.5 la desviación sube un 12 %) justo en las franjas altas, donde no se medía el problema. Se prefiere
  perder cobertura a reintroducir el defecto.
- **Alcance**: la ficha valida solo donantes a ≤ 3 km (horizontal y profundidad) de su objetivo. El uso del generador
  con fuentes más lejanas no queda validado.

## Datos nuevos (D-3 ampliación, ya declarada en `../V3-GEN-REALISM/card.md`)

- Ridgecrest, red CI, las 11 estaciones HH del conjunto, ventana **2019-08-08 00:00 a 2019-08-22 00:00 UTC**.
  Ninguna lectura previa la ha tocado. La reserva sellada lista Ridgecrest 2019 (CI) como desarrollo, y
  `ttmt.registry.check_read` se ejecuta antes de bajar nada.
- Regla de aislados idéntica a D-3: ±30 s, 30 km, ≥ 8 estaciones completas en [t − 60, t + 90] y SNR_med ≥ 8.
- **Ruido**: tramos de 150 s sin ningún origen del catálogo a ±60 s y con las 11 estaciones completas, dentro de la
  ventana nueva. Antes de leer ninguna forma de onda se cuenta la oferta frente a la demanda (registro de
  aprendizaje, 26-12), usando el catálogo y la disponibilidad de ficheros. Si no alcanza, un tramo se reutiliza como
  mucho 2 veces, con sorteo y declaración. Ningún evento queda fuera por falta de ruido sin declararlo.
- Hi-net: el criterio pide dos redes. Esta ficha cubre solo Ridgecrest, y su mejor salida es "Pasa en Ridgecrest". La
  segunda red espera la frase del dueño para el portátil.

## Potencia (regla 30; calculada antes de los datos)

Para una celda (fase, franja) con n bloques por brazo y tasa p ≈ 0.68, el error típico de la diferencia es
≈ √(2p(1 − p)/n). En la repetición de V-3, el error de bootstrap coincidió con el binomial (efecto de diseño ≈ 1).
Con n = 150:
- error típico 0.054;
- si la brecha verdadera es 0, P(|Δ̂| ≤ 0.10) = 0.94;
- si la brecha verdadera es −0.05 (el resto medido en V-3), la probabilidad es 0.82.

**Mínimo: 150 bloques reales en cada celda ≤ 5 (P y S), contados después de quitar los eventos sin donante.** En la repetición, P ≤ 5 tuvo 387 bloques en 1754 eventos,
y S ≤ 5 tuvo 667.
- Si alguna celda ≤ 5 queda por debajo de 150, la ventana se amplía una sola vez, hasta el 2019-09-05. Esa decisión se
  toma solo con los recuentos, antes de correr PhaseNet.
- Si aun así queda corta, la celda se juzga igual y se informa su potencia.
- Las celdas con menos de 10 bloques no se juzgan, como en V-3.

**Potencia conjunta de "Pasa".** Exige todas las celdas dentro a la vez, así que es menor que la de cada celda.
Guion `coverage_power.py`, salida `out/coverage_power.txt`. Solo usa metadatos de D-3 y la repetición de V-3, sin
datos nuevos. Supuestos:
- celdas independientes;
- 150 bloques en cada celda ≤ 5, y las demás escaladas por su tamaño relativo en la repetición;
- brechas iguales a las de la repetición, con P ≤ 5 a su valor reponderado (−0.053).
  **Supuesto declarado**: usar −0.053 en P ≤ 5 supone que el arreglo quita la mezcla de SNR, que es justo lo que se
  valida. Si no la quita y la brecha sigue en −0.183, esa celda falla casi seguro.

Resultados:
- Potencia de la medida 1 conjunta: **0.79**. Sin brecha verdadera: 0.92.
- Las medidas 2 y 3 pasaron en V-3 con mucho margen (cociente de 0.84 a 1.22 frente a [0.5, 2]; Δf 0.007 frente a
  0.10), y se toman con potencia ≈ 1.
- Riesgo declarado: aunque el generador sea fiel, hay una probabilidad de 0.08 a 0.21 de no pasar por azar.

## Controles (regla 40), antes de que cuente la cifra real

- **Positivo (identidad del arnés)**: el registro real se re-inyecta en su propio sitio, como en V-3. Tolerancias:
  |Δ tasa| ≤ 0.02, cociente en [0.9, 1.1] y |Δ f_an_w| ≤ 0.02.
- **Positivo (escala, verdad conocida)**: en los tests y antes de la corrida, un donante escalado sobre ruido conocido
  debe dar una SNR_med de etiqueta dentro de ±2 % de la objetivo, y el ruido total debe quedar ≤ 3 % por encima del
  nuevo.
- **Negativo**: error de tiempo N(0, 0.3 s) por estación en el brazo inyectado. La medida 2 en P debe salir de
  [0.5, 2].

Si un control falla, el informe sella las medidas reales y no se lee nada más.

## Semillas y salidas

- Inyección y donantes: 20261228. Bootstrap: 20261128.
- Salidas en `out/`: informe, picks comprimidos y manifiesto de eventos con donante, escala y tramo de ruido. Las
  formas de onda crudas no van al repositorio.
- Una sola corrida. Si falla, no hay repetición sin una decisión nueva del dueño.

## Confirmación con el criterio corregido (decisión del dueño, 2026-12-26 11:18 UTC: "Criterio corregido y confirmar")

> **Nota de resultado (2026-12-26, regla 19):** la confirmación dio "Pasa con cobertura parcial" solo con la SNR de
> etiqueta. Con la SNR de registro en los dos brazos falla en ≤ 5 (P −0.215, S −0.233; `result.md`). El generador no
> sostiene afirmaciones en SNR ≤ 5.

Escrita antes de leer ningún dato de la ventana nueva. El criterio es el de `result.md`, sección "Propuesta para el
dueño", sin cambios:

- **Guion:** `confirm.py`, con las etapas `count`, `picks` y `report`. Reutiliza `run.py` (donante, escalado,
  PhaseNet, pick y controles). Solo cambian tres cosas: el límite de usos (10), la semilla de inyección (20261231) y
  la lectura de las medidas 1 y 2 en bloques comunes. La medida 1 se repondera a la mezcla real de subfranjas.
- **Bootstrap:** el de siempre (10 000 réplicas, semilla 20261128, por grupos de donante).
- **Datos:** Ridgecrest del 2019-08-22 al 09-05, construidos con `tools/data/ridgecrest_isolated.py --day0 2019-08-22
  --ndays 14` en un directorio de trabajo nuevo.
- **Recuento previo:** `count` cuenta los bloques comunes reales por celda sin PhaseNet. Si alguna celda ≤ 5 queda por
  debajo de 150, se amplía una sola vez, hasta el 09-19, antes de `picks`.
- **Una sola corrida.** El resultado se informa tal como salga, con las zonas de siempre (Pasa / Cerca / Falla).
- **Comprobación del arnés** (control con respuesta conocida, regla 40): `report` sobre los picks de V4 ya leídos
  reproduce las cifras de `diag.py` en bloques comunes. Salen P ≤ 5 con n 148 y brecha −0.047, y S ≤ 5 con n 159 y
  brecha −0.048. La salida está en `out/confirm_harness_check_v4data.txt`.
- **Esa misma salida no cuenta como evidencia.** Sobre los datos de V4 el criterio corregido da "Pasa", pero ese
  dato ya se había visto al escribir el criterio. Por eso la prueba es la ventana nueva.
- **Alcance:** solo valida la forma de onda a igual SNR en las estaciones que el analista picó, en el evento y en el
  donante. P1 también inyecta en estaciones débiles sin pick, y esas siguen sin validar.
- **Potencia (revisión de 195deec, punto A; regla 30).** La calcula `report` para cada celda juzgable con menos de
  150 bloques comunes reales, en cualquier franja, con la fórmula de `plan_confirm.py`:
  - P(|brecha estimada| ≤ 0.10) con brecha verdadera −0.05;
  - se = √(2p(1−p)/n) × efecto de diseño;
  - p es la tasa real de la celda; el efecto de diseño vale 0.95 en P y 1.16 en S.
- **Mezcla (punto B).** `report` imprime, por celda, los bloques reales e inyectados de cada subfranja. También
  imprime la masa real que la reponderación descarta, que es la de las subfranjas sin ningún bloque inyectado.
- **Trazabilidad (punto C).** Antes de `picks` se hace commit de tres cosas: el sha256 de `isolated.json` de la
  ventana nueva, la salida de `count` y la decisión sobre la ampliación. Van en `out/confirm_count_ridgecrest.txt`.
- **TOW2 (descriptivo; declarado el 2026-12-26 a las 12:20 UTC, antes de correr `report` en la ventana nueva).** El
  hilo del modelo de señal encontró que el 70.6 % de los picks de S de analista en TOW2 caen demasiado pronto
  (0f2ff71). Esos picks entran en D-3, V-3, V4 y esta confirmación. Datos:
  - En la ventana nueva hay 526 picks de S en TOW2, de 11 276 picks de S.
  - En los datos de V4 hay 92 bloques comunes de S en TOW2.
  `report` añade, solo como descripción, las celdas S sin TOW2. **La zona se decide con la regla registrada, con
  TOW2 incluido.** En la comprobación del arnés sobre V4 (post hoc), quitar TOW2 lleva S 5-15 de −0.058 a −0.015;
  S ≤ 5 no cambia (no hay bloques de TOW2 en ≤ 5).
- **Picks repetidos.** La primera ejecución de `picks` se cortó en el evento 1638 de 1868 sin dejar salida, porque el
  proceso murió con la sesión. Se relanzó entera con el mismo código y la misma semilla, que es determinista. No se
  había leído ninguna medida, así que no cuenta como segunda corrida.
- **De dónde sale el cambio en S 5-15 sin TOW2 (revisión de ea6628c; medido sobre V4, post hoc).** `report` imprime,
  por celda, los bloques de TOW2 que se quitan en cada brazo. En S 5-15 son 1 real y 21 inyectados. Por tanto, el
  cambio de −0.058 a −0.015 sale casi entero de los inyectados de TOW2. Esos bloques quedan en 5-15 por la SNR de su
  etiqueta, mientras que en el brazo real los de TOW2 están casi todos en > 15 (91).
  - **Hipótesis, sin probar:** el S de analista del donante en TOW2 cae demasiado pronto. Así, la llegada de
    referencia del brazo inyectado queda fuera de la ventana de ±1.5 s del pick de PhaseNet y el bloque cuenta como
    no detectado.
  - **Prueba que la cerraría:** comparar, en los bloques inyectados de TOW2, el tiempo del pick de PhaseNet con el S
    del analista del donante.

## Cambio de criterio declarado: una sola definición de SNR (regla 14 y 27; 2026-12-27)
**Decisión del dueño** (2026-12-26 23:35 UTC, con sus palabras): "Y en cuanto a lo del simulador, sí. Tenemos la
fuerza de la señal de una sola forma, la misma de los registros reales."

**Qué cambia.** Desde ahora, la única SNR por estación es la de registro, **SNR_rec**: la señal más ruido en el
numerador, la misma que se mide en datos reales.
- Código: `ttmt.synth.inject.record_snr`, y la opción del generador `snr_def="record"`, que escala cada objetivo a su
  SNR_rec. Un objetivo por debajo del suelo de solo ruido (unos 3) no se puede inyectar: se descarta, y su par entero
  con él.
- Glosario: `docs/GLOSSARY.md`, filas SNR_rec y SNR_lab.
- Pruebas: `tests/test_snr_record.py`, con controles positivo y negativo. Sin la opción, el generador da lo mismo que
  antes, byte a byte.

**Razón.** Con dos definiciones, el mismo umbral "≤ 5" no significa lo mismo en los dos brazos (V5-COVERAGE
`record_snr.py`). Con la SNR de registro en los dos brazos, el criterio original falla en ≤ 5 (P −0.215, S −0.233).

**Lo que no cambia.** Los conjuntos congelados (ATLAS-0, P1) no se tocan: conservan SNR_lab y su hash de
configuración. Cada lectura por franja de SNR sobre ellos debe decir qué definición usa y, cuando se pueda, informar
también la franja recalculada con SNR_rec sobre los registros inyectados.

**Lecturas por franja afectadas** (dicen SNR_lab y no se pueden comparar con datos reales por debajo de unos 5):
1. V-3, la repetición de V-3, V4 y la confirmación de V4 (este directorio): franjas ≤ 5 / 5-15 / > 15 por etiqueta. Ya
   se informan con las dos definiciones (`result.md`).
2. P1 y ATLAS-0: celdas y franjas SNR_med de los conjuntos congelados (`ttmt.atlas.cells.network_snr` sobre SNR_lab),
   incluidas la población de FE-FIX (`snr_med >= 5`) y el rango del generador `snr_range` (3, 60), que es por
   etiqueta. La franja ≤ 5 por etiqueta mezcla registros con SNR_rec de 2 a 5. Lo lleva el hilo del plan (enmienda 2).
3. Las cifras de M6 dicen SNR_blk, que es otra métrica, y las de la teoría dicen SNR_net. No cambian, pero ninguna se
   pone junto a SNR_rec sin convertirla.

### Añadidos tras la revisión de 330c4d6 (2026-12-27)
Medido con `snr_rec_pairs.py` (`out/snr_rec_pairs.txt`): ruido gaussiano de prueba con suelo medido de 2.84, EGF
limpios, snr_range (3, 60) y cocientes de energía (1, 10, 100), 12 bloques por modo. A esto se suma la fracción
exacta del plan log-uniforme.
- **El descarte vacía los casos difíciles.** Si el segundo miembro de un par recibe un objetivo SNR_rec (primero ×
  rel), se pierden los pares cuyo segundo miembro queda bajo el suelo: con suelo 3, el 0 % con cociente 1, el 38.4 %
  con cociente 10 y el 76.9 % con cociente 100. En la prueba se descarta el 34 % de los objetivos, y de los 25 bloques
  0-3 de pares solo queda 1.
- **Propuesta para cubrirlos: opción `pair_scale="amplitude"`.** El primer miembro se escala a su objetivo SNR_rec. El
  segundo sigue el cociente físico de amplitud: su SNR solo de señal es rel × la del primero. Su SNR_rec se mide, no
  se fija, así que un miembro más débil que el suelo se queda. En la prueba no se descarta ningún objetivo y quedan 21
  bloques 0-3 de pares (25 con la etiqueta antigua). Las franjas se leen siempre sobre la SNR_rec medida. Se recomienda
  esta opción para todo trabajo nuevo con `snr_def="record"`.
- **snr_range (3, 60) se mantiene, leído en SNR_rec.** El límite inferior coincide con el suelo (~3). Así, un primer
  miembro o un evento suelto con objetivo entre 3 y el suelo de ese bloque no se puede alcanzar y se descarta: con
  suelo 3.1, menos del 1 % del plan. Los eventos más débiles que el suelo entran como segundos miembros por amplitud.
- **Topes.** La meta `scale_cap_hits` cuenta los objetivos limitados por el tope. En la prueba, 63 (modo objetivo) y
  56 (modo amplitud), todos del tope de EGF 0.25, porque los EGF de prueba no alcanzan SNR altas. El tope de 10× para
  fuentes fk no se tocó porque la prueba no tiene fk. Queda contado en cada corrida real.
- **Condiciones para las corridas nuevas** (revisión de f0be05c): toda corrida con `snr_def="record"` declara
  `pair_scale="amplitude"`, porque el valor por defecto sigue siendo el antiguo. Los topes se informan por subfranja,
  leídos con la mezcla de SNR_rec alcanzada, no con la planificada.
