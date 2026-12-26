# V3-GEN-REALISM: realismo del generador contra aislados reales (D-3 y V-3; reglas 24, 35, 40)

Ficha escrita el 25 de diciembre de 2026, **antes de bajar o abrir ninguna forma de onda** de los aislados. El
criterio de V-3 se copia tal cual de `supervision/pendientes-supervisor-2026-11-20.md`, sección 3 (fijado el 20 de
noviembre por la supervisión) y **no se cambia**. Lo que sigue a la copia son detalles de interfaz que el criterio deja
abiertos; se fijan aquí, antes de los datos, y se declaran para que el dueño los vea (regla 14).

## Criterio (copia literal)

**Qué se compara.** Los eventos aislados reales de D-3 (al menos 100 por red con SNR_med ≥ 8) contra los mismos
eventos re-inyectados por el generador semisintético: la forma de onda del evento (su EGF) se resta de su sitio y se
inyecta sobre otro tramo de ruido real de la misma estación, desplazada en tiempo como lo hace el generador. Así la
fuente es idéntica y solo cambia lo que el generador fabrica (escala, desplazamiento, suma, etiquetas de tiempo).

**Medidas, por bloque (estación, fase) y en tres franjas de SNR por bloque (≤ 5, 5-15, > 15):**
1. Tasa de picks de PhaseNet (commit fijado): |inyectado − real| ≤ 0.10 en cada franja.
2. Residuo de tiempo del pick frente a la llegada de catálogo: cociente de desviaciones robustas inyectado / real en
   [0.5, 2].
3. f_emp (fracción del vector leído en el subespacio Q_w, ADR-0012): |inyectado − real| ≤ 0.10 en la mediana.

**Lectura en tres zonas (regla 36; estos son umbrales de validez del instrumento, no se negocian después).**
- Pasa: las tres medidas dentro en las dos redes. Las cifras semisintéticas pueden sostener afirmaciones.
- Cerca: una sola medida fuera por menos de 1.5 veces su tolerancia; decide el dueño con la tabla.
- Falla: toda cifra de M6 y del generador se etiqueta "solo simulación"; se corrige el generador (primero los
  tiempos inyectados) y se repite una vez, con semilla nueva.
Intervalos por remuestreo de eventos, 10 000, semilla 20261128. Datos: solo aislados de desarrollo, nunca ventanas
reservadas ni la partición de evaluación gastada.

## D-3: selección de los aislados (fijada antes de abrir formas de onda)

Salida pedida (calendario, fila D-3): al menos 100 aislados por red con SNR de red ≥ 8, con tarjeta de datos. Si una
red queda por debajo de 100, se calibra con los que haya y el intervalo se declara (fila D-3, tal cual).

**Ridgecrest (SCSN, red CI; nube).**
- Ventana: 2019-07-25 00:00 a 2019-08-08 00:00 UTC (días 206 a 219). No se solapa con ningún uso previo: la hora
  2019-07-04 19-20 (R0, gastada), los picks de 07-09 a 07-22 (M2-GP, "días 190-203") ni la ventana de prueba de EQNet2
  (07-04 a 07-10). Sin solape con ninguna secuencia reservada (`data/reserved/reservation.json`): se comprueba con
  `ttmt.registry.check_read` antes de bajar.
- Estaciones: las 11 del conjunto semisintético (`ss_ridgecrest_2019_egf_v1`: CCC, CLC, JRC2, LRL, MPM, SLA, SRT,
  TOW2, WBM, WCS2, WRC2), canales HH, red CI solamente (NN, BG, NC y CM no se tocan; PB y GS no se usan).
- Catálogo y verdad: ficheros `event_phases` del SCEDC (picks de analista, tipo `eq`, localización `l`). Llegada de
  catálogo = pick de analista de la estación (cualquier canal de la estación) para P o S.
- Región: epicentro a 30 km o menos del centroide de las 11 estaciones.
- Aislado: ningún otro evento del catálogo `event_phases` del día (cualquier magnitud y lugar) con origen a ±30 s.
- Datos: las tres componentes HH continuas en [origen − 60 s, origen + 90 s] en al menos 8 de las 11 estaciones.
- SNR de red: SNR_med del glosario (`ttmt.atlas.cells.network_snr`): mediana, sobre las estaciones con datos, de la
  SNR de ficha (`ttmt.synth.inject.card_snr`: pico |Z| en [tP, tP + 2 s] sobre la desviación de Z en
  [tP − 5 s, tP − 0.5 s], banda 2-20 Hz), con tP = pick de analista P y, si falta, la P predicha por el modelo
  Hadley-Kanamori de `realdata.pred_model`. En los aislados reales la señal y el ruido no se separan: el pico se toma
  del registro. Entran los eventos con SNR_med ≥ 8. Todos los que pasen se usan (sin tope).

**Hi-net (portátil; ver "Qué necesita el portátil").** Misma regla con las 7 estaciones del conjunto
`ss_hinet_2012_egf_v1` (ATKH, INWH, NAZH, ONIH, THTH, TSTH, YNZH), lecturas de fase de JMA como catálogo y llegadas,
ventana 2012-09-03 00:00 a 2012-09-17 00:00 JST (el día 2 de septiembre, con el registro de desarrollo y el de
evaluación, queda fuera entero). Con 7 estaciones el mínimo de estaciones con datos es 5 (la misma fracción, 8/11 ≈
5/7). Unidades: cuentas (la SNR es un cociente, no depende de la unidad).

**Ampliación, una vez y fijada ahora.** Si una red no llega a 100 aislados con la ventana de 14 días, la ventana se
alarga otros 14 días (Ridgecrest: hasta 2019-08-22; Hi-net: hasta 2012-10-01) con la misma regla. Si aun así no
llega, se sigue con los que haya y se declara (fila D-3). Añadido el 25 de diciembre, antes de abrir formas de onda
de cualquiera de las dos redes (en Ridgecrest solo se había leído el catálogo).

## V-3: detalles de interfaz (fijados antes de los datos)

- **PhaseNet**: SeisBench 0.12.6, `PhaseNet.from_pretrained("original")`, el peso del libro de comparadores
  (`ttmt.associate.provenance`, misma red que `phasenet/190703-214543` de R0/R1), en CPU. Entrada: las tres
  componentes HH en cuentas, ventana [origen − 30 s, origen + 60 s] (misma longitud en los dos brazos).
- **Pick**: máximo de la probabilidad P (S) en [t_cat − 1.0, t_cat + 1.0] s (S: ± 1.5 s), las semiventanas de
  `realdata.pick_event`; hay pick si el máximo ≥ 0.3 (umbral por defecto de PhaseNet). Residuo = tiempo del máximo −
  t_cat. Un bloque (evento, estación, fase) entra solo si el analista leyó esa fase en esa estación.
- **Brazo inyectado** (código del generador, `ttmt.synth.inject`): EGF = registro del evento en
  [origen − 5 s, origen + 35 s] (pre/post del generador), ventana `_taper` de 0.5 s, escala 1 (`max_egf_scale` = 1),
  desplazamiento sub-muestra con `_shift` (fracción uniforme en [0, 1) muestra, semilla 20261225) y suma sobre un tramo
  de ruido real de la misma estación y el mismo día, elegido con la misma semilla entre los tramos de 150 s sin ningún
  origen del catálogo del día a ±60 s y con datos completos. La llegada de catálogo inyectada = t_cat + desplazamiento.
- **Franja de SNR**: la SNR de ficha del bloque en el registro real (la fuente es la misma en los dos brazos; así los
  dos caen en la misma franja). Medida 1 y 2 se juzgan por fase y franja, juntando estaciones; la tabla por estación
  se da como diagnóstico. Una celda con menos de 10 bloques se informa pero no se juzga.
- **Medida 2**: desviación robusta = 1.4826 · MAD de los residuos de los bloques con pick en cada brazo.
- **Medida 3**: f_an_w de FE-FIX paso 3 (`experiments/exploratory/FE-FIX/run.py`, `fe_w`): fracción de ‖v‖² en la
  base de Q_w = basis(diag(1/sd) G), G el operador de rayo recto `radiation_operator` en la posición de catálogo; v
  leído con la cadena de N1 (`pre16`, `matched`, `read_at_best` en las llegadas de catálogo), sd del ruido del tramo
  (en el real, el ruido de [origen − 60 s, origen − 10 s]). Se compara la mediana sobre eventos.
- **Juicio**: sobre la estimación puntual, como dice el criterio; el intervalo (10 000 remuestreos de eventos, semilla
  20261128) se informa al lado.

**Controles (regla 40), antes de que cuente la cifra real:**
- Positivo: la EGF se re-inyecta en su propio registro, del que antes se resta en su sitio (fondo = registro real −
  EGF con su ventana), con el desplazamiento sub-muestra del generador y la llegada movida en la misma cantidad. La
  respuesta se conoce: es el mismo evento sobre el mismo ruido. Debe dar |Δ tasa| ≤ 0.02 en cada celda juzgada,
  cociente de desviaciones en [0.9, 1.1] y |Δ f_an_w| ≤ 0.02. Si no, el arnés tiene un error y no se lee nada más.
  (Cambio del 25 de diciembre, antes de leer ninguna forma de onda: la primera versión ponía la EGF sobre ruido
  cero; PhaseNet normaliza cada ventana y el relleno con ceros cambia su entrada fuera de la EGF, así que el control
  podía fallar por una razón ajena al arnés.)
- Negativo: brazo inyectado con error de tiempo por estación de 0.3 s (desviación típica; `timing_event_sd` del
  generador). La medida 2 debe salir fuera de [0.5, 2] en P. Si no, la prueba no detecta un defecto de tiempos y no
  vale.

## Desviaciones (regla 14)

- **Desviación 1 (25 de diciembre, declarada después de la corrida).** La ficha dice "todos los que pasen se usan (sin
  tope)", pero el guion añadía una regla que no estaba escrita: no reutilizar un tramo de ruido. Con ella, 739 de los
  2,491 aislados (30 %) se quedaron sin tramo libre, todos de 07-25 a 07-30, los días más activos. La razón era que dos
  eventos no compartieran el mismo ruido. El efecto es un sesgo hacia días menos activos, justo el régimen de los pares
  solapados (regla 35). Para la repetición, y antes de correr: si un día no tiene tramo libre, el ruido se toma del día
  vecino más cercano (primero el anterior, luego el siguiente), con la misma semilla y sin reutilizar tramos. Ningún
  evento queda fuera por falta de ruido.

## Uso de datos (regla 28)

Los aislados de D-3 son datos de desarrollo nuevos. Lo que se use para corregir el generador si V-3 falla no sirve
para la repetición: la repetición usa semilla y tramos de ruido nuevos, y se declara que los eventos son los mismos.
Coordinación con el hilo del modelo de señal: los eventos de esta ventana quedan anotados en
`docs/DATA_USE_LEDGER.md`; si ese hilo los usa como objetivos, la línea lo dice.

## Qué necesita el portátil

Hi-net solo se baja desde el portátil, con la cuenta de NIED del dueño (nunca se pide la contraseña; los crudos no van
al repo). El guion `tools/data/hinet_isolated_fetch.py` deja la lista de eventos, la tarjeta y los checksums.

## Repetición tras corregir el generador (fijada el 26 de diciembre, antes de correr)

Decisión del dueño (tarjeta del 25 de diciembre, 23:32 UTC): "Corregir y repetir (con sub-muestra)". Es la única
repetición que permite la ficha ("se repite una vez, con semilla nueva").

**Corrección del generador.** Opción `egf_noise_in_snr` de `ttmt.synth.inject` (`label_snr`, `solve_scale`): la SNR de
ficha de una EGF inyectada a escala sc usa como ruido el registro compuesto antes de P (ruido nuevo + sc · EGF), así
que cuenta el ruido que la EGF lleva bajo su propio evento. La escala que da la SNR pedida se busca por bisección
(con tope `max_egf_scale`). Las fuentes fk no cambian. Sin la opción, el generador hace exactamente lo de antes, así
que los conjuntos congelados no se tocan. Los conjuntos que se construyan desde ahora la llevan activada.
Controles con verdad conocida (`tests/test_v3_gen_fix.py`): ruido de la EGF igual al nuevo → etiqueta / antigua =
1/√2 ± 0.08 (positivo); ruido de la EGF 100 veces menor → cociente 1 ± 0.01 (negativo); fuente sin ruido → sin
cambio; la bisección alcanza la SNR pedida (± 0.05) o se queda en el tope.

**Qué cambia en V-3 (`run.py --repeat`):**
- Semilla de inyección 20261226 (nueva). Remuestreo igual (20261128, 10 000).
- Franja de SNR: el brazo real, por la SNR de ficha de su registro (como antes); los brazos inyectado y negativo,
  por la etiqueta corregida del generador (`label_snr`, escala 1). Así se compara a igual SNR etiquetada, que es lo
  que el atlas promete. Una celda se juzga si los dos brazos tienen al menos 10 bloques.
- Pick sub-muestra (parábola por el máximo y sus vecinos) para el residuo de la medida 2 y de los controles; la tasa
  (medida 1) no cambia con eso. Cambio aprobado por el dueño en la misma tarjeta.
- Ruido: desviación 1. Primero el mismo día; si no queda tramo libre, el día vecino más cercano, el anterior primero
  (0, −1, +1, −2, +2, −3, +3), sin reutilizar tramos. Diagnóstico pedido por la revisión: la mediana de la
  desviación del ruido inyectado frente al ruido propio del evento, separando el mismo día y los días vecinos.
- Eventos: los 2,491 de D-3 (las dos mitades: GCAL solo mide en su mitad y no elige nada del generador).
- El informe evalúa primero los controles. Si alguno falla, las medidas reales se guardan en un fichero aparte
  (`_sealed`) sin mostrarlas, hasta que decida el dueño (registro de aprendizaje, 25 de diciembre).
- Criterio, tolerancias y zonas: los mismos de arriba, sin cambio.
- Alcance: la repetición valida la **etiqueta** corregida (a escala 1, la del evento grabado), no la escala que el
  generador elegirá por bisección en los conjuntos nuevos. Que esas escalas den objetivos realistas a SNR baja queda
  sin medir aquí [hipótesis]; lo cerraría una V-3 a escala reducida o la compuerta de dominio CR-05.
- Comprobación hecha antes de correr: con el código de esta rama, `run.py report` sobre las filas de la corrida 1
  vuelve a dar `out/report_ridgecrest.txt` byte a byte (cmp).

**Lectura.** Si pasa, las cifras semisintéticas construidas con la corrección pueden sostener afirmaciones en
Ridgecrest (falta Hi-net para el veredicto de red). Si vuelve a fallar, no hay más repeticiones: el generador queda
etiquetado "solo simulación" y la línea vuelve al dueño con las cifras (regla 36), junto con las alternativas medidas
(EGF de SNR alta a escala reducida, o EGF con el ruido propio atenuado).
