# GCAL: operador de señal calibrado sobre el rayo 1-D (ficha, escrita antes de medir)

Fecha: 2026-12-25. Hilo "Buscar un modelo de señal superior al rayo 1-D". Pedido del dueño (2026-12-25, sus palabras):
"busquemos otra alternativa a esos dos que sea superior, y si no, pues podemos hacer como una medio combinación de lo
que sirvió, y ya en última instancia pues el rayo [1-D] ... debe ser lo mejor posible ... Siempre buscar alternativas
que sean mejores."

Estado: ficha y código. Nada de esto entra al modelo sin ADR con visto bueno del dueño. `ArmDConfig` no se toca.

## 1. Punto de partida (cifras ya registradas)

RAY1D (`../RAY1D/card.md`, `measure_out.txt`), margen m = S_mt del objetivo / cuantil 0.999 del ruido, CAP6, Q pesado:
Hi-net n = 49 (10 realizaciones), mediana recto 0.260, 1-D 0.296 (+13.8 % [−4.3, +53.0]); Ridgecrest n = 61,
recto 0.524, 1-D 0.610 (+16.5 % [+2.8, +37.4]). f_g (fracción de la onda empírica en el subespacio) 0.22 → 0.31 y
0.30 → 0.29. Con los dos operadores el objetivo típico queda por debajo del cuantil 0.999 del ruido.

## 2. Diagnóstico (exploratorio, sobre datos ya mirados; no sostiene ninguna afirmación)

Datos: los ficheros de verdad de la partición tune (solo lectura). Los 49 + 61 objetivos son reinyecciones de solo
**7 fuentes EGF en Hi-net y 12 en Ridgecrest**; la unidad independiente es el evento fuente, no el objetivo. Vector g
de cada fuente: el vector de velocidad 2-20 Hz en el pico de energía tras cada llegada (`inject.radiated_vectors`).
Todo con validación cruzada dejando fuera el evento (LOO). Guiones y salidas en `diag/` (dN.py → dN_out.txt,
`TTMT_WORK_ROOT` apuntando a la carpeta de trabajo). En Hi-net, sin ruido en la nube, f va sin pesar.

| Pregunta | Medida | Hi-net (7) | Ridgecrest (12) | Guion |
|:--|:--|:--|:--|:--|
| ¿Falla la geometría del rayo? | techo de polarización: cualquier amplitud por llegada, P a lo largo del rayo 1-D, S perpendicular | 0.76 | 0.67 | d1 |
| Operador actual | f mediana recto / 1-D / 1-D con superficie libre | 0.34 / 0.34 / 0.55 | 0.14 / 0.14 / 0.21 | d2 |
| ¿Polaridades? | oráculo de signos libres por llegada (1-D + s.l.) | 0.72 | 0.39 | d2 |
| ¿Amplitudes por estación? | ganancias por estación y fase aprendidas en los otros eventos (LOO) | 0.89 | 0.56 | d2, d3 |
| Lo mismo, pesado por 1/sd | g pesado (como f_g de RAY1D) | sin ruido | 0.32 → 0.61 | d7, d8 |
| Ley de atenuación global (4 parámetros) | LOO, pesado en Ridgecrest | 0.88 | 0.55 | d7, d8 |
| Lectura real del modelo (0.5-6 Hz, 16 Hz) | v sin ruido en los tiempos verdaderos; 1-D+s.l. → +ganancias LOO | sin ondas | 0.15 → 0.37 | d5 |
| Subespacio empírico de los vecinos | k = 2, LOO; f·q₆/q_k (corrige el umbral por dimensión) | 0.81 (1.32) | 0.32 (0.52) | d3 |
| Híbrido 1-D calibrado ∪ empírico k = 1 | f (corregido) | 0.90 (0.83) | 0.62 (0.57) | d3 |

Lectura del diagnóstico (hechos medidos en 19 eventos, exploratorios):
1. La geometría del rayo no es el cuello de botella: con las direcciones del 1-D, un modelo con amplitudes libres
   explicaría ~0.7 de la energía; el operador explica 0.2-0.5. Lo que falta son **amplitudes**: relación S/P (las
   ganancias aprendidas dan S/P 3-15 veces la del operador), decaimiento con la distancia y efecto de sitio.
2. La **superficie libre** ayuda sin calibrar nada (Hi-net 0.34 → 0.55); en RAY1D era solo descriptiva.
3. Corregir amplitudes con eventos **distintos** del evaluado duplica f en Ridgecrest y la sube a ~0.9 en Hi-net,
   sin añadir dimensiones (el umbral de ruido no sube). Una ley física con 4 parámetros globales logra casi lo mismo.
4. El subespacio empírico solo compite en Hi-net, cuyos 7 eventos están a 0.1-0.6 km entre sí: sirve para ese nido y
   no se traslada a otras ubicaciones; en Ridgecrest (0.8-5 km) pierde. Ampliar el subespacio no compensa su umbral.
5. Riesgo visto: las correcciones concentran el subespacio en 1-2 estaciones (cuota de la estación principal 0.3 →
   0.5) y en S (d6). Puede ser óptimo en SNR, pero acerca el detector a uno de pocas estaciones (transitorios
   locales, peor localización). Por eso la medida que decide es m en la cadena completa con ruido real, no f.
6. Las ganancias en Hi-net con 7 eventos casi coubicados están mal condicionadas (control d4: un evento cae de 0.58 a
   0.36). La regularización hacia 1 (ridge 0.1) se fija aquí por ese motivo.

## 3. Literatura y competidores (resumen; ampliar en la vigilancia)

- Detectores de subespacio con funciones de Green sintéticas de forma de onda completa (Song et al., MIT, "full-
  waveform detector") y empíricos (Barrett y Beroza 2014, "An empirical approach to subspace detection"; Harris
  2006): lo empírico rinde cerca del evento maestro y se degrada con la distancia, como en el punto 4.
- Correcciones de amplitud por estación en inversiones de tensor de eventos pequeños (p. ej. CAP de Tan y
  Helmberger; esquemas locales con términos de estación). Las ganancias de C2 son la idea estándar, que se adopta
  citándola.
- Hi-net: la orientación horizontal de los sensores en pozo tiene errores conocidos (NIED, Shiomi). Las ganancias por
  componente (d2, "per comp") lo absorberían en parte; quedan fuera como candidata (sobreajuste con 7 eventos).
- Competidores: GaMMA y PyOcto asocian por tiempos (GaMMA puede usar amplitud con una ley de atenuación); HARPA y
  EQNet2 no usan un operador de radiación. Ninguno modela la polarización: la ventaja propia está en el subespacio
  MT, y su calidad depende de este operador.

## 4. Candidatas (fijadas ahora; todas mantienen las 6 columnas del tensor)

Código en `src/ttmt/gcal.py` (pruebas en `tests/test_gcal.py`). Bases: recto y rayo 1-D (RAY1D). Candidatas:
- **C1**: rayo 1-D con superficie libre (`ray_operator(..., free_surface=True)`), sin parámetros.
- **C2**: C1 × una ganancia real por estación y fase, común a todos los eventos, por mínimos cuadrados alternados con
  los tensores libres, ridge 0.1 hacia 1 (`fit_gains`).
- **C3**: C1 × ley global d^−a·exp(−b_fase·T) y relación S/P r: 4 parámetros en la rejilla fija `ATT_GRID`
  (a 0-3, b_P y b_S 0-1.6 s⁻¹, r 0.25-16), el punto de mayor f media (`fit_attenuation`).
- **C4**: C3 y luego ganancias de C2 sobre C3 (combinación de lo que sirvió).
Orden por número de parámetros: C1 < C3 < C2 < C4. Todo se ajusta en el espacio pesado por 1/sd (ADR-0012), sobre
vectores leídos con la cadena operativa (pre16, filtro adaptado, pico de energía, `read_at_best`).

Descartadas ahora, con su razón: subespacio empírico e híbridos (punto 4; quedan como opción local del nido de
Hi-net); ganancias por componente o rotaciones (sobreajuste con 7-12 eventos); funciones de Green de forma de onda
completa (el techo de polarización muestra que el problema es de amplitudes; se reconsideran si C1-C4 fallan).

## 5. Datos y separación (regla 16)

- **Calibración**: las fuentes EGF de la partición tune (objetivos individuales, sin pareja, leídos sin ruido). Es el
  único uso de estos datos ya mirados. Las fuentes que solo se inyectaron en pares no dan fila de calibración: en
  tune quedan 9 de 12 fuentes en Ridgecrest (22 filas) y 6 de 7 en Hi-net. Los objetivos evaluados en `select` vienen
  de 11 fuentes en Ridgecrest (las 12 menos una sin objetivos con snr_med ≥ 5).
- **Selección** (`select`, partición tune): para cada objetivo tune con snr_med ≥ 5 se calibra **sin su evento fuente**
  (todas sus reinyecciones fuera) y se mide m de las seis variantes. Elige una sola candidata: la de mayor
  min(ganancia Hi-net, ganancia Ridgecrest) frente al rayo 1-D; si dos quedan a ≤ 0.02, la de menos parámetros.
- **Confirmación** (`confirm`): eventos del catálogo **nuevos**, nunca usados como fuente ni medidos con ningún
  operador: en los mismos registros de desarrollo, dentro de bloques egf o tune con toda la ventana [t − 30, t + 60] s,
  sin tocar bloques read, aislados (ningún evento con M ≥ M − 1 en [t − 4, t + 15] s), ≥ 6 llegadas con pick AIC y
  snr_med ≥ 5. Calibración con todas las fuentes tune. Control de la exclusión (revisión B, reglas 16 y 40): cada
  fuente inyectada tiene que aparecer en el catálogo con el mismo identificador y quedar excluida; si falta una, la
  corrida se detiene (`split_sources`, prueba positiva y negativa en `tests/test_gcal.py`). Ruido de referencia: el bloque tune enmascarado, como RAY1D.
  Nada se elige con estos eventos. No se leen ventanas reservadas (los registros son los de desarrollo).
- No se usa la ventana de Ridgecrest del hilo de realismo del generador (2019-07-25 a 08-08).

## 6. Criterio (escrito antes de medir; regla 36)

Estadístico confirmatorio, por conjunto: cociente de medianas de m, candidata elegida / rayo 1-D, − 1, con IC 95 %
por remuestreo de eventos (10 000, semilla 20261228). Validez (no negociable): los dos controles de la sección 7
pasan en el conjunto, y n ≥ 15 eventos nuevos; si no, el conjunto es solo descriptivo.
- **Pasa (meta)**: ≥ +20 % en los dos conjuntos **y cota inferior del IC 95 % > 0 en los dos** → se propone un ADR
  para adoptar la candidata antes de P1.
- **Cerca**: todo lo demás que no sea "falla": entre 0 y +20 %; ≥ +20 % con un IC que llega a 0; o un conjunto ≤ 0 y
  el otro > 0 → efecto útil menor o no demostrado; decide el dueño con las cifras.
- **Falla**: ≤ 0 en los dos conjuntos con los controles pasando → negativo registrado; lo siguiente es probar las
  descartadas (sección 4) o un tercer conjunto, y el rayo 1-D queda como última instancia, como pidió el dueño.
**Cambio declarado (regla 14), 2026-12-25, tras la revisión independiente del PR #93:** se añadió la condición de la
cota inferior del IC > 0 a "pasa" y se precisó el caso mixto (un conjunto ≤ 0 y el otro > 0 → "cerca"). Se hizo
después de ver la mitad Ridgecrest de `select` en tune (C4 +28.1 % [+2.2, +47.8]) y antes de correr la mitad Hi-net
y la confirmación. Razón: con n ≈ 15 un +20 % puntual puede tener un IC que cruza 0 (sección 8). El cambio solo
endurece el criterio. **Aprobado por el dueño el 2026-12-25 a las 17:00 (Bogotá), en la tarjeta: "Aprobar el criterio más estricto".**

Descriptivos: las otras candidatas, el recto, la cuota de la estación principal, la fracción de eventos que mejoran,
f_an. Si la selección en tune no da ninguna candidata por encima del rayo, la confirmación se corre igual y se lee así.

## 7. Controles (reglas 39 y 40)

- **Nube, verdad conocida** (`run.py controls`, hecho: PASA, `controls.json`): geometría y modelo reales de cada
  conjunto, 12 eventos de calibración y uno fuera, tensores aleatorios, sd falsos. Positivos: eventos con ganancias
  conocidas (C2 recupera f ≥ 0.99 y correlación de ganancias ≥ 0.95), con una ley de la rejilla (C3 f = 1.00) y con
  las dos (C4 f ≥ 0.99). Negativo: sin nada que calibrar, ganancias = 1 y ninguna candidata pierde (f = 1.00).
  Nota de proceso: la primera versión de este control mezclaba en un mismo grupo eventos con y sin ley (una verdad
  imposible de ajustar) y "falló"; se corrigió el diseño del control antes de tocar datos.
- **Portátil, en la confirmación**: por cada evento nuevo, un evento sintético en su ubicación y origen, hecho con la
  candidata elegida calibrada (+) o con el rayo 1-D (−), sobre el ruido enmascarado y escalado al ‖v‖ del evento. Pasa
  si la ganancia mediana de la candidata frente al rayo es > 0 en el + y ≤ 0 en el −.

- **Negativo más exigente, no incluido (revisión D, hipótesis):** calibrar con eventos hechos con C1 sobre ruido real y
  comprobar que C2 o C4 no ganan fuera de muestra. Mediría el sobreajuste de las ganancias con ruido real. Queda como
  trabajo siguiente si la confirmación pasa.

## 8. Potencia (regla 30)

De RAY1D, la dispersión del log del cociente emparejado de m entre operadores es 0.26 (Hi-net) y 0.40 (Ridgecrest);
para operadores calibrados se supone 0.6. Con α = 0.05 bilateral y 80 %: n = ((1.96 + 0.84)·σ/δ)². Para la meta
(+20 %, δ = 0.18) hacen falta 40-90 eventos; con n = 15 se detectan efectos de +34 % (σ 0.4) a +54 % (σ 0.6). El
diagnóstico sugiere efectos en f de ×1.7-2.6, pero el paso de f a m no está medido. La etapa `count` dice cuántos
eventos hay antes de medir nada; si son pocos, una zona "cerca" no informa y se dirá así. Fuente de más eventos si
hace falta: otras horas de Ridgecrest (SCEDC, red CI, alcanzable desde la nube) en una ventana nueva declarada.

## 9. Riesgos y criterio de pivote (regla 6)

| Riesgo | Prob. | Impacto | Mitigación | Pivote |
|:--|:--|:--|:--|:--|
| La mejora de f no llega a m (lectura, CAP6, ruido) | media | alto | m en la cadena completa es la medida | falla en los dos → descartadas de la sección 4 |
| Concentración en pocas estaciones (transitorios) | media | medio | cuota de la estación principal informada; ruido real en el umbral | cuota > 0.6 y falsas alarmas al alza → ridge mayor por ficha nueva |
| Ganancias que aprenden el mecanismo del nido (Hi-net) | media | medio | ridge 0.1; C3 con 4 parámetros como alternativa | C2/C4 ganan en tune pero no en confirmación → C3 o C1 |
| Pocos eventos nuevos | media | medio | `count` antes | < 15 → otra hora de Ridgecrest |
| Hi-net sin otra región | alta | medio | regla 35: datos del asesor del director | registrado en el plan |

## 10. Orden de ejecución en el portátil

Se corre **entre ensayos de HARPA o cuando terminen, nunca durante un ensayo cronometrado**: la ficha de EQNet2
(punto 6) registra el tiempo de cada ensayo de HARPA, y GCAL usa varios minutos de CPU que lo alterarían. Las tres
órdenes son seguidas y no necesitan GPU.

```
cd <checkout>; git pull; set TTMT_WORK_ROOT=C:/Users/juanj/ttmt/work
python experiments/exploratory/GCAL/run.py count   --out experiments/exploratory/GCAL/count.json
python experiments/exploratory/GCAL/run.py select  --out experiments/exploratory/GCAL/select.json
python experiments/exploratory/GCAL/run.py confirm --select experiments/exploratory/GCAL/select.json --out experiments/exploratory/GCAL/confirm.json
```
Cada salida se guarda en git en la misma rama antes de leer la zona (regla 42), con la consola en `*_out.txt`.

## 11. Límites

Rayo de alta frecuencia en 1-D; las ganancias son de los registros de desarrollo y habría que recalibrarlas por red;
la verdad de los eventos nuevos es el catálogo (ubicación y origen), con picks AIC propios.

## 12. Corrida y lectura (portátil, 2026-12-25, commit 9059cda; salidas en 4f8bee9)

Salidas: `count_out.txt`, `select_out.txt`, `confirm_out.txt` y sus JSON. El primer intento se detuvo porque faltaba
`TTMT_DATA_ROOT` y no calculó nada (`count_out_attempt1_no_data_root.txt`). Las 8 fuentes de Hi-net y las 12 de
Ridgecrest quedaron excluidas de los eventos nuevos (control B).

**Selección (tune, dejando fuera la fuente):** se eligió C4, con puntuación 0.2806. Hi-net: C4 +70.6 % [+9.5, +175.2],
n 49. Ridgecrest: +28.1 % [+2.2, +47.8], n 61. Las demás: C1 −0.8 %, C2 +5.4 %, C3 +7.0 % (mínimo de los dos conjuntos).

**Confirmación (eventos nuevos), lectura según las secciones 6 y 8:**
- **Hi-net: n = 1** (9 eventos aislados en bloques permitidos; solo 1 con ≥ 6 picks y snr_med ≥ 5). Hace falta
  n ≥ 15, así que **no se lee**: Hi-net no confirma nada. El único evento da C4/rayo = 1.04, como dato suelto.
- **Ridgecrest: n = 15** (el mínimo). C4 frente al rayo 1-D: **+34.4 % [95 %: −7.6, +91.5]**, mejora en el 67 % de los
  eventos. Controles: + +123 % (pasa), − −79 % (pasa). La cuota de la estación principal es 0.43, frente a 0.29 del rayo.
- **Zona: "cerca".** La estimación puntual supera la meta, pero la cota inferior del IC no es > 0, y Hi-net no tiene
  muestra válida. Decide el dueño (regla 36). No es un negativo ni un "pasa".
- Descriptivo (Ridgecrest): C2 +31.2 % [−13.6, +99.0]; C3 +10.8 %; C1 +0.5 %; recto −8.6 %.

**Potencia observada (regla 30).** La dispersión del log del cociente C4/rayo por evento es 0.49 en Ridgecrest (n 15).
Con α 0.05 bilateral y 80 %, para la meta de +20 % hacen falta unos 57 eventos con la media del log, y unos 90 con el
cociente de medianas (eficiencia ~0.64). Con 15 eventos y σ 0.49 el efecto detectable es de **+42 % o más** con la media del log (**+55 %** con el cociente de medianas)
(δ = 2.8 · 0.49 / √15 = 0.354), por encima del +34 % observado: el resultado es compatible con la meta pero la muestra
no tenía potencia para demostrarla. (Corregido tras la revisión del PR #93: la primera versión decía +34 %.)

## 13. Mejoras de C4, elegidas solo en tune (declarado 2026-12-25, antes de correr nada de esta sección)

Motivo: el dueño quiere el mejor modelo posible. La confirmación ampliada (si el dueño la aprueba) debe medir una
candidata **congelada antes**; si después se eligiera una mejora, harían falta otros eventos nuevos. Los 15 eventos de
Ridgecrest ya vistos en la sección 12 no cuentan en ninguna confirmación nueva. Nada de esta sección mira esos 15 eventos
ni la muestra ampliada.

Variantes (cada una cambia una sola cosa de C4; C5 las junta). Todas son hipótesis:
- **C4g, rejilla más amplia** (`ATT_GRID_WIDE`, superconjunto de `ATT_GRID`): a 0-4, b_P y b_S hasta 6.4 s⁻¹, r hasta 64.
  Motivo: en la sección 12, b_P = 1.6 y r = 16 quedaron en el borde de la rejilla en los dos conjuntos.
- **C4e, más filas de calibración**: las fuentes EGF leídas de su propio registro (`realdata.egf_library` con los
  `egf_kwargs` del conjunto, la misma llamada que construyó los conjuntos), una fila por fuente, con ruido in situ. Así
  entran las fuentes que solo se inyectaron en pares (Hi-net 8 en lugar de 6; Ridgecrest 12 en lugar de 9). Para cada
  objetivo se deja fuera su fuente, como siempre.
- **C4t, retardos por estación en la lectura**: un retardo P y S por estación, la mediana de (llegada observada −
  predicha) en las filas de calibración sin la fuente del objetivo, sumado a los tiempos predichos del objetivo y del
  ruido. Así se acerca a lo que hará el brazo D, que lee con términos de estación.
- **C5**: C4e + C4g + C4t.

Medida: la etapa `select2` (portátil, por la lectura de los registros), en tune, todos los objetivos con snr_med ≥ 5,
m frente al **mismo rayo 1-D sin retardos** de la sección 5 (es la línea base registrada); el rayo con retardos se da
como descriptivo. Se congela la variante de mayor min(ganancia Hi-net, ganancia Ridgecrest); si varias quedan a ≤ 0.02,
la más simple en el orden C4, C4g, C4t, C4e, C5. Con cinco variantes sobre los mismos 110 objetivos hay optimismo de
selección; por eso la cifra de tune no se informa como confirmación, solo elige.

Controles: los de la nube (sección 7) siguen valiendo para los ajustes; la exclusión de fuentes del registro se
comprueba igual (la etapa se detiene si la biblioteca EGF no da exactamente las fuentes del conjunto). Comprobación de
código en la nube: `select2 --no-egf --sets ss_ridgecrest_2019_egf_v1` (sin biblioteca EGF, no congela nada).

**Cambio declarado (reglas 14 y 26), 2026-12-25, tras la revisión de 84efcb2 y antes de correr `select2` en el
portátil.** La comprobación en la nube (solo Ridgecrest, sin biblioteca EGF) ya se había visto. Las variantes que leen
con retardos (C4t, C5) se juzgan contra **el mejor de los dos rayos 1-D**: la mayor mediana entre el rayo sin retardos y
el rayo leído con los mismos retardos (`ray_t`, `ray_te`). Esa es la comparación que decide, porque lo que importa es
superar a la mejor alternativa. Contra el rayo leído igual se informa aparte, como descriptivo, para saber cuánto aporta
el operador solo. Para C4, C4g y C4e no cambia nada (leen sin retardos). Este cambio solo hace más exigente la
comparación. **Aprobado por el dueño el 2026-12-25 a las 18:33 (Bogotá), en la tarjeta: "Aprobar: contra el mejor rayo".**

**Por qué los retardos bajan el rayo y suben C4 (regla 39; `diag/d9_delays.py`, Ridgecrest tune, n 61).** Medianas de
S del objetivo y del cuantil 0.999 del ruido, con la misma lectura en los dos:

| Lectura | rayo: S / q / m | C4: S / q / m |
|:--|:--|:--|
| tiempos predichos | 33.9 / 51.9 / 0.610 | 47.3 / 64.5 / 0.781 |
| con retardos (sin la fuente del objetivo) | 29.6 / 56.4 / 0.542 | 49.9 / 61.6 / 0.849 |
| en las llegadas observadas verdaderas (oráculo) | 29.7 / 52.5 / 0.560 | 44.6 / 62.8 / 0.699 |

Lectura: leer en las llegadas observadas verdaderas no sube m para ninguno de los dos, así que los tiempos predichos
del 1-D ya leen cerca del pico de energía, y mover la lectura cambia S y q en ±5-10 %. Las diferencias del rayo con y
sin retardos (−11 %) y de C4 con y sin retardos (+9 %) son de ese mismo tamaño. No aparece un error de código: S y q se
mueven con los mismos desplazamientos, y el oráculo de tiempos no da una ganancia sistemática. Por eso la ganancia
propia de C4t sobre C4 es probablemente ruido de selección (hipótesis), y la regla de decidir contra el mejor rayo la
pone a prueba.

### 13.1 Lectura de `select2` (portátil, corrida en 06b967b, salidas en 6151914; solo tune: selección, no confirmación)

Puntuación de la sección 13: la menor de las dos ganancias frente a la mejor lectura del rayo 1-D. C4 0.2806, C4g 0.2747,
C4e 0.1559, **C4t 0.3917**, C5 0.2726. C4t supera a C4 por más del empate (0.02) y **queda congelada** para la
confirmación ampliada (secciones 15 y 16).

| Variante | Hi-net (n 49) frente al mejor rayo | Ridgecrest (n 61) frente al mejor rayo |
|---|---|---|
| C4  | +70.6 % [+9.5, +175.2] | +28.1 % [+2.2, +47.8] |
| C4g | +54.7 % [+1.6, +160.7] | +27.5 % [+2.1, +46.3] |
| C4e | +15.6 % [−26.8, +117.0] | +19.5 % [−2.7, +43.9] |
| C4t | +44.0 % [+4.2, +82.9] | +39.2 % [+9.4, +60.6] |
| C5  | +50.1 % [+10.7, +117.6] | +27.3 % [+0.7, +45.9] |

- **Cuántas variantes (regla 28):** en GCAL se probaron en tune 8 operadores calibrados: C1-C4 (sección 5) y C4g,
  C4e, C4t y C5 (sección 13). Todas las cifras de arriba son de selección, con la fuente del objetivo excluida de la
  calibración, y llevan el sesgo de elegir la mejor de varias. La cifra que cuenta es la de la confirmación.
- C4t no gana en los dos conjuntos: en Hi-net queda por debajo de C4 (+44 % frente a +71 %), y gana por la regla del
  mínimo gracias a Ridgecrest. Sigue en pie la hipótesis de d9 de que parte de su ventaja sobre C4 sea ruido de
  selección. La confirmación con eventos nuevos es la prueba que la cierra.
- Los retardos solos no ayudan al rayo: ray_t frente al rayo simple da +6.8 % en Hi-net y −11.1 % en Ridgecrest, con
  intervalos que cruzan 0. Hipótesis (regla 18): la ganancia de C4t viene de combinar el operador calibrado con la lectura con retardos. La cerraría una prueba con C4 sin retardos y con retardos en eventos nuevos.
- **Reproducción nube–portátil (regla 29):** `select2 --sets ss_ridgecrest_2019_egf_v1` en la nube (datos R0
  verificados con `data/checksums/ridgecrest_2019_R0.sha256`) reproduce los 61 márgenes por objetivo de las 8 columnas
  con una diferencia máxima de 8.4e-10. Salida: `select2_cloud_ridgecrest_repro.json`. La parte Ridgecrest de
  `confirm_ext` puede correr en la nube; Hi-net necesita el portátil.
- C4e y C5, calibradas con la biblioteca EGF (12 filas en Ridgecrest), quedan por debajo. Con tan pocas filas la
  calibración no rinde.

## 14. Decisión del dueño sobre la confirmación (2026-12-25, 18:32 Bogotá)

En la tarjeta "¿Cómo seguimos con C4, que quedó 'cerca'?", el dueño eligió **"Ampliar la confirmación"**: cambio
declarado (regla 14). Para Ridgecrest, 150 eventos de una mitad fija de la lista de aislados reales del hilo de realismo
del generador (PR #94, ventana 2019-07-25 a 08-08). Para Hi-net, datos nuevos del portátil. La muestra y la potencia se
fijan antes de medir; los 15 eventos de la sección 12 no cuentan. Orden: primero `select2` (sección 13) congela la
variante; después se fija la muestra ampliada en una ficha anexa, y solo entonces se mide.

## 15. Muestra de la confirmación ampliada (declarado 2026-12-26, antes de leer ninguna forma de onda de ella)

- **Lista y partición** (fijadas por el hilo de realismo del generador, PR #94, commit 18e332c, anotadas en
  `docs/DATA_USE_LEDGER.md`): `data/manifests/d3_ridgecrest_2019/isolated_events.tsv`
  (sha256 88add3d4…4cdfe2) e `isolated_picks.tsv` (sha256 390ae9ef…a8237). Un evento va a GCAL si
  los primeros 8 bytes little-endian de sha256(f"{scsn_id}|d3-split-v1") / 2^64 < 0.5. Así quedan 1266 eventos
  en GCAL y 1225 en V-3. GCAL nunca usa la mitad de V-3.
- **Elegibles:** eventos de la mitad GCAL con ≥ 6 picks y snr_med ≥ 5. Se excluyen las 12 fuentes EGF de tune
  (`split_sources`; la corrida se detiene si hay una discrepancia de formato) y los 15 eventos de la sección 12.
- **Muestra:** 150 eventos sacados de los elegibles con `numpy.random.default_rng(20261229)`, sin reemplazo y
  ordenados por scsn_id antes del sorteo. Si hay menos de 150 elegibles, se usan todos y se informa n.
- **Operador:** la variante que congele `select2` (sección 13), contra el mejor de los dos rayos 1-D. No se mide
  nada aquí antes de que `select2_out.txt` esté en el repositorio.
- **Criterio:** el de la sección 6, sin cambios. Pasa con ≥ +20 % y cota inferior del IC 95 % > 0 **en los dos
  conjuntos**. Ridgecrest da aquí solo su lectura por conjunto. El veredicto pasa / cerca / falla espera a Hi-net,
  que se declara aparte. Con un solo conjunto no hay "pasa" global. "Cerca" si hay
  ganancia útil sin cumplir eso. Falla en otro caso. Bootstrap por evento, B = 10000, semilla 20261228.
- **Potencia (regla 30):** se usa la sd del log-cociente observada en la sección 12 (0.49). Con n = 150, α = 0.05
  bilateral y potencia 0.80, el efecto detectable es +12 % con la media logarítmica y unos +16 % con el cociente de
  medianas (la misma corrección ×1.31 de la sección 12). Esto es el efecto con el que la cota
  inferior > 0 sale con probabilidad 0.80. Con un efecto real de exactamente +20 %, la probabilidad de que el punto
  quede ≥ +20 % es ~0.5. Para alcanzarlo con probabilidad 0.80 hace falta un efecto real de ~+24 % en media
  logarítmica (ln 1.20 + 0.84·0.49/√150 = 0.216) o ~+33 % en cociente de medianas. La meta es detectable como
  efecto > 0, no garantizada como "pasa".
- **Uso previo, declarado:** la corrida 1 de V-3 leyó ambas mitades, pero solo para validar el generador, sin
  elegir ni ajustar ningún operador. La snr_med de la lista es la SNR de ficha del registro real, no la del
  generador.
- **Pendiente antes de medir:** la etapa `confirm_ext` (código nuevo, con revisión). Descarga las formas de onda
  desde scedc-pds con `tools/data/ridgecrest_isolated.py fetch` y usa las 11 estaciones CI de la lista. El ruido de
  referencia es la masa de ruido tune ya usada. Repite los controles +/− de la sección 7. Además, un control que
  detiene la corrida si algún evento no pertenece a la mitad GCAL.
- **Regla 21:** la lista vive en una rama sin fusionar (PR #94). No se mide hasta que su último commit esté revisado.
- **Hi-net:** se declarará aparte cuando haya datos nuevos del portátil.

### 15.1 Precisiones de implementación (`confirm_ext`, declaradas antes de leer ninguna forma de onda de la muestra)

- "≥ 6 picks" son filas de `isolated_picks.tsv` del evento, P y S sobre las 11 estaciones CI. Con eso y la snr_med de
  la lista se define la elegibilidad sin abrir formas de onda.
- Al medir se aplica la misma regla de uso de la sección 12 (≥ 6 llegadas propias con `pick_event` y snr de ficha
  ≥ 5). Un evento que no la cumple se descarta, se lista y no se sustituye. El n final se informa.
- Las cuentas se pasan a m/s con la sensibilidad de `stations.csv`, igual que el registro tune. Supuesto: la respuesta
  de las 11 estaciones no cambió entre el 4 y el 25 de julio-8 de agosto de 2019. Una estación sin datos o con hueco
  va en ceros, y su número queda en `n_sta`.
- El ruido de referencia (q0.999) y el blanqueo son los de la masa de ruido tune del 4 de julio, comunes a ambos
  operadores. Una diferencia de nivel de ruido entre fechas cambia los márgenes de los dos operadores, no su cociente.
- Calibración: todas las filas tune (y las de la biblioteca EGF si la variante es C4e o C5), sin excluir nada. Los
  eventos de la muestra no son fuentes tune.
- Paradas (regla 40): sha256 distinto en alguna lista; una fila cuya columna split no coincida con la regla; un
  evento muestreado fuera de la mitad GCAL; una fuente EGF tune dentro de la muestra; `select2` sin variante
  congelada; estaciones o coordenadas distintas del conjunto. Prueba con casos positivo y negativo:
  `tests/test_gcal.py::test_widened_sample_split_and_exclusions`.
- Controles +/−: el evento hecho con la variante se genera en sus tiempos. La base es la misma que la de la
  estadística: el mejor de los rayos 1-D leídos en los tiempos predichos y en los de la variante. Con menos de 15
  eventos usables, la lectura es solo descriptiva (sección 6).
- Las exclusiones de las fuentes EGF tune y de los 15 eventos de la sección 12 (todos del 4 de julio) son vacías por
  construcción, porque la muestra es del 25 de julio al 8 de agosto. Quedan como paradas, no como eventos excluidos.
- Un archivo diario necesario que no esté ni en `fetched.sha256` ni en `missing_day_files.txt` detiene la corrida.
- Formas de onda: solo los archivos diarios de los días y estaciones de la muestra. Si faltan, se bajan de scedc-pds
  y cada uno se comprueba contra `data/manifests/d3_ridgecrest_2019/fetched.sha256`; si no coincide, se para.
- Comprobación en la nube: solo las pruebas unitarias. La nube no tiene el registro de Ridgecrest ni las formas de
  onda de la muestra.

## 16. Hi-net en la confirmación ampliada (declarado 2026-12-26, antes de leer ningún byte de la descarga)

- **Datos:** la descarga de V-3 en el portátil, `tools/data/hinet_isolated_fetch.py` (rama claude/v3-gen-fix,
  commit 7c37a1a), con la cuenta NIED del dueño. Usa las 7 estaciones del conjunto y las lecturas de fase JMA, en la
  ventana 2012-09-03 a 09-17 JST, ampliable una vez hasta 10-01. Los crudos quedan en `C:/Users/juanj/ttmt/v3_hinet`,
  fuera del repositorio. Se necesita el permiso escrito del dueño, una sola frase para V-3 y GCAL, pedida en el hilo
  de realismo.
- **Partición:** la forma exacta de `docs/DATA_USE_LEDGER.md`: primeros 8 bytes little-endian de
  sha256(f"{id}|d3-split-v1") / 2^64 < 0.5 → gcal, con el id en el formato del guion (`jma:` + columnas 2 a 17 de la
  lectura JMA; `split()` de `tools/data/hinet_isolated_fetch.py`). GCAL solo mide en la mitad gcal.
- **Muestra:** hasta 150 eventos de la mitad gcal con ≥ 6 picks y snr_med ≥ 5, con `default_rng(20261229)`.
  La regla de uso, la base del mejor rayo, los controles y las paradas son los de las secciones 15 y 15.1. Las
  cuentas se usan tal cual, igual que el registro tune de Hi-net (sens = 1). Con el primer archivo se comprueba que
  la conversión win2sac sea la misma: el RMS de ruido debe tener el mismo orden de magnitud que el tune. Si no, se para
  y se declara.
- **Potencia (regla 30), condicionada al n que dé el catálogo:** sd del log-cociente 0.49 (sección 12), α = 0.05
  bilateral, potencia 0.80. Efecto detectable en media logarítmica: n 15 → +43 %, n 30 → +28 %, n 57 → +20 %,
  n 90 → +16 %, n 150 → +12 %. En cociente de medianas es mayor (secciones 12 y 15).
  Para que el punto quede ≥ +20 % con probabilidad 0.80 hace falta un efecto real mayor (media logarítmica):
  n 15 → +33 %, n 30 → +29 %, n 57 → +27 %, n 90 → +25 %, n 150 → +24 %.
- **Orden:** primero se cuenta el n elegible solo con el catálogo (stages de catálogo y selección, sin formas de
  onda). Ese n y su fila de potencia se escriben aquí antes de leer ondas. Con n < 15 no hay lectura de Hi-net
  (sección 6), y el veredicto de la sección 6 no puede ser "pasa".

### 16.1 Órdenes de Hi-net tras la decisión del dueño de 2026-12-26 (declarado antes de leer nada de Hi-net nuevo)

La decisión "Cada uno con su mejor filtro, n 550" se aplica igual en Hi-net: cada método usa su mejor filtro adaptado,
elegido **en el tune de Hi-net** con la rejilla de la sección 17 (2.0 a 6.0 Hz), antes de leer la muestra. La sección
16 sigue en vigor para los datos, la partición, la muestra (hasta 150) y la potencia.

Orden, en el portátil, entre ensayos de HARPA:

1. **Permiso** del dueño: la frase única del hilo de realismo.
2. **Descarga y recuento solo con catálogo** (los hace el hilo de realismo con su guion; rama claude/v3-gen-fix):
   `python tools/data/hinet_isolated_fetch.py arrivals --work C:/Users/juanj/ttmt/v3_hinet`, después `parse` y
   `select`. El n elegible de la mitad gcal y su fila de potencia se escriben en esta sección antes de `waves`.
3. **Filtro en tune** (rama claude/project-thread-bu2bja, desde `experiments/exploratory/GCAL`; no lee la descarga):
   `D10_SETS=ss_hinet_2012_egf_v1 D10_FCS=2.0,2.5,3.0,3.5,4.0,4.5,5.0,6.0 D10_OUT=diag/d10_hinet_pulse.json
   python diag/d10_pulse.py > diag/d10_hinet_pulse_out.txt`, con los dos TTMT_*_ROOT. El máximo de la mediana de m
   fija cand_fc y ray_fc de Hi-net. Si un máximo cae en el borde (6 Hz), se para y se declara.
4. **Medida** (modo Hi-net de `confirm_ext`, `confirm_ext_hinet_stage`, mismo núcleo `_ext_measure` que Ridgecrest),
   después de `waves` y `snr` del guion de V-3, desde `experiments/exploratory/GCAL`:
   `python run.py confirm_ext --set hinet --work C:/Users/juanj/ttmt/v3_hinet --n 150 --cand-fc <paso 3>
   --ray-fc <paso 3> --out confirm_ext_hinet.json > confirm_ext_hinet_out.txt`.
   Paradas declaradas, además de las de 15.1: el `isolated.json` no se construyó con d3-split-v1; un archivo de
   ventana no está en `windows.sha256` o su hash difiere; los códigos o el inicio de la ventana difieren del guion;
   el orden de estaciones del conjunto difiere; las coordenadas de la lista NIED difieren del conjunto en más de
   0.5 km; un evento cae dentro del registro tune del 2012-09-02; y la comprobación de unidades: el cociente entre el
   RMS de ruido previo al origen y el del tune, en el primer archivo, debe estar en [0.1, 10].
   Recuento de picks: lecturas P y S de JMA en las 7 estaciones, contadas por separado.
   El código se separó en un núcleo común sin cambiar Ridgecrest: con la prueba de humo tune a 4.5/4.0, antes
   (7587449) y después, filas, controles y resumen salen idénticos (`diag/smoke_refactor_equivalence.json`). Las
   pruebas unitarias están en `tests/test_gcal.py::test_hinet_sample_and_window`. No hay prueba de humo de Hi-net en
   la nube porque sus ondas tune solo están en el portátil. Antes del paso 4, en el portátil, se corre la humo de tune de Hi-net
   (`SMOKE_FC=<paso 3> python diag/smoke_confirm_ext_hinet_tune.py > diag/smoke_confirm_ext_hinet_tune_out.txt`).
   Esa prueba arma archivos V-3 falsos con objetivos tune y debe terminar sin parada, con los dos controles pasando.

### 16.2 Unidades, banda y hora de Hi-net (revisión 6513065411, A-C; declarado antes de leer nada nuevo)

- **Tune:** los SAC del registro tune (Match&Locate2, 2012-09-02) son velocidad en **nm/s**. Además vienen limitados en
  banda como un Butterworth de fase cero de 4 polos de 2-8 Hz. Eso se midió en el dispositivo el 2026-11-23 (ficha
  ATLAS-0, enmienda 5, errata 2; CHANGELOG 2026-11-23). El filtro es un ajuste: correlación mediana 0.998.
- **Datos nuevos:** `hinet_isolated_fetch.py` extrae con HinetPy 0.13.0 `win32.extract_sac`. Según su propio código,
  esa función usa `win2sac_32`, que "siempre quita la sensibilidad del instrumento": los SAC salen en **nm/s**, no en
  cuentas (`HinetPy/win32.py`, líneas 42-44 de la rueda 0.13.0). La unidad coincide con el tune y no hace falta
  factor; el docstring del guion de V-3 que dice "counts" está mal y se avisa a ese hilo. **Dependencia:** si en el
  portátil `win2sac_32` no está y la extracción se hace de otra manera (cuentas leídas en Python), entonces hace falta
  la conversión por canal, LSB / (S·10^(G/20))·1e9, con la tabla de canales guardada. En ese caso se para y se declara
  antes de medir.
  Dato del coordinador (2026-12-26): el portátil no tiene `win2sac_32`, así que el guion de V-3 se revisará para
  extraer en Python con la tabla de canales y entregar nm/s. **Requisito, con parada:** cada ventana `win_*.npz` debe
  llevar el campo `unit="nm/s"`, escrito por el guion después de la conversión. Si falta o dice otra cosa, la corrida
  se para (test con un caso sin campo y otro con "counts"). Así se distinguen cuentas y nm/s, que el cociente de RMS
  no separa.
- **Banda:** cada ventana nueva pasa por `butter(N=4, 2-8 Hz)` de scipy aplicado en fase cero (`hinet_match_tune`; |H|² 0.418
  a 1.95 Hz y 0.50 a 8 Hz, como la transferencia medida 0.41 y 0.50; revisión 6513073977 D)
  antes del front end, para que candidata, rayo y controles vean la banda del tune. Test:
  `test_hinet_tune_band_match` (4 Hz pasa con ganancia ~1 y sin desfase; 0.5 Hz y 20 Hz se cortan; 1.95 Hz → 0.41 ± 0.02
  y 8 Hz → 0.50 ± 0.02).
- **Comprobación de unidades en cada archivo** (B): el cociente entre el RMS de ruido previo al origen y el RMS del
  tune debe estar en [0.1, 10]; si un archivo sale de ahí, la corrida se para. Límite declarado: detecta errores de
  unidad grandes (m/s frente a nm/s, 1e9), pero **no** distingue cuentas de nm/s (factor ~0.6). Eso lo cubre la
  dependencia anterior, no este control.
- **Hora:** los tiempos de los SAC tune están en JST (misma nota de ATLAS-0), y `t0_utc` de `datasets.HINET` es en
  realidad JST. Para GCAL solo afecta a la parada "evento dentro del registro tune": el registro empieza 9 h antes de
  lo que indica la etiqueta y sigue cayendo el 2012-09-02, fuera de la ventana de V-3 (desde el 2012-09-03 JST). El
  guion de V-3 trabaja con instantes absolutos (JST con zona), así que origen y ventana usan la misma referencia.
- **Estaciones incompletas:** cualquier hueco pone toda la estación a cero y la deja sin uso, como en Ridgecrest.
- **M (C):** la magnitud JMA se guarda tal cual; si falta, queda `null` (no NaN). Es solo descriptiva.

## 17. Exploración: frecuencia del pulso del filtro adaptado (declarado 2026-12-26, antes de correr; solo tune)

**Motivo.** El hilo del brazo S midió en los 12 EGF de tune de Ridgecrest (hecho medido, aún sin revisar) que los
pulsos reales se centran cerca de 3.3-3.7 Hz, mientras que el filtro adaptado (`kernel.LEGACY`) es un Ricker de 2 Hz.
GCAL calibró la amplitud y no la forma del pulso. C4t congelada no se toca y se confirma tal como está escrita.

**Qué se mide.** Es la misma cadena de `select2` para C4t: calibración tune con la fuente del objetivo excluida,
retardos excluyendo esa fuente y base el mejor rayo 1-D. Solo cambia el Ricker del filtro adaptado, con
fc ∈ {2.0 (referencia), 2.5, 3.0, 3.5, 4.0} Hz. La desviación típica por estación, la máscara de ruido, el q0.999 y
las filas de calibración se recalculan con cada fc. Una sola fc no añade dimensiones: Q sigue teniendo 6 columnas.
La banda de entrada (0.5-6 Hz, 16 Hz) no cambia, así que no toca la decisión de FE-FIX sobre la banda. El blanqueo
sigue siendo diag(1/sd), con sd del mismo filtro (ADR-0012).

**Lectura, fijada ahora.** Por conjunto y fc: la mediana de m de C4t frente a C4t con 2 Hz, y la del rayo con fc
frente al rayo con 2 Hz, con bootstrap por realización (B 10000, semilla 20261228). Se informa también el q0.999 de
ruido, para ver si el nivel de ruido sube. Se dice que el pulso "promete" si una fc da ≥ +10 % sobre C4t con 2 Hz
en los dos conjuntos, con la cota inferior > 0 al menos en uno. Si promete, se propone declarar antes de la
confirmación ampliada una candidata adicional, C4t-k con la fc elegida por la regla del mínimo entre conjuntos. Se
confirmaría en la misma muestra, junto a C4t y con corrección de Holm para dos comparaciones, en vez de gastar otra
muestra. Una base de varios pulsos o una fc por fase solo se exploran si la fc única promete. Todo esto es de
selección sobre tune, que ya se usó para elegir C4t: nada de esta sección es un resultado confirmado.

**Entorno.** En la nube: conjuntos tune y datos R0 verificados; Hi-net tune sin el registro. C4t no necesita la
biblioteca EGF.

### 17.1 Lectura (nube, solo Ridgecrest tune, n 61; Hi-net tune necesita el portátil). Salidas: `diag/d10_pulse_out.txt`, `.json`

| fc (Hz) | C4t frente a C4t con 2 Hz | rayo frente a rayo con 2 Hz | q0.999 de ruido de C4t | mediana de m: C4t / rayo / rayo con retardos |
|---|---|---|---|---|
| 2.0 | — | — | — | 0.849 / 0.610 / 0.542 |
| 2.5 | −5.1 % [−12.9, +10.1] | −0.1 % | −1.8 % | 0.806 / 0.609 / 0.725 |
| 3.0 | −9.4 % [−19.1, +4.9] | +6.6 % | −3.8 % | 0.769 / 0.650 / 0.679 |
| 3.5 | −4.0 % [−12.5, +13.6] | +19.8 % | −6.6 % | 0.815 / 0.731 / 0.653 |
| 4.0 | +6.5 % [−7.2, +21.6] | +28.4 % | −12.2 % | 0.904 / 0.783 / 0.590 |

- **El pulso no promete para C4t** según la regla de la sección 17: ninguna fc da ≥ +10 % en Ridgecrest, así que
  tampoco puede darlo en los dos conjuntos. No se propone candidata C4t-k. Es una lectura de selección, no un
  negativo registrado.
- **Hecho medido con consecuencia para la comparación (regla 26):** el rayo 1-D sí mejora con un pulso más agudo
  (+28 % con 4 Hz). Frente al mejor rayo de todas las fc, que es el de 4 Hz (0.783, elegido dentro de la muestra y por
  tanto optimista para el rayo), C4t con 2 Hz (0.849) gana solo un +8 %, no el +39 % que da frente al rayo con 2 Hz.
  Hipótesis (regla 18): la calibración de C4t ya compensa parte del desajuste de pulso, y por eso un rayo con un filtro
  mejor ajustado acorta la distancia. La cerraría la misma medida en Hi-net y en eventos nuevos.
- El nivel de ruido no sube: q0.999 baja con fc mayor.

### 17.2 Potencia frente a una ventaja de ~+8 % (regla 30; cálculo previo, sin leer ningún evento nuevo)

Supuesto: si la base decisiva fuera el rayo con su mejor filtro, la ventaja esperada de C4t sería de ~+8 % (17.1,
tune, optimista para el rayo). Criterio aprobado: cota inferior del IC 95 % > 0. Se usa α = 0.05 bilateral y una
aproximación normal sobre el log-cociente por evento.

| sd del log-cociente | potencia con n 150 para +8 % | efecto detectable con n 150 (potencia 0.80) | n para potencia 0.80 (media log) | n para potencia 0.80 (cociente de medianas, ×1.31) |
|---|---|---|---|---|
| 0.49 (sección 12, C4 frente al rayo, eventos nuevos) | 0.49 | +12 % | 319 | 547 |
| 0.62 (tune, C4t con 2 Hz frente al rayo con 4 Hz, n 61) | 0.33 | +15 % | 516 | 884 |

- Con 150 eventos, un +8 % real tendría entre un 33 % y un 49 % de probabilidad de dejar la cota inferior por encima
  de 0. Es poca potencia.
- Elegibles en la mitad gcal (solo metadatos de la lista: ≥ 6 picks de analista y snr_med ≥ 5): **1259**. Caben entre
  319 y 884 eventos. Bajar más ondas cuesta solo tiempo de descarga desde scedc-pds (regla 10: unos 6 minutos para
  la ventana entera, según el hilo de realismo).
- La sd de tune sale de reinyecciones de solo 12 fuentes y no es independiente. Se tomaría como cota pesimista.
- Ni la base ni la muestra cambian aquí: dependen de la decisión del dueño (tarjeta del 2026-12-26). Si aprueba el
  rayo con su mejor filtro, la propuesta es subir n a 550 (≈ potencia 0.80 con sd 0.49 en cociente de medianas),
  con la misma regla de sorteo y semilla. Sería un cambio declarado antes de leer.

Potencia para un +8 % con muestras mayores (misma aproximación; "medianas" aplica el factor ×1.31 de la sección 12):

| n | sd 0.49, media log | sd 0.49, medianas | sd 0.62, media log | sd 0.62, medianas | quedan sin gastar en la mitad gcal |
|---|---|---|---|---|---|
| 550 | 0.96 | 0.80 | 0.83 | 0.60 | 709 |
| 1259 (todos los elegibles) | 1.00 | 0.99 | 0.99 | 0.92 | 0 |

### 17.3 Ampliación de la rejilla del rayo (declarada 2026-12-26 tras la revisión 6512495784, antes de correrla)

El rayo sigue mejorando en el borde de la rejilla (4 Hz), así que se mide además con fc ∈ {4.5, 5.0, 6.0} Hz. Es la
misma cadena de d10, solo Ridgecrest tune, con salidas `diag/d10b_pulse_out.txt` y `.json`. Con un muestreo de
16 Hz, el Ricker de 6 Hz queda cerca de Nyquist (8 Hz), así que ese punto se marca. El "mejor filtro del rayo" será la
fc con mayor mediana de m del rayo en la rejilla completa (2 a 6 Hz). Si el máximo vuelve a caer en el borde (6 Hz),
se escribe que la elección queda acotada.

#### 17.3 Lectura (salidas `diag/d10b_pulse_out.txt`, `.json`; Ridgecrest tune, n 61)

Mediana de m en la rejilla completa (C4t / rayo / rayo con retardos):

| fc (Hz) | 2.0 | 2.5 | 3.0 | 3.5 | 4.0 | 4.5 | 5.0 | 6.0* |
|---|---|---|---|---|---|---|---|---|
| C4t | 0.849 | 0.806 | 0.769 | 0.815 | 0.904 | **0.951** | 0.936 | 0.926 |
| rayo | 0.610 | 0.609 | 0.650 | 0.731 | **0.783** | 0.748 | 0.755 | 0.714 |
| rayo con retardos | 0.542 | 0.725 | 0.679 | 0.653 | 0.590 | 0.588 | 0.602 | 0.600 |

\* 6 Hz queda cerca de Nyquist.

- El mejor filtro del rayo es el de **4 Hz**, un máximo interior, así que la elección no queda acotada por la rejilla.
  El de C4t es el de **4.5 Hz**.
- Las tres lecturas, todas de selección en tune:
  - C4t congelada (2 Hz) frente al mejor rayo (4 Hz): **+8.4 %**.
  - Con el mismo filtro, 4 Hz: **+15.5 %**.
  - Cada uno con su mejor filtro (C4t con 4.5 Hz frente al rayo con 4 Hz): **+21.4 %**. La sd del log-cociente es
    0.62.
  Las dos fc se eligieron en la misma muestra que se lee, y eso favorece a ambos métodos. No tiene por qué ser por igual (regla 18): C4t salió de 8 operadores × 8 filtros y el rayo de 8 filtros. La medida la da la confirmación.
- **Intentos (regla 28):** en tune se probaron 8 operadores (secciones 5 y 13) y C4t con 8 filtros. El rayo se midió
  con 8 filtros. La fila de 2 Hz de d10b repite la de d10 (diferencia 0): es una repetición, no otro intento. Hi-net tune sin medir con otros filtros, porque sus ondas están solo en el portátil.

#### 17.4 Propuesta para el dueño (cambio declarado; no se aplica sin su visto bueno)

Comparación más justa (regla 26): cada método con su mejor filtro, elegido en tune con la misma rejilla.

- **Candidata nueva C4t-k:** C4t con el filtro de mayor mediana de m en tune. En Ridgecrest eso es 4.5 Hz. La base es
  el mejor de las lecturas del rayo (con y sin retardos) con su mejor filtro: 4 Hz en Ridgecrest. Hi-net elige sus
  dos filtros en su tune, en el portátil, antes de leer nada nuevo. Un filtro por red es razonable porque la
  frecuencia del pulso cambia con la atenuación de cada red.
- **C4t congelada no se toca.** Si el dueño acepta la base nueva, C4t (2 Hz) y C4t-k se confirman en la misma muestra
  contra esa base, con Holm para dos comparaciones.
- **Potencia** (α 0.05 bilateral; un +15 % como efecto real conservador frente al +21 % de selección):

  | n | sd 0.49, media log | sd 0.49, medianas | sd 0.62, media log | sd 0.62, medianas |
  |---|---|---|---|---|
  | 150 | 0.94 | 0.76 | 0.78 | 0.55 |
  | 300 | 1.00 | 0.97 | 0.98 | 0.86 |

  Para un +8 % (C4t con 2 Hz) véase 17.2: hacen falta 550 o más.
- **Muestra propuesta para Ridgecrest:** 550 eventos de la mitad gcal, con la misma regla y semilla (20261229) y
  n = 550 en `ext_sample`. No es una ampliación anidada de los 150 (`choice` sin reemplazo no anida), pero no hace
  falta, porque no se ha leído ningún evento de la muestra. Cubre C4t-k con potencia ≥ 0.98
  y C4t con 2 Hz con ≥ 0.60. Quedan 709 elegibles sin gastar. Para cubrir también C4t con 2 Hz con potencia ~0.92 en
  el peor caso, harían falta los 1259, sin dejar reserva.

**Corrección por Holm (revisión 6512508921, A).** Con dos comparaciones, la primera de Holm se prueba con α 0.025
bilateral, y la regla "pasa" usa el IC ajustado: IC de 97.5 % para la comparación con el p menor e IC de 95 % para la
otra si la primera rechaza. Potencia con α 0.025, en el orden sd 0.49 media log / sd 0.49 medianas / sd 0.62 media
log / sd 0.62 medianas:

| efecto real | n 150 | n 300 | n 550 | n 1259 |
|---|---|---|---|---|
| +15 % (C4t-k) | 0.89 / 0.66 / 0.70 / 0.45 | 1.00 / 0.94 / 0.95 / 0.77 | 1.00 / 1.00 / 1.00 / 0.96 | 1.00 en todas |
| +8 % (C4t con 2 Hz) | 0.38 / 0.22 / 0.24 / 0.14 | 0.68 / 0.43 / 0.46 / 0.27 | 0.93 / 0.72 / 0.75 / 0.49 | 1.00 / 0.98 / 0.98 / 0.87 |

Con n 550, C4t-k queda cubierta (≥ 0.96) y C4t con 2 Hz entre 0.49 y 0.93. La propuesta sigue siendo n 550, y el dueño
decide si prefiere los 1259 para cubrir también C4t con 2 Hz.

**Recomendación final, antes de leer nada (2026-12-26).** Una sola comparación principal: **C4t-k frente al mejor rayo
1-D, cada uno con su mejor filtro elegido en tune**, con α 0.05 y la regla "pasa" de la sección 6. C4t con 2 Hz se
informa como descriptiva, frente a esa base y frente al rayo con 2 Hz de la base original. Con n 550 y un +15 % real,
la potencia va de 0.98 (sd 0.62, medianas) a 1.00. Repartir α con Holm dejaría C4t con 2 Hz entre 0.49 y 0.93 sin
mejorar la prueba de C4t-k. Quedan 709 elegibles sin gastar. Es un cambio declarado: lo decide el dueño.

**Qué salida esperar (revisión 6512513083, D; reglas 30 y 36).** Las potencias anteriores son las de "cota inferior
> 0", no las de "pasa". "Pasa" (sección 6) exige además un punto ≥ +20 % en los dos conjuntos. Con n 550 en
Ridgecrest:
- Con un +15 % real, P(punto ≥ +20 %) va de 0.02 a 0.11. La salida esperada es "cerca", aunque la cota pase.
- Con el +21.4 % de selección, esa probabilidad va de 0.63 a 0.71.
- Hi-net: su muestra nueva está declarada en la sección 16, pero su n se conoce solo tras el catálogo y su filtro se
  elige en el portátil. Sin un Hi-net válido (n ≥ 15) no hay "pasa"; lo máximo es "cerca".
No se relaja nada. Si el dueño quisiera una regla solo para Ridgecrest, sería otro cambio declarado con su aprobación.

**Hi-net (sección 16), con el mismo criterio.** Su muestra sigue la sección 16: n conocido solo tras el catálogo,
filtro de cada método elegido en su tune en el portátil y descarga sujeta al permiso del dueño. Allí ya están las
potencias de "ventaja demostrada" en función de n y el efecto necesario para que el punto quede ≥ +20 % con
probabilidad 0.80. Hasta que Hi-net esté medido con n ≥ 15, Ridgecrest solo puede llevar a "cerca". La meta de +20 %
se mantiene (regla 36).

**Código listo para la opción recomendada (sin aplicar el cambio de criterio).** `confirm_ext` acepta `--n`, `--cand-fc`
y `--ray-fc`. Por omisión (150, 2 Hz, 2 Hz) es el diseño de la sección 15. Con `--n 550 --cand-fc 4.5 --ray-fc 4.0` da
la prueba principal de 17.4 y, como descriptivas, C4t con 2 Hz frente a la misma base y frente al rayo con 2 Hz. Cada
filtro reconstruye su ruido de referencia, sd, pesos y calibración. Los controles +/− pasan por el filtro de cada
método. Comprobación del código, sin ninguna medida: `diag/smoke_confirm_ext_tune.py` corre la etapa completa sobre
objetivos tune de Ridgecrest, haciéndolos pasar por eventos de la lista. Salida en `diag/smoke_confirm_ext_tune_out.txt`
(6 usables; controles + y − pasan). Esa prueba encontró un fallo, ya corregido: `bases` no estaba definida
cuando no había eventos usables.
Equivalencia con 2/2 (revisión 6512543448, A): la misma prueba de humo con `SMOKE_FC=2.0,2.0` sobre 9949c8e (código
revisado de la sección 15) y sobre esta rama da diferencia 0 en las 6 filas (cand↔C4t, ray, ray_d y las columnas @2),
en los 12 controles, en la ganancia, en el IC y en los controles +/−. Salida en `diag/smoke_2_2_equivalence.json`.
Solo objetivos tune.

**Aprobado por el dueño el 2026-12-26 a las 00:36 (Bogotá), en la tarjeta: "Cada uno con su mejor filtro, n 550".**
Corrida de Ridgecrest: `confirm_ext --n 550 --cand-fc 4.5 --ray-fc 4.0`. Prueba principal: C4t con 4.5 Hz frente al mejor
rayo 1-D con 4 Hz, α 0.05. C4t con 2 Hz es descriptiva. La regla "pasa" de la sección 6 no cambia: sin Hi-net válido,
lo máximo es "cerca". Hi-net elige sus dos filtros en su tune, en el portátil, antes de leer nada nuevo.

## 18. Lectura de la confirmación ampliada de Ridgecrest (nube, 2026-12-26; rama en 43237db + d7a9076)

Orden: `confirm_ext --n 550 --cand-fc 4.5 --ray-fc 4.0`. Salidas en `confirm_ext.json` y `confirm_ext_out.txt`. Un
primer intento se cortó durante la descarga por un reinicio de conexión con scedc-pds (`URLError 104`). La segunda
corrida reanudó con los archivos ya bajados, verificados uno a uno por sha256. Esa consola se sobrescribió y no se
guardó; no llegó a calcular ningún margen.

- Muestra: 550 de 1259 elegibles; 550 usables (0 descartados). Archivos diarios: 444 de 462 verificados; los 18
  restantes faltan en SCEDC según `missing_day_files.txt`. Mediana de 11 estaciones, snr_med 22.4, M 1.18.
- **Prueba principal: C4t con 4.5 Hz frente al mejor rayo 1-D con 4 Hz: +73.3 % [IC 95 % +56.1, +91.1]**, con
  mejora en el 76 % de los eventos. La cota inferior es > 0 y el punto ≥ +20 %. Medianas de m: 0.369 frente a 0.202
  (rayo) y 0.213 (rayo con retardos).
- Descriptivas: C4t con 2 Hz frente a la misma base, +68.3 % [+57.4, +90.7]; C4t con 2 Hz frente al rayo con 2 Hz,
  +98.9 % [+82.5, +127.5]; candidata frente al rayo leído igual, +73.3 %.
- Controles: + +93.9 % (pasa) y − −49.1 % (pasa). Cuota de la estación principal: rayo 0.28, candidata 0.45.
- **Zona:** Ridgecrest cumple por su lado (punto ≥ +20 % y cota inferior > 0, n ≥ 15). La sección 6 exige los dos
  conjuntos, así que el veredicto queda **"cerca" hasta que Hi-net esté medido** (sección 16). No es "pasa".
- Observaciones, no conclusiones:
  - La ganancia es mucho mayor que en tune (+21 %). Hipótesis (regla 18): los eventos reales aislados se parecen menos
    entre sí que las reinyecciones de 12 fuentes, y el rayo sin calibrar pierde más con ellos.
  - Las medianas de m están por debajo de 1 para los dos métodos, con eventos de M ~1.2 contra el ruido de referencia
    del 4 de julio. El cociente es comparable; los valores absolutos no son tasas de detección.

### 18.1 Ruido de referencia de la misma fecha (revisión 6513010316, A; descriptivo, declarado antes de correr)

Se repite el cociente principal cambiando solo el ruido de referencia del q0.999. En vez de la masa de ruido tune
del 4 de julio, se usan los tramos previos al origen de los mismos 550 eventos, [t − 30 s, t − 1 s], sin evento
catalogado a ±30 s y 30 km (regla de aislamiento de D-3); no se filtró el resto del catálogo, así que puede
haber eventos más lejanos o la coda de uno anterior, igual para los dos métodos. Cada tramo pasa por el front end de su filtro; se
recortan 2 s en cada borde y se concatenan. El q0.999 de cada operador sale de 10 000 orígenes sorteados en ese ruido
con semilla 20261230. Operadores, pesos (sd del 4 de julio) y S_mt de los eventos no cambian. No se lee ningún dato
nuevo: son los mismos archivos diarios ya verificados. Es una lectura descriptiva de comparación justa (regla 26), no
cambia la zona y no sustituye la prueba principal. Guion: `diag/d11_noise_same_date.py`.
Criterio de lectura, escrito antes de ver el resultado: si la ganancia con el ruido de la misma fecha queda con la cota
inferior > 0, el +73 % se presenta junto a esta cifra como robusto a la fecha del ruido. Si la cota cruza 0, o el
punto baja de +20 %, el +73 % se presenta como dependiente del ruido de referencia, y la comparación justa queda
abierta hasta resolverlo. En los dos casos se informan las dos cifras con su intervalo.

**Escala (revisión 6513010316, B).** El 96 % de los eventos tiene m < 1 con la candidata y el 98 % con el rayo.
La cifra es un cociente de márgenes por debajo del umbral de 0.999 del ruido, no una ganancia en tasa de detección.

**Lectura de 18.1** (`diag/d11_noise_same_date_out.txt` y `.json`). El criterio se escribió (8d0c9c0) con la corrida
ya lanzada, pero antes de ver su salida. Con el ruido de la misma fecha (220 000 muestras, 10 000 orígenes), C4t con
4.5 Hz frente al mejor rayo 1-D con 4 Hz da **+98.7 % [IC 95 % +76.0, +114.9]**, con mejora en el 79 % de los
eventos. La registrada es +73.3 % [+56.1, +91.1]. La cota inferior sigue > 0 y el punto ≥ +20 %. Por el criterio
escrito, **el resultado es robusto a la fecha del ruido**. Los márgenes absolutos suben (medianas: candidata 0.799,
rayo 0.399), porque el ruido de finales de julio es más tranquilo que el del 4 de julio. La cifra que cuenta sigue
siendo la registrada.
Los tramos se concatenan, así que un origen cerca del final de un tramo lee algunas estaciones del tramo siguiente
(otro evento y otra hora). Sigue siendo ruido y vale como referencia. La magnitud depende de la referencia de ruido
(+73 % y +99 %), pero el signo y la zona no. Ante el dueño se dan las dos cifras, y la que cuenta es la registrada
(revisión 6513040660, a y b).

## 19. Filtro de Hi-net para la confirmación (propuesta, 2026-12-26; antes de leer ningún evento nuevo de Hi-net)

**Qué pasó.** d10 en el tune de Hi-net (609200d, n 49):
- C4t frente a C4t a 2 Hz da +24 % a +40 % de 2.5 a 6 Hz, con una meseta de 3.5 a 6 Hz: +39.4 % [+18.8, +83.3] a
  3.5 Hz, +34.9 % [+11.0, +86.8] a 4.5 Hz y +39.6 % [+14.0, +87.4] a 6 Hz. Los intervalos se solapan casi del todo.
- El rayo tiene su máximo en 3.0 Hz (+4.5 % frente a 2 Hz).
- La regla de 16.1 (paso 3) dice que, si un máximo cae en el borde (6 Hz), se para y se declara. **Se para.** La
  regla no se cambia en silencio (regla 14).

**Propuesta (necesita el visto bueno del dueño):**
- **C4t a 4.5 Hz y el rayo a 3.0 Hz.** 4.5 Hz es el valor ya confirmado en Ridgecrest y está dentro de la meseta: con
  n 49, ningún punto de 3.5 a 6 Hz se distingue de otro. Usarlo en las dos redes evita elegir con ruido un filtro por
  red. El rayo queda en su máximo interior, así que "cada uno con su mejor filtro" se cumple para el rival.
- **Fila secundaria declarada:** C4t a 2 Hz frente al mejor rayo. Es la combinación que P1 usaría si el dueño la
  elige, porque su lag está confirmado (p1_cal_card §15.2). Se informa, no decide.
- **Alternativas:**
  - El fc más bajo dentro de la incertidumbre del máximo (3.5 Hz). Es defendible, pero obliga a un filtro distinto
    por red.
  - Ampliar la rejilla por encima de 6 Hz. No: la banda del front end y la del tune de Hi-net (2-8 Hz) acaban cerca
    de ahí.

### 19.1 Corrección tras la revisión (incoherencia entre la primaria de Hi-net y el filtro de P1)

La primaria de Hi-net debe probar el filtro con el que el modelo entraría en P1. La tarjeta del dueño junta las dos
cosas. Lo que ya está medido en cada filtro:
- **2 Hz.** Ridgecrest: +68.3 % [+57.4, +90.7] (n 550). Es una fila declarada de confirm_ext, no la primaria; en tune
  daba +8 %. Hi-net tune: +47 % frente al mejor rayo (3 Hz), descriptivo, cociente de medianas de d10, n 49. Lag
  confirmado en las dos redes.
- **4.5 Hz.** Ridgecrest: +73.3 % [+56.1, +91.1], primaria confirmada. Hi-net tune: +99 %, descriptivo. El lag de S
  a este filtro no se puede confirmar con la regla actual (p1_cal_card §15.1).
- **Potencia en Hi-net** (sección 16; sd 0.49, potencia 0.80): el efecto detectable es +28 % con n 30 y +20 % con
  n 57. Con dos coprimarias y Holm (α 0.025 cada una) sube a unos +31 % y +22 %. Los dos efectos de tune pasan ese
  umbral si n ≥ 30. El n elegible de Hi-net aún no se conoce.
- **Riesgo para P1:** un error de ±0.06 s en el lag baja la puntuación de los aciertos verdaderos entre un 54 % y un
  60 % (diag/armd_lag_sensitivity, en la rama p1/operador-senal).

### 19.2 Decisión del dueño (2026-12-26 12:45 Bogotá, tarjeta): "2 Hz"

- El modelo nuevo (C4t) entra a P1 con el filtro de 2 Hz (LEGACY) y los lags confirmados: Hi-net 0.25 s, Ridgecrest
  P 0.125 s y S 0.19 s.
- **La primaria de Hi-net es C4t a 2 Hz frente al mejor rayo 1-D, que va a 3.0 Hz (su máximo interior en tune).** Se
  fija aquí antes de leer ningún evento nuevo de Hi-net. La parada del borde (sección 19) queda resuelta así: el
  filtro de C4t ya no se elige con d10.
- Órdenes del portátil, que sustituyen los `<cand>` y `<ray>` de 16.1:
  - `SMOKE_FC=2.0,3.0 python diag/smoke_confirm_ext_hinet_tune.py > diag/smoke_confirm_ext_hinet_tune_out.txt`
  - `python run.py confirm_ext --set hinet --work C:/Users/juanj/ttmt/v3_hinet --n 150 --cand-fc 2.0 --ray-fc 3.0
    --out confirm_ext_hinet.json > confirm_ext_hinet_out.txt`
- La regla de paso (sección 6) no cambia. La zona final no mezcla filtros: para el operador que usa P1 (C4t a
  2 Hz), la evidencia de Ridgecrest es la fila de 2 Hz, +68.3 % [+57.4, +90.7] (n 550), declarada antes de correr, y
  la de Hi-net es su primaria a 2 Hz. La primaria registrada de Ridgecrest a 4.5 Hz (+73.3 %) se informa aparte, como
  resultado de ese filtro (revisión de 09b4d16).

### 19.3 Second declared test in Hi-net: C4t at 4.5 Hz (owner 2026-12-26 13:44 Bogotá: "todos los posibles caminos")

Written before any new Hi-net event is read.
- **Family of two tests, Holm-corrected.**
  - T1 (primary, owner's choice): C4t at 2 Hz against the best 1-D ray at 3.0 Hz.
  - T2 (declared second test): C4t at 4.5 Hz against the same ray at 3.0 Hz. 4.5 Hz is the filter confirmed in
    Ridgecrest, and it lies on the Hi-net tune plateau (3.5-6 Hz).
- **Holm, one-sided.** p = bootstrap share ≤ 0 (`p_one_sided`; this field is new and changes no other value). The
  smaller p is tested at 0.0125 and the other at 0.025. A test "passes" only if its Holm step rejects AND its point
  estimate is ≥ +20 % (section 6, unchanged). Without Holm rejection it is "near" or "fails" as in section 6.
- **P1 does not change because of T2.** C4t enters P1 at 2 Hz (§19.2). If T2 passes and T1 does not, that goes to
  the owner as a new decision.
- Power (n from the Hi-net eligible count, written in §16 before reading): it is recomputed at α 0.0125 when the
  n arrives.
- Third laptop order (after the second, same branch and data):
  `python run.py confirm_ext --set hinet --work C:/Users/juanj/ttmt/v3_hinet --n 150 --cand-fc 4.5 --ray-fc 3.0
  --out confirm_ext_hinet_45.json > confirm_ext_hinet_45_out.txt`.
  It reuses the same events (same seed), so it reads no extra data.

### 19.4 Hi-net: fixed sequence instead of Holm (coordinator 2026-12-26 21:54 UTC, before any new Hi-net event is read; replaces the Holm rule of 19.3)

- T1 (C4t at 2 Hz vs the best 1-D ray at 3.0 Hz) is tested exactly as the owner approved (§19.2): two-sided 95 % CI,
  section 6 rule, α unchanged.
- T2 (C4t at 4.5 Hz vs the same ray) is tested at the same α **only if T1 passes**. Otherwise T2 is descriptive.
  The fixed sequence keeps the family-wise error at α and leaves T1 untouched.
- `p_one_sided` stays in the outputs as information only. The third laptop order of 19.3 is unchanged.

### 19.5 Smoke unit stop (543121a): first probe and the second one

- First probe (9badb42, tune label 0, event 6): units are consistent.
  - Window ratio as run.py 1.38; both banded 1.42; both unbanded 1.41.
  - The tune noise loses only 3 % to the 2-8 Hz band, so the tune arrays are already in that band (§16.2 holds).
  - The noise has no zeros; the signal array is 51 % zeros (no injected wave there), as expected.
  - So the 0.00516 of event 3 is not a unit or band mismatch in general. Its cause is not known yet.
- Second probe (`diag/hinet_unit_probe2.py`, read-only):
  - It rebuilds the smoke's windows with the smoke's own code. For every window it prints the stage's ratio, the
    raw and banded pre-origin std per station, the zero fraction, and the tune noise std on the same samples.
  - Dry run in the cloud with the fakes passes (`HN_PROBE_FAKE=1`).
  - The control (0.1 to 10) is not touched.

### 19.6 Smoke unit stop: cause found and fixed (probe 2, 264aaeb)

- **Cause (measured).** The tune noise block is not stationary. At ATKH, the noise on the samples of smoke window
  3 (t 104-129 s) has std 65 nm/s; on those of window 6 (142-167 s) it has 26 862 nm/s, about 400× more, and the
  same holds at every station. The old reference was the std of the whole 300 s block (1565 nm/s), so it was set by
  the loud stretch. A window from the quiet stretch then gave 0.005. The units were right (probe 1). The check
  compared a quiet window with a loud reference.
- **Fix: `noise_floor`.** It is the quiet floor of the data: per trace, the 5th percentile of 2-s RMS, then the
  median over traces. It is used for the tune reference and for each file, on the whole 90-s read window.
  - The limits stay 0.1-10.
  - A unit error still moves the floor by its full factor, so a ×1e9 error still stops the run.
  - An energy burst does not move it: ×400 on half the data changes the floor by < 2×.
  - These are checked in `diag/smoke_hinet_cloud_dryrun.py`. Its fake tune noise now has a ×400 half, and it passes.
- **Effect on other readings (checked in code).** The weights (`station_sd`, median |x|) and the noise peak vectors
  (catalogued events masked) are robust already, and both methods share them. So the filter choice (d10) and the
  statistic are not affected by this defect.
  - Hypothesis: an uncatalogued loud stretch would inflate the null's tail for both methods alike. The stage now
    prints the share of unmasked 2-s windows above 10× the floor (descriptive) to measure it.
- **New smoke order** (laptop, between HARPA trials, at this commit):
  `SMOKE_FC=2.0,3.0 python diag/smoke_confirm_ext_hinet_tune.py > diag/smoke_confirm_ext_hinet_tune_out.txt`
- **If the tune noise has many loud stretches (declared before the real confirmation).** The stage prints the
  share of unmasked 2-s windows above 10× the floor. These are probably uncatalogued events.
  - **The primary is read as registered whatever the share.** The noise reference is shared by both methods. A
    loud stretch raises the null's tail for the candidate and for the ray. **Hypothesis:** that makes the test
    conservative, not biased towards C4t. It holds only if both operators score alike on those stretches, and the
    masked sensitivity below is the test that settles it.
  - **If the share is > 5 %, a sensitivity is reported beside the primary**, labelled descriptive. It is the same
    statistic with those windows (and ±2 s around them) added to the catalogue mask in the noise reference.
    - If it agrees in zone with the primary, the primary stands as is.
    - If it changes the zone, the result goes to the owner with both readings and is not used for P1 until he
      decides (rules 14 and 36).
  - Neither the 0.1-10 unit limits nor the pass rule change.

### 19.7 Third smoke (8cf262c): unit check passes; two problems, and what is done (declared before the next smoke)

- **Loud stretches: 41 % of the unmasked 2-s windows are above 10× the floor.** The §19.6 sensitivity is therefore
  triggered (> 5 %).
  - Code: `loud_keep` masks, per station, every 2-s window whose RMS on any component exceeds 10× the floor, ±2 s.
    The noise peak vectors of every filter are recomputed with that mask, and the statistic, controls and
    descriptive rows are re-read into `<out>_loudmask.json`. It runs whenever the share is > `LOUD_SHARE` (0.05).
  - Controls in the cloud dry run: the quiet half is kept (> 95 %) and the ×400 half is masked (< 5 % kept).
- **Is the tune noise a usable reference?** With 41 % loud, that is an open question. Rule 44 options:
  - (a) the registered reference (catalogue mask), which stays the primary;
  - (b) (a) plus the loud mask, the sensitivity above;
  - (c) a same-date reference from the pre-origin stretches of the new windows themselves, as Ridgecrest §18.1
    did. This one is not coded yet; it will be written and reviewed before the real run if (a) and (b) disagree in
    zone.
  The primary stays (a), as registered.
- **0 of 2 usable.** Both were dropped by the section 12 rule (≥ 6 automatic picks and snr_med ≥ 5), so the smoke
  never reached the statistic. Changes, with the bar unchanged:
  - The stage now prints and stores why each event is dropped: picks, snr_med, stations.
  - The smoke reads every tune label, with each label's events offset by 400 s so window names differ, up to 40
    windows (`SMOKE_NMAX`), so enough targets reach the statistic and the controls.
  - Hypothesis, to be measured by this smoke: weak injected targets (SNR 3-60) fail the rule. Real V-3 events are
    preselected with snr_med ≥ 5, so they should pass more often. The drop reasons will show whether the picker or
    the SNR is the cause.
- **New smoke order** (laptop, between HARPA trials, at this commit):
  `SMOKE_FC=2.0,3.0 python diag/smoke_confirm_ext_hinet_tune.py > diag/smoke_confirm_ext_hinet_tune_out.txt`.
  The cloud dry run (two fake labels, 40 windows, sensitivity path) passes.

### 19.8 Per-station loud mask and the same-date reference, both fixed before the real run (coordinator 22:57 UTC)

- **Per-station floor.** `loud_keep` now uses each station's own quiet floor: the 5th percentile of its 2-s RMS,
  median over its components. A station that is noisier everywhere is therefore not masked whole. The stage prints
  the masked share per station.
  - Control in the dry run: a station 100× noisier everywhere keeps > 90 % of its samples.
- **Third reference (c), same-date noise, always read (descriptive).** `same_date_state` builds it as Ridgecrest
  §18.1 did:
  - the pre-origin stretch [t − 30, t − 1] s of every sampled window;
  - each filter's front end, with the tune sd weights;
  - 2 s trimmed at each edge, then concatenated;
  - 10 000 origins drawn with default_rng(20261230).
  Operators, weights, controls and the S_mt of the events do not change. Output: `<out>_samedate.json`.
- **Reading criterion, written before any result:**
  - The primary (a) is the registered result and gives the zone.
  - (b) loud-masked (when > 5 %) and (c) same-date are reported beside it with their intervals.
  - If (b) and (c) agree in zone with (a), the result is presented as robust to the noise reference.
  - If either changes the zone, the result is presented as dependent on the reference. It goes to the owner with all
    three figures and is not used for P1 until he decides (rules 14, 26, 36).
- Cloud dry run: the three readings, per-station mask and same-date controls all pass. The smoke order of §19.7
  is unchanged; at this commit the smoke also runs (c).
- **What (c) masks (precision after review of 2d090ff).** No catalogue mask is applied inside the pre-origin
  stretches. The only protection is the V-3 isolation rule of the sampled events, as in Ridgecrest §18.1. A more
  distant event, or the coda of an earlier one, can be in them, the same for both methods. The stage prints the share
  of (c)'s samples in loud stretches (> 10× the station floor), so the report gives that fraction next to the (c)
  figures.

### 16.3 Hi-net sample size and power, written before any gcal-half waveform is read (2026-12-26 23:20 UTC)

- **Source.** The realism thread reported n eligible from the V-3 isolated list:
  - its literal line: "candidates 221; isolated with SNR_med >= 8.0 on >= 5 stations: 173 (gcal 80, v3 93)";
  - isolated.json sha256 67f81c8e…c57c46; windows.sha256 0fcb852c…4fe185.
- **Sample.** `hinet_sample` takes min(150, eligible), so the run reads every gcal-half event that also passes this
  card's own rule (≥ 6 JMA picks at the 7 stations and snr_med ≥ 5). The n is at most 80.
- **Smallest detectable gain.** Paired log-ratio, one-sided α 0.025 (T1 of the fixed sequence §19.4), power 0.80,
  n 80:

  | Margin sd | Smallest gain at power 0.80 | Power at +20 % | Power at +30 % |
  |:--|:--|:--|:--|
  | 0.49 (Ridgecrest 550) | +16.6 % | 0.91 | 1.00 |
  | 0.62 (Ridgecrest tune) | +21.4 % | 0.75 | 0.97 |

- **Power of "pasa" is not the power of "ventaja demostrada".** "Pasa" also needs the point estimate ≥ +20 %.
  - At a true +30 %, P(estimate ≥ +20 %) is 0.93 (sd 0.49) and 0.87 (sd 0.62).
  - At a true +20 %, it is about 0.5.
- **Missing data.** NIED answered "Fail to request some data. Skipped." 8 times; each request was retried after 30 s and succeeded (realism thread: 675 of 675 windows complete, #95 count.txt, completeness.txt sha256 72922f89…). Windows with
  missing stations are handled as in Ridgecrest §12: the usability rule drops them, they are not replaced, and the
  run prints and records the reasons (`dropped_why`). If fewer than 15 events remain, the zone is "invalid" (§16).
- **Reading.** This row stands as written. If the real n is smaller, the report gives the power at that n.

### 19.9 Hi-net: fallback procedure (owner, 2026-12-26 18:35 Bogotá; replaces the fixed sequence of 19.4; written before any gcal-half Hi-net event is read)

- **Owner's words** (project chat, 2026-12-26 23:35 UTC): "Sí, prueba 2 primero y si no pasa 4 o 5. Dos primero."
  - "4 o 5" is read as the 4.5 Hz filter already declared (§19.3). No new filter is added.
    CONFIRMED by the owner on 2026-12-27 03:26 UTC (2026-12-26 22:26 Bogotá), through his personal agent with his
    Allow: "4 o 5" meant the 4.5 Hz filter already declared, not 4 Hz or 5 Hz. It is recorded in
    supervision/revision-gcal-013af77-lag-confirm.md. The real reading stays fixed at 8ceede9.
  - Under the fixed sequence of 19.4, a T2 run after a failed T1 would not count, so 19.4 does not fit these words.
- **Procedure: fallback (Wiens 2003).** The family-wise one-sided error stays at 0.025.
  - T1, C4t at 2 Hz vs the best 1-D ray at 3 Hz: level 0.020. It rejects if its bootstrap lower 2 % bound is > 0.
  - T2, C4t at 4.5 Hz vs the same ray: level 0.025 if T1 rejected, else 0.005. It rejects if the lower 2.5 % or
    0.5 % bound is > 0.
  - Each test's zone follows §6: it passes only if it rejects and the point gain is ≥ +20 % and both controls pass and
    n ≥ 15. "Near" if one of the first two holds; "fails" otherwise; "invalid" if a control fails or n < 15.
- **Declared change.** T1 is tested at 0.020 instead of the 0.025 approved in §19.2. This is the cost of also being
  able to confirm 4.5 Hz when 2 Hz fails.
- **Power at n 80** (paired log-ratio, power 0.80; smallest gain detectable, then power at +20 % and +30 %):

  | Test (level) | sd 0.49 | sd 0.62 |
  |:--|:--|:--|
  | T1 (0.020) | +17.2 %; 0.90 / 1.00 | +22.2 %; 0.72 / 0.96 |
  | T2 after a T1 pass (0.025) | +16.6 %; 0.91 / 1.00 | +21.4 %; 0.75 / 0.97 |
  | T2 after a T1 fail (0.005) | +20.6 %; 0.77 / 0.99 | +26.7 %; 0.52 / 0.89 |

  These are powers of "ventaja demostrada" (the bound > 0). "Pasa" also needs an estimate ≥ +20 %; see §16.3.
- **What a T2-only pass would mean.** The owner chose 2 Hz for P1 (§19.2). If only 4.5 Hz passes, the P1 filter goes
  back to the owner with these figures. At 4.5 Hz the S lag is not fixed: it is station-dependent and was not
  confirmed (p1_cal_card §15).
- **Code.**
  - `_boot` now also stores the lower bounds at 0.005, 0.02 and 0.025. This is an addition: no field changes.
  - `diag/hinet_fallback.py` applies the rule to the two registered outputs. Its self-test has positive and negative
    cases, including the cost of the split and the invalid zone, and it passes.
- **Laptop orders, unchanged** apart from the reading: the 2 Hz and 4.5 Hz runs of §19.2-19.3, then
  `python diag/hinet_fallback.py confirm_ext_hinet.json confirm_ext_hinet_45.json`.

### 19.10 Smoke attempt 4 stop (195395e): cause found, fixed, reproduced in the cloud

- **What was read.** Only the fake tune windows. The smoke builds isolated.json, win/*.npz and windows.sha256 in a
  fresh temporary folder from the Hi-net **tune** arrays (`SetReader(HN_SET, "tune")`, `work=tempfile.mkdtemp()`).
  `C:/Users/juanj/ttmt/v3_hinet` is never opened. The 24 "gcal-half" events are fake ids (`jma:smoke…`) that pass the
  split rule. No real gcal-half Hi-net window has been read.
- **Cause (reproduced).**
  - The tune set has close pairs (by design). Two fake events 0.3 s apart round to the same window name, so the
    second file overwrote the first.
  - The first event then read a window whose start time was 0.3 s off, and the start-time check stopped the run, as
    it should.
  - The 400 s offset per label also let labels share clock times.
  - The cloud dry run had events 5 s apart, so it never met this case. With 0.3 s pairs it reproduces the stop
    exactly.
- **Fix (smoke only).**
  - Each fake event gets its own clock time, 400 s apart, and keeps the fractional second of its tune time. The
    waveform is still cut at its tune time.
  - The fake files carry the stations in HN_STATIONS order, as the fetch tool does.
  - The start-time check is unchanged.
- **New guard in the stage, which also protects the real run.** A window name listed twice in windows.sha256 stops
  the run. Dry-run negative: a duplicated line stops it.
- **Cloud dry run with 0.3 s pairs:** 40 windows read through all three readings, and every control passes.

### 19.11 Smoke attempt 5 (7201281) read, and what it says about the real run (written before any real window is read)

- **Smoke result.**
  - Exit 0. Only fake tune windows were read; `v3_hinet` was not opened.
  - Both controls pass: +633.9 % and −76.7 %.
  - Unit check on 96 files: median 1.04, range [0.854, 5.83], inside [0.1, 10].
  - 3 of 24 events usable (+85.2 %, n 3, descriptive only).
- **Why 21 of 24 were dropped (hypothesis, with the evidence for it).**
  - Every drop is below the §12 bar on snr_med (18 of 21 have snr_med < 5) and/or on picks (< 6).
  - The fake events are Hi-net tune targets. That set is built across low SNR (SNR_lab 3-60) and includes close
    pairs. Some drops have a high snr_med and only 1-4 picks (29.2 with 1 pick, 17.3 with 4), which fits a partner
    event confusing the picker.
  - The 80 real gcal-half events were selected by the V-3 rule "SNR_med ≥ 8 on ≥ 5 stations" and are isolated
    (±30 s), so the expected drop rate is lower.
  - That this smoke figure says little about the real n is a hypothesis. It is not measured, and it is not measured
    before the run, because counting usable events reads the real windows.
- **What stands if the real usable n is low (fixed now, rules 14 and 15).**
  - The §12 rule is not changed.
  - If n < 15, the zone is "invalid" and it is reported as such, with the reasons per event (`dropped_why`).
  - If 15 ≤ n < 80, the report gives the power at that n with the §16.3 formula.
- **The 5.83 ratio.** It is inside the limits; the stage did not print which file gave it. From this commit the stage
  prints the files with the lowest and highest ratio (print only; no computation changes; dry run passes). The tune
  noise is not stationary (§19.6). A fake window cut where the tune record holds another event or its coda is the
  likely source (hypothesis).
- **Estimate of the usable n without reading new windows (review suggestion, 2026-12-27 03:17 UTC).**
  - SNR: V-3 measured SNR_med with the same `card_snr`, at the JMA catalogue onsets, and kept only events with ≥ 8
    on ≥ 5 stations. The §12 bar is 5, at the automatic onsets. So the SNR part should drop few of the 80 events
    (hypothesis: the onsets differ).
  - Picks: the ≥ 6 automatic picks cannot be counted without the waveforms. The catalogue part (≥ 6 JMA picks, and
    snr_med ≥ 5 from isolated.json) is what `hinet_sample` applies first, and the run's first line prints it
    ("sample: k of N eligible") before any statistic.
  - So the only unknown is the automatic-pick count. If n < 15, the zone is "invalid", as fixed above.

### 19.12 Hi-net real reading (da22cd4, run once on the laptop at 8ceede9): read with the registered rule

**Run.** Sample 80 of 80 eligible gcal-half events. 66 usable; 14 dropped by the §12 rule, all of them on snr_med
(3.5-4.6 at the automatic onsets; picks 8-11). The §19.11 hypothesis that "the SNR part drops few" was wrong for
these 14: V-3 measured ≥ 8 at the JMA onsets with the same `card_snr`. A measured fact; its cause is not studied.
n 66 ≥ 15.

**Registered statistics (primary, noise reference (a)), fallback §19.9:**

| Test | Gain [95 % CI] | Improved | Lower bound at its level | Controls + / − | Zone |
|:--|:--|:--|:--|:--|:--|
| T1, C4t 2 Hz vs best 1-D ray 3 Hz (level 0.020) | +15.6 % [+1.8, +42.2] | 55 % | +1.4 % > 0 → rejects | +934 % / −76 % pass | **near** (gain < +20 %) |
| T2, C4t 4.5 Hz vs best 1-D ray 3 Hz (level 0.025, because T1 rejected) | +37.5 % [+21.5, +69.7] | 77 % | +21.5 % > 0 → rejects | +1032 % / −74 % pass | **passes** |

- The gains in `hinet_fallback_out.txt` (0.1556 and 0.3747) are exactly these primary figures.
- The +13.5 % and +30.7 % quoted in the laptop summary are the **same-date reference (c), descriptive**. The decision
  uses the primary (a), as registered in §19.8.

**Joint verdict, section 6 (pass needs both sets).** Each set is read at its declared pairing (§17.4, §19.2-19.9).
- **C4t at 4.5 Hz: passes in both sets.**
  - Ridgecrest: +73.3 % [+56.1, +91.1] vs the ray at 4 Hz, n 550.
  - Hi-net: +37.5 % [+21.5, +69.7] vs the ray at 3 Hz, n 66.
- **C4t at 2 Hz: near.**
  - Ridgecrest: +68.3 % [+57.4, +90.7], the declared 2 Hz row.
  - Hi-net: +15.6 %, CI above 0 but below the +20 % goal.

**Noise-reference sensitivities (§19.6, §19.8, criterion written before reading).**

| Reading | 2 Hz | 4.5 Hz |
|:--|:--|:--|
| (a) registered | +15.6 % [+1.8, +42.2], near | +37.5 % [+21.5, +69.7], passes |
| (b) loud stretches masked (41 % loud > 5 %, so run) | −4.2 % [−20.6, +9.8]: T1 does not reject → **fails** | +24.3 % [+2.1, +47.0]; T2 then at 0.005, lower −4.8 % → **near** |
| (c) same date (15 % of its samples loud) | +13.5 % [+2.1, +36.6]; lower 2 % bound +1.2 % → near (same) | +30.7 % [+15.6, +58.3] → passes (same) |

- (c) agrees with (a). (b) changes the zone for both filters.
- So, under the §19.8 rule: **the Hi-net result depends on the noise reference.** It goes to the owner with all three
  figures. It is not used for P1 until he decides.
- Why masking the loud stretches removes most of the 2 Hz gain is not known. One hypothesis: unmasked loud tune
  stretches raise the ray's q0.999 more than the candidate's. A diagnosis on the stored rows can test it, in the
  cloud and descriptive only.

**Other checks.**
- Unit check: 80 files, median 1.34, range [0.396, 4.32], inside [0.1, 10].
  - Lowest file: jma:2012091602294928.
  - Highest file: jma:2012090506184397.
- Top-station share (median): ray 0.34; candidate 0.50 at 2 Hz and 0.49 at 4.5 Hz.
  - No leave-one-station-out test was registered. If one is run, it is exploratory.
  - The same pattern was seen in Ridgecrest (0.29 → 0.50).

**For P1 (owner's earlier choice: 2 Hz).** Possible paths, rule 44:
1. Keep 2 Hz as the primary. The Ridgecrest calibration file V4x and its lags are confirmed. The operator evidence is
   "near" in Hi-net and depends on the noise reference.
2. Move to 4.5 Hz. It passes the registered rule in both sets, but three things are missing:
   - the S reading lag at 4.5 Hz, which is station-dependent and not fixed (p1_cal_card §15);
   - a calibration file fitted at 4.5 Hz and confirmed on new events (V4x is a 2 Hz file);
   - the Hi-net lag at 4.5 Hz.
3. Run both as P1 cells: 2 Hz primary as approved, 4.5 Hz descriptive (amendment 2, part C). This adds no delay.

### 19.13 Why the loud-stretch mask (b) changes the zone: descriptive diagnosis on the stored rows (cloud, no new data, verdict unchanged)

Script `diag/hinet_loudmask_diag.py`, output `diag/hinet_loudmask_diag_out.txt`.

- **Is the mask applied as written (rule 39)?** Measured facts:
  - (a), (b) and (c) have the same 66 usable events, with the same ids, so the usable n does not change.
  - The mask touches only the noise reference: the event windows are not changed.
  - One keep mask, from the 2 Hz pre-filtered noise, is applied to every operator and filter. Ray and candidate are
    treated the same.
  - Share masked per station: ATKH 0.55, INWH 0.46, NAZH 0.41, ONIH 0.48, THTH 0.49, TSTH 0.31, YNZH 0.43. No
    station is masked whole.
- **What the mask does to the margins (measured).**
  - The masked reference is much quieter. Median margins rise about 3-4×: 2 Hz candidate ×3.08, ray ×3.79, ray_d ×3.83.
  - The ray gains more than the candidate. So in (a) the loud stretches raised the ray's noise quantile more than the
    candidate's. The candidate's advantage in (a) partly comes from that.
  - Reference (c), same date (real pre-origin noise of these days, 15 % loud), moves both much less (×1.26 vs ×1.30)
    and keeps the zones of (a).
- **What "loud" means here.**
  - 41 % of the tune noise is above 10× the 5th-percentile floor. That is regimes of the non-stationary tune block
    (§19.6), not rare outliers.
  - So (b) measures the margin against the quietest tune noise. That is a different question from "against typical
    noise", and neither (a) nor (b) is the operating noise of a real detector.
  - That (c) is the closest to operating noise is a hypothesis.
- **Detection-like share (margin ≥ 1, descriptive; it changes with the reference).**

  | Reading | 2 Hz candidate | 4.5 Hz candidate | Ray |
  |:--|:--|:--|:--|
  | (a) | 0.02 | 0.03 | 0.00 |
  | (b) | 0.89 | 0.95 | 0.76 |
  | (c) | 0.05 | 0.06 | 0.14 |

  The sign of the difference changes between references. That is a further reason not to read any of these as a
  detection gain.
- **The top station.** The candidate's top-station share is 0.50 (ray 0.34). The stored rows have one margin per
  event, so a leave-one-station-out reading needs the laptop. It would be exploratory, because it was not registered.
- **Verdict.** Unchanged (§19.12): it depends on the noise reference and goes to the owner.

### 19.14 What the Hi-net "pass" is and is not; the drop-one-station reading, declared before it runs

**First, next to every "pasa" (review of 25c8d7c).**
- With the registered reference (a), almost no Hi-net event clears the noise threshold: candidate 0.02-0.03 of
  events, ray 0.00.
- With the same-date reference (c), the ray clears it in more events than the candidate: 0.14 vs 0.05-0.06.
- The +37.5 % is a ratio of median margins, not a detection gain.

**What this means for P1 (hypotheses, each with the test that would close it).**
- H1, the threshold. With either signal model, arm D would see almost no isolated Hi-net event of this size at the
  q0.999 of this noise. P1 uses arm D's own score and threshold, not this margin.
  - Test: the P1 tuning records already define arm D's operating point. Their positive control (3/3 hits) is
    synthetic, so the test is arm D's hit rate on these 66 real events. That reading needs its own card.
- H2, the noise reference. The tune noise block is louder than typical operating noise: 41 % of it is above 10× the
  floor.
  - Test: margins against the same-date noise are 1.2-1.3× those of (a) and still < 1. So the noise explains part,
    not all.
- H3, the signal model. Both models fit Hi-net poorly. FE-FIX already measured an uncapped Hi-net margin of about
  0.002 at the true position.
  - Test: the f_g fit measure on these 66 events (RAY1D/FE-FIX tools), with no new data.
- None of these changes the registered verdict. They decide whether P1 can say anything in Hi-net with arm D.

**Diagnosis 1, the noise reference (§19.13).** It was run before its reading was written. It stays descriptive, and
it is reported as such (rule 14).

**Diagnosis 2, drop one station (EXPLORATORY: not registered; laptop, Hi-net windows; declared now, before it
runs).**
- What runs: the registered statistic, reference (a) only, with one station's rows zeroed in every operator
  (candidate and ray alike). Each of the 7 stations, at 2 Hz and 4.5 Hz, vs the best 1-D ray at 3 Hz. Same 80-event
  sample, the same usable rule and seed. Script `diag/hinet_drop_one.py`.
- Code:
  - `run._drop` / `DROP_STATION` (default None: the code path is unchanged) and `primary_only`.
  - Controls in `diag/drop_one_selftest.py`: dropping the only signal station cuts the margin (0.70 → 0.38), and
    dropping a station with no signal changes it < 10 % (0.70 → 0.72). The first threshold (0.5×) did not allow for
    the CAP6 cap, which bounds a single station; it was set at 0.75× before any real data.
  - The cloud dry run of the driver passes.
- **Reading, written now:**
  - If, for every dropped station, the 4.5 Hz gain stays ≥ +20 % and its 95 % lower bound > 0, the gain does not
    rest on one station.
  - If dropping one station takes it below +20 % or the bound to ≤ 0, the gain depends on that station. That station
    is named, and its metadata and data are checked (rule 35) before anything else.
  - The same reading applies to 2 Hz against its own figure (+15.6 %).
  - None of this changes the registered verdict.
- Laptop order: 14 runs of reference (a) only, about 1-2 min each, between HARPA trials:
  `python diag/hinet_drop_one.py C:/Users/juanj/ttmt/v3_hinet > diag/hinet_drop_one_out.txt 2>&1`.

### 19.15 Drop-one-station reading (830e1f0, exploratory), read with the criterion of §19.14

- **Metric.** Each line marked "PRIMARY" in `diag/hinet_drop_one_out.txt` is the registered statistic with
  reference (a) only. The run used `primary_only=True`, so neither (b) nor (c) was computed. Same 66 usable events,
  and the controls pass in all 14 rows.
- **Figures** (gain [95 % CI], C4t vs the best 1-D ray at 3 Hz; the registered figure is in the first row):

  | Station dropped | 2 Hz | 4.5 Hz |
  |:--|:--|:--|
  | none (registered) | +15.6 % [+1.8, +42.2] | +37.5 % [+21.5, +69.7] |
  | ATKH | +3.5 % [−10.4, +23.1] | +22.5 % [+5.9, +43.9] |
  | INWH | +28.7 % [+7.9, +54.2] | +45.6 % [+19.5, +74.3] |
  | NAZH | +43.6 % [+26.2, +66.3] | +76.1 % [+56.3, +109.4] |
  | ONIH | +9.5 % [−7.7, +25.5] | +32.0 % [+11.8, +51.4] |
  | THTH | +21.0 % [+2.6, +41.5] | +43.5 % [+21.5, +67.6] |
  | TSTH | +12.9 % [+2.2, +30.9] | +36.1 % [+22.1, +59.3] |
  | YNZH | +7.9 % [−10.4, +34.1] | +27.1 % [+9.9, +59.0] |

- **Reading, with the criterion written before.**
  - **4.5 Hz: the gain does not rest on one station.** With any station dropped it stays ≥ +20 % (lowest +22.5 %,
    without ATKH) and its lower bound stays > 0.
  - **2 Hz: the gain depends on single stations.** Dropping ATKH, ONIH or YNZH takes the lower bound to ≤ 0, and
    dropping ATKH takes the gain to +3.5 %.
  - Under the criterion, the named stations get a metadata and data check (rule 35). ATKH is the largest effect.
- **NAZH (dropping it raises both filters a lot).**
  - Measured: NAZH is the quietest station in the Hi-net tune noise, with std about 640-840 nm/s against 850-16 600
    at the others (`diag/hinet_unit_probe_out.txt`). It therefore gets the largest whitening weight in both methods.
  - Hypothesis: through that weight, NAZH favours the ray, perhaps through a mismatch of the candidate's gain or
    delay at NAZH from its Hi-net tune calibration.
  - Test that would close it: print the candidate's NAZH gain, delay and per-station contribution next to the ray's,
    on the laptop and without new events.
  - NAZH is not removed (no registered reason).
- **ATKH**, whose drop hurts the candidate most, is the noisiest tune station (std 9 700-16 600 nm/s). That the
  candidate's per-station gains up-weight it where the ray cannot is a hypothesis, closed by the same per-station
  print.
- None of this changes the registered verdict.
- **Precision (review of 1d5d96e).** The "top-station share" line in the drop-one output is computed without
  dropping the station (`run.py` line 794: `GC.top_station_share(basis(Gr|Gv))` uses the operator before `_drop`).
  Those 14 share lines are therefore the same as the registered ones and say nothing about the dropped station.
- **Check of ATKH, ONIH and YNZH (rule 35, as declared).**
  - From the cloud, measured:
    - They are the three noisiest tune stations after the ATKH outlier: tune noise std ATKH 9 700-16 600, YNZH
      4 600-5 600, ONIH 850-1 420 nm/s (`diag/hinet_unit_probe_out.txt`).
    - None of them is masked whole (loud share 0.55 / 0.48 / 0.43).
    - They are in the unit check range of all 80 files.
  - Their metadata (SAC headers: coordinates, orientation, LSB/sensitivity) can be checked only on the laptop. That
    check is a read-only print with no new events, and it is pending.

### 19.16 Owner decision on the filter for P1 (2027-01-01 22:23 UTC, card)

- Card "¿Con qué filtro entra el modelo de señal nuevo en el piloto P1?" (decision
  `cmsg_01EKwH6WHaTfTUVR3YLubAhAYUUs1k52FRM1Kps5buEqMg`, GCAL thread). The owner chose option A, **"Las dos celdas;
  preparar 4.5 Hz"**.
- C4t enters P1 at **2 Hz as the primary cell**. **4.5 Hz** is a **descriptive** cell, and the 4.5 Hz path is
  prepared in parallel.
- The 4.5 Hz cell runs only once its reading lag is confirmed: today the file carries `lag_confirmed: false` and
  arm D refuses it.
- The calibration file, the arm D wiring and the record of this decision are on branch `p1/operador-senal`
  (`p1_cal_card.md` §17.19, commit 957d4dc).
