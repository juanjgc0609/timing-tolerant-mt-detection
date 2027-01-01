# V6-GEN-CONFIRM: resultado

## Ridgecrest 2019-09-05..09-18 (corrida única, 2026-12-27 04:00-04:41 UTC; semilla 20261233)
Salida en `out/report_ridgecrest.txt` (bootstrap completo, 10 000 réplicas), recuento en `out/count_ridgecrest.txt`,
sha256 de los picks en `out/sha256_ridgecrest.txt`. Copias en /mnt/project-files/v3-realismo/v6/.

**Zona: Pasa** (regla registrada y aclarada en card.md). 795 objetivos con donante, 310 sin donante (28.1 %).
- **Controles:**
  - positivo y negativo pasan;
  - modelo 1-D: mediana P 0.148 s, y el 0.1 % de los bloques S fuera de la semiventana;
  - sesgo de la referencia 1-D: diferencias de −0.010 en P y −0.010 en S, las dos ≤ 0.03 (con la limitación descrita
    en card.md).
- **Medida 1, todas las estaciones** (17 224 bloques): todas las celdas dentro. La peor es S ≤ 5, con +0.038
  [+0.002, +0.076], 0.38 × la tolerancia. En S ≤ 5 el generador queda por encima de lo real (el IC excluye el 0),
  pero dentro de la tolerancia. P ≤ 5 da +0.001 [−0.025, +0.027], con n 2267.
- **Medida 2, razón de sd en los bloques comunes de analista** (7673): todas dentro. La peor es S ≤ 5, con 0.69
  [0.51, 0.96], 0.73 × la tolerancia. **P ≤ 5: n 164, razón 1.43 [0.84, 2.08]**, dentro por la estimación puntual,
  aunque el IC llega más allá de 2.0. En la prueba del arnés había dado 2.07 con n 76.
- **Medida 3, f_an_w:** −0.042 [−0.100, +0.013], 0.42 × la tolerancia.
- **Descriptivo:** la tasa de pick en los bloques comunes de analista sigue mostrando la brecha por selección (P ≤ 5
  −0.091, S ≤ 5 −0.145). La razón de sd con todas las estaciones da 1.33 × la tolerancia en su peor celda, pero con
  referencia 1-D es en buena parte el residuo de picks de ruido, así que no entra en la zona.
- **Cobertura:** el 28.1 % de los eventos queda sin donante. Supera el 25 % de la etiqueta "cobertura parcial" de V4,
  así que se informa como **Pasa con cobertura parcial**, por coherencia con V4 (regla 19). **Esta etiqueta no estaba
  registrada en la ficha de V6: se añadió después de la corrida.** No cambia la zona, que es Pasa según la regla
  registrada. Las variantes de
  cobertura (V5) siguen abiertas para eso.
- **Lo que prueba:** en Ridgecrest, con la SNR de registro y todas las estaciones, el generador reproduce la tasa de
  pick, la dispersión de tiempos y la fracción de energía de datos reales nuevos en todas las franjas, incluida ≤ 5.
  Vale para eventos aislados con donante y PhaseNet.
- **Lo que falta:** Hi-net, la segunda región que pide la regla 35. Se detuvo antes de leer ningún pick por una ruta
  fija (corregida en b42fc7c) y queda pendiente con la orden nueva.

## Hi-net, v3 half (corrida única, 2026-12-27 07:58-07:59 UTC, commit a4690484): **no válido** (control positivo falla)
- **Informe literal** (sin las medidas, que están selladas): 72 objetivos con donante y 21 sin donante. Control
  positivo FALLA y control negativo pasa. Modelo 1-D: mediana P 0.133 s, S fuera de la semiventana 0.000. Sesgo de la
  referencia 1-D: P +0.045 (n 17/44) y S +0.019 (n 39/52). La diferencia en P pasa del límite de 0.03, así que este
  control también falla.
- **sha256:**
  - v6_picks_hinet.json 35b1933fbd82d921c2568fc1db0538b2d080af114a1bf68373f30c109f386395
  - v6_snr_hinet.json 1c0f43bc840fde0895ed662c4d9f0f1d6cd6d34d76242a06992d3ecdb45c3c63
  - v6_picks_hinet_refmodel.json e65ed7435e16c82f42fb83015dfc8bde5b5621028efb3a44c28c843edb6bcdf4
  - v6_snr_hinet_refmodel.json 881eac90243489ac68093bc9b88807c981689b345723422f07779e9407d2bd67
  - v6_report_hinet_sealed.txt 31dca7cd5b6c950eeea74c669257ff1f1aefd6943f1af371f843a774a7c7bb1e
- **Incidencia de proceso:** al comprobar los archivos, el portátil abrió una vez el informe sellado. No lo copió ni
  pasó su contenido. Nadie en este hilo lo ha leído. Regla: un archivo sellado se comprueba solo por sha256 y tamaño.

### Diagnóstico del control positivo sin abrir el sellado (regla 39)
`pos_control_n.py` (`out/pos_control_n.txt`) aplica el control positivo registrado a sub-muestras de la corrida de
Ridgecrest, donde el control pasa con 795 eventos y la implementación funciona. Hace 1000 extracciones sin reemplazo
por cada n:

| n eventos | falla el control | por tasa | por razón de sd | por f_an_w |
|--:|--:|--:|--:|--:|
| 46 (mismos bloques que 72 eventos a 7 estaciones) | 0.76 | 0.33 | 0.65 | 0.19 |
| **72 (Hi-net)** | **0.87** | 0.54 | 0.70 | 0.12 |
| 150 | 0.84 | 0.61 | 0.61 | 0.05 |
| 300 | 0.66 | 0.34 | 0.50 | 0.01 |

- **Hecho medido:** con el n de Hi-net, el control positivo registrado falla en torno al 76-87 % de las veces aunque
  la implementación funcione. Sus tolerancias (|Δtasa| ≤ 0.02, razón de sd en [0.9, 1.1] por celda y |Δf| ≤ 0.02)
  están pensadas para cientos o miles de eventos. Además, al crecer n se juzgan más celdas (≥ 10 bloques), así que
  la tasa de fallo no baja de forma monótona.
- **Sin decidir:** que en Hi-net falle solo por el n es la explicación más probable, pero sigue siendo una hipótesis.
  Un fallo de implementación propio de Hi-net no está descartado. El sesgo de la referencia 1-D en P (+0.045, con n
  17 y 44) tampoco: con ese n es compatible con el azar, pero no lo demuestra.

### Caminos para Hi-net (regla 44; para el dueño, sin abrir el sellado)
1. **Leer solo el control positivo** (`pos_control_only.py`, revisado antes). Carga solo los brazos real y pos, nunca
   inj ni neg. Compara tres resúmenes del control con el percentil 99 de 1000 sub-muestras de Ridgecrest de n = 72
   (`out/pos_control_ref_n72.json`: |Δtasa| máx 0.100, |log razón| máx 0.99, |Δf| 0.043). La regla de veredicto está
   escrita en el guion antes de leer. Si sale "compatible con el azar con este n", el fallo se explica por el n; si
   no, toca auditar la implementación de Hi-net.
   - Coste: un minuto en el portátil, sin datos nuevos.
   - No cambia la zona, que sigue siendo "no válido" según la regla registrada.
   - Límite: el percentil 99 de la razón de sd es muy ancho. Es una prueba débil contra fallos pequeños.
   - Probado con los datos de Ridgecrest como sustituto: da "compatible".
2. **Más eventos de Hi-net** (ampliación ya declarada hasta el 10-01). Duplicaría el n hasta unos 150, pero con 150
   eventos el control registrado aún falla el 84 % de las veces por azar.
   - Coste: otra descarga en el portátil, unas 6 h, con permiso del dueño para la cuenta NIED.
   - Por sí solo no resuelve nada.
3. **Control positivo dependiente de n, como cambio de criterio declarado** (regla 14). Tolerancias del control
   fijadas desde la distribución de sub-muestras de Ridgecrest con el mismo n, con el percentil 99 como en el camino 1.
   Con él, la corrida de Hi-net ya hecha se podría abrir.
   - Coste: ninguna corrida nueva.
   - Lo decide el dueño, y la revisión tiene que comprobar que no afloja la validez: el control sigue exigiendo que
     pos y real coincidan tanto como lo hacen en Ridgecrest con el mismo n.
4. **Dejar Hi-net como no válido** y apoyar el realismo solo en Ridgecrest. La regla 35 (más de una región) queda sin
   cumplir para el generador, y se registra como riesgo.

**Recomendación:** el camino 1 ahora, porque es barato y no lee las medidas. Si da "compatible", el camino 3 como
cambio de criterio que decide el dueño. El camino 2 solo si el dueño quiere más precisión en ≤ 5, donde con n 59 ya
era baja.

### Arreglos de la revisión de 2680a83 (2027-01-01; Hi-net sigue sin leer)
- **La referencia iguala los bloques por celda.** En cada celda que se juzga, la referencia toma eventos de Ridgecrest
  en orden aleatorio y suma sus bloques de esa celda hasta llegar al mismo n que Hi-net. Así se conserva la
  agrupación por evento. |Δf_an_w| se compara con el mismo número de eventos. Cada estadístico se compara con su
  cuantil 1 − 0.01/k (Bonferroni, error de familia ≈ 1 %). La referencia está en `out/pos_ref_ridgecrest.json`: solo
  los brazos real y pos de Ridgecrest, que son datos ya usados.
- **Control de la regla (regla 40).** Sobre el propio brazo pos del objetivo se inyectan dos defectos: quitar el 30 %
  de los picks pos y sumar N(0, 0.10 s) a los residuos pos. Cada uno tiene que salir ABOVE; si no, el veredicto queda
  nulo. En el sustituto de Ridgecrest (`out/pos_control_ref.txt`, 100 sub-muestras del tamaño de Hi-net: 72 eventos,
  unos 14 bloques por evento):
  - sin defecto, compatible el 99 % de las veces;
  - los dos defectos, detectados el 100 % de las veces.
- **Control del sesgo de la referencia 1-D.** Con los recuentos de Hi-net (P: 17 reales y 44 inyectados; S: 39 y 52),
  el control falla por azar con probabilidad 0.199 en P y 0.065 en S, medido en la corrida `--ref model` de Ridgecrest.
  Esa es la probabilidad de que el control falle, no el p-valor de lo observado. El p-valor, medido con los mismos
  recuentos sobre datos ya usados (`out/bias_pvalue.txt`, 20 000 extracciones), es P(|Δ| ≥ 0.045) = 0.166 en P, y
  P(|Δ| ≥ 0.019) = 0.451 en S. Que el sesgo de Hi-net sea azar es compatible con esas cifras, pero sigue siendo una
  hipótesis: la referencia es Ridgecrest, no Hi-net. Si el dueño elige el camino 3, el control dependiente de n tiene que cubrir
  también este control, con la misma construcción: cuantil de la distribución de Ridgecrest con los mismos recuentos.

## Lectura del control positivo de Hi-net (pos_control_only.py en d2f93704, portátil, 2027-01-01)
Salida: `out/pos_control_only_hinet.txt`, el archivo original del portátil (sha256 d35ef01c…ddc0eebd, commit b1382b7).
- Las dos pruebas de la regla (quitar el 30 % de los picks y añadir N(0, 0.10 s)) salen ABOVE, así que la lectura es
  válida según la regla escrita.
- Las 6 celdas y f_an_w quedan dentro del cuantil de la referencia de Ridgecrest igualada por bloques. La mayor es
  P ≤5, con n 18: |d_rate| 0.056 frente a 0.111. Veredicto: **compatible con el azar con este tamaño** (hecho medido
  contra la referencia de Ridgecrest).
- Alcance: en 4 de las 6 celdas de d_rate (P 5-15, P >15, S 5-15 y S >15) el cuantil de referencia es ~0 y lo observado
  es 0, así que "dentro" no aporta información. Lo que informa son P ≤5, S ≤5, los cocientes de sd y f_an_w.
- Qué sostiene: el fallo del control positivo en la corrida única de Hi-net es coherente con un n pequeño, no con un fallo
  de implementación en Hi-net. Que la causa sea solo el n sigue siendo una hipótesis, porque la referencia es otra red.
- Qué NO cambia: con la regla registrada (control fijo), la corrida de Hi-net sigue **no válida** y sus medidas siguen
  selladas. El control de sesgo 1-D en P también falló (+0.045; p-valor 0.166 con estos recuentos, `out/bias_pvalue.txt`).
  Validarla exige un cambio de criterio (camino 3: controles que dependan de n, incluido el de sesgo), y eso lo decide el
  dueño antes de abrir lo sellado.
