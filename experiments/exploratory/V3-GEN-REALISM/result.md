# V-3 Ridgecrest: resultado (25 de diciembre de 2026)

Corrida única según `card.md` (semilla de inyección 20261225, remuestreo 10 000 con semilla 20261128). Salidas:
`out/report_ridgecrest.txt` (`run.py report`), `out/audit_ridgecrest.txt` (`audit.py`, diagnóstico posterior),
`out/picks_ridgecrest.json.gz` (filas por evento, estación, fase y brazo). Se repitió la corrida entera con campos de
diagnóstico añadidos: las filas registradas salen idénticas bit a bit y el informe es el mismo.

## Datos usados

1,752 de los 2,491 aislados de D-3; 20,905 bloques (evento, estación, fase con pick de analista). Los 739 restantes
(días 07-25 a 07-30, los más activos) se quedaron sin tramo de ruido tranquilo de 150 s sin usar con las 11 estaciones
completas: el guion no reutiliza tramos, una regla que no estaba en la ficha. Se declara como desviación 1 en
`card.md`, con la regla para cubrir esos días en la repetición (ruido del día vecino).

## Lectura según la ficha (registrada)

| | Resultado |
|:--|:--|
| Control negativo (error de tiempos 0.3 s) | **Pasa**: cociente de P 5.9 / 10.9 / 21.2, fuera de [0.5, 2] |
| Control positivo (misma EGF sobre su propio fondo) | **Falla**: tasas idénticas (|Δ| ≤ 0.003) y f_an_w igual (+0.001), pero el cociente de desviaciones de P sale 1.28 (5-15) y 0.89 (> 15), fuera de [0.9, 1.1] |
| Medida 1, tasa de picks | Fuera: P ≤ 5 −0.273 [−0.320, −0.227] (n 399), P 5-15 −0.132 [−0.147, −0.118] (n 2,174), S ≤ 5 −0.173 [−0.201, −0.144] (n 655); dentro S 5-15 (−0.039), P > 15 (−0.020), S > 15 (−0.010) |
| Medida 2, cociente de desviaciones | Dentro: 1.00 a 1.31 |
| Medida 3, f_an_w | Dentro: 0.216 real, 0.219 inyectado, +0.003 [−0.008, +0.014] |

Por la regla de la ficha, con el control positivo fallado "el arnés tiene un error y no se lee nada más". **V-3 de
Ridgecrest no tiene veredicto válido tal como se registró.**

**Qué decide la zona.** El fallo del control positivo está solo en la desviación de residuos (medida 2). Para la
medida 1 (tasa de picks) el mismo control positivo pasa (|Δ tasa| ≤ 0.003 en todas las celdas) y el negativo baja la
tasa como se espera, y la tasa no depende de cómo se interpola el pico. Así que la medida 1 es fiable tal como se
registró, y con ella sola Ridgecrest cae en **Falla**: tres celdas fuera, dos por más de 1.5 veces la tolerancia
(2.73 y 1.73). El cambio a pico sub-muestra solo afecta a la medida 2 y **no cambia la zona**. Las cifras de las
medidas 2 y 3 de la tabla son **descriptivas; el control positivo de la medida 2 falló**.

## Auditoría (regla 39; diagnóstico posterior, no cambia lo anterior)

1. **Por qué falla el control positivo.** Los residuos de P son de 1 a 4 muestras (0.012 a 0.038 s) y el pick se lee en
   la rejilla de 0.01 s de PhaseNet; con el desplazamiento sub-muestra la desviación robusta salta de cuantización. Con
   el pico sub-muestra (parábola por el máximo y sus vecinos) el control positivo da 1.00 a 1.06 en todas las celdas
   (pasa) y el negativo sigue fuera (3.2 a 25.9). [hecho medido] Es un límite de resolución del instrumento, no un
   error del generador.
2. **Medida 2 con pico sub-muestra**: inyectado / real 1.01 a 1.17. Los tiempos inyectados no muestran defecto.
   [hecho medido]
3. **Por qué cae la tasa de picks.** La SNR propia del registro inyectado es 0.69 veces la del real (mediana; q25
   0.50, q75 0.85; n 12,607): la EGF lleva su propio ruido y el generador le suma otro ruido real encima, y la SNR de
   ficha del generador solo cuenta el ruido nuevo. Agrupando por la SNR propia de cada brazo, la diferencia baja a
   −0.046 (P 5-15), −0.002 (P > 15), −0.023 (S 5-15), y queda −0.162 en P ≤ 5. [hecho medido: la reducción de SNR;
   hipótesis: que explique toda la caída, falta la prueba con la SNR corregida]

## Qué implica

- A escala 1 (el peor caso) el generador fabrica eventos más ruidosos de lo que dice su etiqueta de SNR: en la franja
  baja, PhaseNet los ve peor que a los reales. En el atlas la EGF se escala hacia abajo cuando la SNR pedida es menor
  que la grabada, y con ella su ruido propio, así que el efecto depende de la escala de cada objetivo [hipótesis:
  medir con las escalas de los manifiestos].
- Lo que no falla: tiempos inyectados (medida 2) y lectura del modelo (medida 3).
- Hi-net no se ha corrido (portátil). El veredicto de red exige las dos.

## Decisión del dueño (regla 14)

El cambio del pick a sub-muestra se hace después de ver datos y necesita visto bueno; solo afecta a la medida 2. La
zona ya la fija la medida 1: Ridgecrest queda en "Falla". La ficha dice: las
cifras de M6 y del generador se etiquetan "solo simulación", se corrige el generador y se repite una vez con semilla
nueva. Propuesta de corrección [hipótesis hasta repetir]: la SNR de ficha cuenta también el ruido propio de la EGF
escalada (o el generador limita la escala para que el ruido propio quede por debajo de una fracción fija del nuevo).

## Qué depende de la SNR etiquetada del generador (regla 19; solo lectura, nada corregido todavía)

**El defecto.** En los conjuntos EGF (`ss_ridgecrest_2019_egf_v1`, `ss_hinet_2012_egf_v1`) la EGF lleva su propio
ruido y el generador le suma ruido real nuevo. La SNR de ficha (y SNR_med) solo cuenta el ruido nuevo. A escala 1 el
registro inyectado tiene 0.69 de la SNR propia del real (Ridgecrest, medido). La escala de las EGF es ≤ 1 con
mediana ~0.99 (`inject._target_mag`), así que **casi todos los objetivos EGF están en el peor caso**. Los conjuntos
fk (`*_fk_v1`) y las simulaciones con señal analítica no tienen ruido propio en la fuente: el defecto no los toca.
Hi-net sin medir: el factor puede ser otro.

**Qué no cambia (medido aquí).** Los tiempos inyectados (medida 2) y la lectura del modelo (f_an_w, medida 3) se
parecen a los reales. Las afirmaciones sobre tiempos y sobre f no dependen del defecto.

| Resultado o PR | Usa | Efecto | Clase |
|:--|:--|:--|:--|
| Comparadores a1-a6 (GaMMA 0.2838, PyOcto 0.2814), HARPA a5/a6 (#92), EQNet2 7b (#89), STAGE-LOSS | partición tune de los conjuntos EGF | todos los métodos ven los mismos datos: la comparación sigue siendo justa (regla 26), pero los recall absolutos son de datos más ruidosos que lo que dice su SNR | **etiqueta si el defecto afecta igual a todos los métodos [hipótesis]; conclusión si no**. Lo cerraría comparar el orden de los métodos en los conjuntos fk (sin el defecto) frente a los EGF, o repetir con el generador corregido |
| ATLAS-0, celdas por SNR_med | SNR de ficha | cada objetivo está en una celda más alta de la que le toca por su registro | **etiqueta** del eje SNR; cambia de conclusión cualquier frase que nombre un umbral de SNR ("falla por debajo de SNR X") |
| T420-CEILING (techo de detectabilidad, SNR de red 6.61 para p = 0.5) | SNR de ficha de los objetivos | el techo se calcula con una SNR más alta que la real del registro, así que es optimista | **conclusión**: el techo hay que recalcularlo con la SNR corregida |
| FE-FIX, RAY1D, GCAL (#93) | objetivos EGF de tune con snr_med ≥ 5 | la población real está a snr ≥ ~3.5. Los márgenes absolutos m quedan bajos por el ruido extra; los cocientes emparejados (G_ray / recto, GCAL +28 %) usan los mismos objetivos en los dos brazos | **etiqueta** del filtro y de los márgenes absolutos; los cocientes no deberían cambiar de signo [hipótesis] |
| N1-STACK, N2-REPICK | conjuntos EGF | igual que FE-FIX | **etiqueta** |
| P1 (piloto, brazo D #88, brazo S #90) | partición tune EGF | número de extremo a extremo sobre datos más ruidosos que lo etiquetado. El defecto mete ruido en la propia plantilla y V-3 midió que golpea a PhaseNet en SNR baja (P ≤ 5: −0.27); el detector propio, sin picks, puede reaccionar distinto, y eso no está medido. La ganancia en T de ADR-0013 vive justo en SNR baja y pares solapados | **etiqueta si el defecto afecta igual a los dos brazos [hipótesis]; conclusión si no**. Lo cerraría correr P1 también en los conjuntos fk y ver si la diferencia frente a los comparadores cambia, o repetir con el generador corregido. Un recall absoluto o un umbral de SNR citado: **conclusión** |
| M6 (JOINT, CAL, BIAS, THEORY, M6A-REALNOISE, SPLIT) | señal analítica o fk con ruido gaussiano o real | sin ruido propio en la fuente: el defecto no aplica | **etiqueta** "solo simulación" por la regla de la ficha (V-3 falla), sin cambio de cifra. La etiqueta tiene además otra razón ya medida: FE-FIX encontró que el G analítico de rayo recto explica poco de las señales reales (f_emp 0.060-0.078). Por eso M6 la conserva aunque V-3 pase tras la corrección |
| Cálculo de potencia (n por SNR) | SNR de ficha | el tamaño de muestra por franja de SNR está desplazado | **conclusión** cuando se rehaga la potencia formal (regla 30) |

**Qué cambiaría la conclusión de verdad.** (1) Cualquier umbral o techo en unidades de SNR (T420, frases de la tesis
del tipo "a SNR X"). (2) Una ventaja nuestra que dependa del régimen de SNR baja: en datos reales ese régimen es menos
ruidoso que el etiquetado, así que la ventaja medida en semisintético podría no trasladarse [hipótesis; la cerraría
la compuerta de dominio CR-05 de V-REAL o la repetición de V-3 con el generador corregido]. (3) La diferencia entre
métodos (comparadores, P1), si el defecto no afecta igual a todos [hipótesis; prueba barata: fk frente a EGF]. El
resto cambia solo de etiqueta.

**Pendientes (regla 19), sin tocar hasta que decida el dueño:** README de T420-CEILING y COMPARATORS, ficha de
ATLAS-0 (nota en el eje SNR), fichas de FE-FIX, RAY1D, P1 y GCAL (nota del filtro snr_med ≥ 5), tesis y plan donde
citen SNR de semisintéticos (hilo "Poner al día el plan y la tesis"). Responsable: este hilo, tras la decisión.

## Repetición tras la corrección (26 de diciembre de 2026)

Corrida única de la sección "Repetición" de `card.md`, rama `claude/v3-gen-fix` en 7c37a1a (código revisado en
ccb383c; 7c37a1a solo añade la partición de Hi-net). Salidas: `out/report_ridgecrest_repeat.txt` y
`out/picks_ridgecrest_repeat.json.gz`. Durante la corrida se cambió solo la caché de ficheros diarios de
`ridgecrest_isolated.py` (1 día → 7 días), porque la regla del día vecino recargaba los ficheros en cada evento. Es un
cambio de velocidad que no toca ninguna cifra: el código es determinista y la corrida se relanzó entera.

**Controles: pasan los dos.**
- Positivo: |Δ tasa| ≤ 0.005, cociente de desviaciones de 0.99 a 1.05 y Δ f_an_w −0.004.
- Negativo: la P sale fuera de [0.5, 2] en todas las franjas (6.8, 8.9 y 25.9).

**Medidas (1,754 eventos; 21,165 bloques):**

| | Resultado |
|:--|:--|
| Medida 1, tasa de picks | **Fuera en una celda**: P ≤ 5, −0.183 [−0.228, −0.136] (n 387), 1.83 veces la tolerancia. Dentro: P 5-15 −0.028, P > 15 −0.000, S ≤ 5 −0.003, S 5-15 −0.008, S > 15 −0.008 |
| Medida 2, cociente de desviaciones | Dentro: 0.84 a 1.22 |
| Medida 3, f_an_w | Dentro: 0.199 real, 0.206 inyectado, +0.007 [−0.005, +0.017] |

**Zona según la ficha: Falla.** Solo queda fuera una medida, pero por 1.83 veces su tolerancia, y la zona "Cerca" exige
menos de 1.5. Con la corrección, la medida 1 pasa de tres celdas fuera (peor 2.73 veces) a una (1.83 veces). La ficha
no permite más repeticiones: el generador queda etiquetado "solo simulación" y la decisión vuelve al dueño (regla 36).

**Desviación 2 (declarada ahora).** La ficha prometía que "ningún evento queda fuera por falta de ruido". No se
cumplió: 737 eventos se quedaron sin tramo, del 07-26 al 07-31. En ±3 días ya no quedaba ninguna ventana tranquila de
150 s con las 11 estaciones completas que no se hubiera usado: hubo 1,754 tramos distintos para 1,754 eventos. El
sesgo contra los días más activos sigue ahí.

**Diagnóstico pedido por la revisión.** Desviación del ruido inyectado frente al ruido propio del evento (mediana):
0.970 con ruido del mismo día (1,124 eventos) y 0.936 con ruido de días vecinos (630 eventos). El ruido inyectado es un
poco más tranquilo que el del evento, no más ruidoso.

**Qué queda sin explicar [hipótesis].** La caída en P ≤ 5 persiste aunque la etiqueta ya cuenta el ruido propio de la
EGF. Dos explicaciones posibles, sin probar:
1. La SNR de ficha solo mira la Z en 2 s después de P, mientras que PhaseNet usa las tres componentes. El ruido doble
   en las horizontales no entra en la etiqueta.
2. En la franja más baja, la suma de dos ruidos reales tiene otra forma (otro espectro, otra no estacionariedad) que
   la de un solo ruido a la misma desviación.

Las cerrarían una V-3 con la etiqueta medida en las tres componentes o una V-3 a escala reducida (EGF de SNR alta
llevadas a SNR baja, con su ruido propio atenuado). Las dos son pruebas nuevas, con ficha propia.

## Diagnóstico de la franja P ≤ 5 (descriptivo, 26 de diciembre de 2026; regla 1)

No cambia la lectura de arriba: la zona sigue siendo **Falla** y no hay más repeticiones. Solo usa salidas ya
escritas, sin leer ninguna forma de onda. Guion `diag_repeat.py`, semilla 20261227 (bootstrap por eventos, 2,000
remuestreos), salida `out/diag_repeat_ridgecrest.txt` (reproducible byte a byte).

**Causa principal [hecho medido]: la mezcla de SNR dentro de la franja.** La etiqueta corregida es 0.68 veces la SNR
real del mismo bloque (mediana; cuartiles 0.49 y 0.84), y eso llena la franja ≤ 5 de casos más débiles. Que esa
pérdida venga del ruido doble (el propio de la EGF más el nuevo) es una hipótesis: encaja con el 1/√2 que da duplicar
la varianza del ruido, pero no se midió aparte. Lo medido: SNR media 3.24 en inyectado frente a 3.98 en real, y el 14 % de los casos inyectados está en (0, 2]
frente al 0.8 % real. Si se repondera la tasa inyectada con la mezcla real de subfranjas (0-2, 2-3, 3-4, 4-5), la
brecha pasa de −0.183 [−0.225, −0.136] a −0.053 [−0.100, −0.004]. La mezcla explica el 71 % de la brecha.

**Resto [hecho medido; causa = hipótesis]:** queda un déficit pequeño y sistemático del inyectado a igual etiqueta,
también fuera de la franja ≤ 5: −0.051 [−0.082, −0.020] en (5, 7], −0.020 en (7, 10], −0.013 en (10, 15]. Encaja con las
dos hipótesis de la sección anterior (ruido doble en las horizontales, que la etiqueta Z no ve, o una forma distinta
del ruido sumado). Por tiempo de llegada P, después de reponderar: −0.16 con tP < 5 s, −0.09 con 5-8 s y +0.06 con
≥ 8 s (muestras reales pequeñas en los extremos, n 90 y 89).

**Causas descartadas [hecho medido o por construcción]:**
- El taper no toca la P: la EGF empieza 5 s antes del origen y el taper dura 0.5 s, así que ninguna P cae en él.
- El día del ruido no importa: tasa ≤ 5 de 0.497 con ruido del mismo día (n 811) y 0.510 con ruido vecino (n 504).
- Los 737 eventos sin ruido faltan en los dos brazos por igual, así que no crean la brecha inyectado − real. Solo
  sesgan la muestra contra los días más activos (desviación 2).
- El ruido inyectado no es más fuerte: su desviación es 0.94-0.97 veces la del ruido propio del evento.

**Qué significa para P1 y los comparadores [hipótesis hasta que una ficha nueva lo pruebe]:**
- En las franjas de SNR > 5, la tasa de picks inyectada queda dentro de la tolerancia (P 5-15 −0.028, > 15 −0.000;
  S todas ≤ 0.008). Aun así, con la zona en Falla, todo el generador queda como "solo simulación". Usar las
  franjas > 5 exige decisión del dueño y una ficha nueva que declare el déficit por franja (1 a 5 puntos) antes de
  que P1 las use.
- En SNR ≤ 5 de etiqueta, el generador da menos picks que la realidad. Para un método basado en picks, como los
  comparadores, eso subestima su rendimiento en sismos débiles. El efecto sobre nuestro método y sobre la ganancia
  sigue sin medir; la prueba que lo cerraría es la comparación en los conjuntos fk ya descrita arriba.

**Arreglo posible del generador [hipótesis, apoyada en la hipótesis anterior]:** usar solo EGF con SNR propia alta (por ejemplo ≥ 20 en su ventana) y
llevarlas a la SNR objetivo bajando la escala. Así el ruido propio, atenuado por la escala, se vuelve despreciable
frente al nuevo, y la etiqueta y la mezcla dentro de cada franja se parecen a las del dato real. Validarlo exige una
ficha nueva y datos que V-3 no haya leído (Hi-net, o la ampliación declarada de Ridgecrest del 08-08 al 08-22). La reserva sellada (`data/reserved/reservation.json`) lista Ridgecrest 2019
(CI) como red de desarrollo, no reservada. La ficha nueva, con su potencia por franja, se escribe antes de leer nada.
