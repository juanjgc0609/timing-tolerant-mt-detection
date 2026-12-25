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
