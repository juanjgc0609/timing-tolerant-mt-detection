# V5-COVERAGE: resultados (en curso)

## Paso 1: recuento de cobertura (sin PhaseNet), `out/coverage.txt`
La base B reproduce la confirmación: 1114 de 1868 eventos con donante, la misma cifra que `confirm.py`.

| Variante | V4 08-08..08-22 | Confirmación 08-22..09-04 | Bloques ≤ 5 perdidos, P / S (confirmación) |
|:--|:--|:--|:--|
| B | 62.6 % | 59.6 % | 38 % / 40 % |
| R5 | 72.5 % | 74.3 % | 22 % / 24 % |
| R8 | 77.2 % | 80.5 % | 16 % / 17 % |
| U20 | 74.0 % | 75.4 % | 20 % / 19 % |
| Uinf | 77.5 % | 79.9 % | 15 % / 15 % |
| **D+** | **91.4 %** | **93.1 %** | **3 % / 3 %** (quitaría la etiqueta) |
| Q3 | 72.0 % | 70.1 % | 26 % / 29 % |
| S3 | 44.3 % | 41.6 % | 58 % / 59 % |
| Bst | 27.6 % | 30.7 % | 71 % / 77 % |

Según la ficha, el paso 2 mide las variantes que suben al menos 10 puntos la cobertura de eventos sobre B en la ventana
de V4: R5, R8, U20, Uinf y D+. Bst se mide también porque es el punto (h) de la auditoría.

Q3 sube 9.4 puntos, por debajo del umbral, así que no se mide. S3 baja la cobertura, así que no se mide; su control
de fidelidad de la pila tampoco hace falta.

En S3, el grafo donante–objetivo forma una sola componente porque cada pila enlaza tres donantes. El bootstrap por
componentes no tendría grupos.

## O-desc (punto h; descriptivo), `out/odesc.txt`
Criterio original de V4, sin reponderar, sobre los 10 775 bloques comunes de la confirmación: **Falla**.
- P ≤ 5: −0.177 [−0.254, −0.097]
- S ≤ 5: −0.202 [−0.280, −0.122]
- El resto de celdas y las medidas 2 y 3, igual que con el criterio corregido.

**Lectura (hecho medido):** el criterio corregido es menos exigente que el original en un aspecto concreto. Dentro de
la franja ≤ 5, los bloques inyectados se concentran en SNR mucho más baja que los reales. En la subfranja 0-2 hay 325
inyectados en P frente a 5 reales, y 234 en S frente a 10. La reponderación iguala esa mezcla.

Es decir, con el mismo SNR_med de red, el generador reparte la SNR entre estaciones de forma más dispersa que los
datos reales: más estaciones muy débiles. A igual SNR por bloque, la forma de onda pasa; la distribución de SNR por
estación de un evento inyectado no pasa.

**Qué implica para P1:** los eventos inyectados tienen más estaciones casi invisibles que un evento real del mismo
SNR_med. Una prueba que lo cerraría: comparar, evento a evento, la dispersión de SNR entre estaciones del donante
escalado y la del objetivo.

## ¿Es O-desc un problema de definición de SNR? (diagnóstico en curso, 2026-12-26 ~19:30 UTC)
- **Hecho medido** (`out/snr_spread_confirm_pairs.txt`): la dispersión de la SNR entre estaciones del evento
  inyectado (IQR de log10, mediana 1.03) es **igual** a la del evento real cuando se cuentan todas las estaciones con
  datos (1.03). Lo que cambia es la fracción de estaciones con SNR < 2: 17 % en los inyectados frente a 1.5 % en los
  reales.
- **Hecho del código** (`src/ttmt/synth/inject.py`): la SNR real es `card_snr(registro, registro)`, cuyo numerador es
  el pico de señal más ruido, así que una estación con solo ruido marca alrededor de 3. La SNR de etiqueta es
  `card_snr(sc·unit, ...)`, cuyo numerador es el pico de la señal sola y puede acercarse a 0. Son dos definiciones
  distintas de SNR en el mismo eje: un incumplimiento de la regla 27.
- **Hipótesis:** el exceso de bloques inyectados en 0-2, y con él la Falla de O-desc, se debe sobre todo a esa
  diferencia de definición y no a la forma de onda.
- **Prueba que la cerraría:** `record_snr.py`. Repite exactamente la inyección de la confirmación, con la misma
  semilla y sin PhaseNet, y calcula la SNR de cada bloque inyectado con la definición real. Está en cola.
- **Error de proceso:** un primer intento corrió a la vez que la medida de D+ y el sistema mató la medida por falta de
  memoria, en el evento 33. Se relanza entera.
