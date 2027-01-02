# DRIFT-0: ¿derivan los términos de estación dentro de una secuencia? (regla escrita antes de correr)

Fecha: 2027-01-01, antes de cualquier cálculo. Prueba pequeña y exploratoria (regla 10). No cambia P1, el SAP ni el
prerregistro. Datos: solo metadatos ya usados de D-3 Ridgecrest (picks de analista y catálogo de
`data/manifests/d3_ridgecrest_2019/`, datos de desarrollo; sha256 en la ficha de datos). No se leen formas de onda
ni ventanas reservadas. Coordenadas de estación: `experiments/exploratory/CR04-PREVALENCE/ridgecrest_qtm/sta_atlas.csv`.

## Q1. Relación predictiva: ¿cambia P(tiempo | geometría) entre semanas? (deriva de concepto)
- Periodo 1 = origen < 2019-08-01 00:00 UTC (días 206-212); periodo 2 = resto (213-219).
- Por estación y fase (22 celdas), mínimos cuadrados: tt = a + b·d + c·d² + e·sin(baz) + f·cos(baz) + δ·1[periodo 2],
  d = distancia hipocentral (km), baz = azimut fuente→estación. Los términos geométricos absorben el cambio de P(X)
  (las réplicas migran); δ mide el cambio de la relación a geometría igual.
- Atípicos: se ajusta una vez, se quitan picks con |residuo| > 1.0 s y se reajusta (regla fija).
- Celdas con < 50 picks en algún periodo: no se evalúan.
- p-valor: permutación exacta de la etiqueta de periodo entre días (7 de 14 días, 3432 asignaciones), |δ|.
  Intervalo 95 %: bootstrap por días (B = 2000, semilla 20270101).
- Deriva relevante en una celda = p Holm < 0.05 sobre las celdas evaluadas **y** |δ| ≥ 0.05 s (escala de la
  tolerancia de lectura del proyecto).
- Control positivo: copia con +0.10 s en los picks P del periodo 2 de CLC y +0.05 s en los de MPM. Debe marcar CLC P
  (δ a ±0.02 s de lo inyectado) y recuperar MPM P a ±0.02 s. Si falla, la prueba no vale.
- Control negativo: etiqueta = día par frente a impar (sin tendencia). Si marca más de 2 celdas, el modelo está mal
  especificado y la lectura de Q1 no vale.
- TOW2 S: picks de analista conocidos como erróneos (70.6 %); se informa aparte, no se interpreta.

## Q2. Datos: ¿cambia P(X)? (deriva de datos, descriptiva)
Tasa diaria de eventos, mediana de magnitud, de snr_med, de n_sta, de profundidad y de distancia al centro; cociente
periodo 2 / periodo 1 con bootstrap por días. Solo descriptivo.

## Q3. Disponibilidad por estación (cambio en la recolección, descriptiva)
Fracción de eventos con pick P por estación y día; días sin archivo (`missing_day_files.txt`).

## Lectura declarada
- Si Q1 marca celdas: los términos calibrados en un periodo no se transfieren tal cual al siguiente dentro de la misma
  secuencia; justifica vigilar residuos por estación (control estadístico de procesos) y recalibrar. Hipótesis, no
  cambio de método.
- Si no marca ninguna: dentro de dos semanas de una secuencia la calibración estática basta a la escala de 0.05 s;
  la deriva relevante sería entre redes o periodos largos, que esta prueba no mide.
