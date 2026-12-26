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
