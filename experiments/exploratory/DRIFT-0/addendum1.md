## Adenda 1 (2027-01-01 22:29 UTC, DESPUÉS de ver la primera corrida; declarada como cambio, regla 14)
- Qué pasó: el control positivo tal como se escribió **falla**: CLC no tiene picks en el periodo 2 (estación caída
  del día 212 al 219, ver Q3), así que CLC P queda "insuficiente" y no se puede marcar. Error de diseño mío: elegí la
  estación sin mirar su disponibilidad. MPM P recupera +0.0446 s de los +0.05 inyectados (dentro de ±0.02 s).
- Cambio: se añade un control positivo en estaciones con datos en ambos periodos: +0.10 s en JRC2 P y +0.10 s en
  SLA S (la celda con menos picks y más ruido). Debe marcar JRC2 P (δ a ±0.02 s). SLA S se informa como potencia.
- Por qué no sesga: el control mide si el procedimiento detecta un cambio conocido; no depende de δ observado. La regla
  de Q1 (Holm < 0.05 y |δ| ≥ 0.05 s) no cambia. La primera corrida queda registrada tal cual (`DRIFT-0-out.txt`).
