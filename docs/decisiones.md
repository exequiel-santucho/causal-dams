# Registro de decisiones: qué se fijó antes y qué después

Este archivo se commitea **antes** de ejecutar los análisis nuevos. El historial de
git permite comprobar ese orden. No es un preregistro formal: nadie externo lo auditó.

## A. Fijado después de mirar datos (especificación del piloto)

El piloto ya estaba ejecutado cuando empezó esta fase, y no hay constancia de que su
especificación se haya fijado antes de ver resultados. Por eso se trata como
**exploratoria**:

- HST con polinomio de grado 4 en nivel, 2 armónicos y tiempo `t + log(t)`.
- Datos desde 2000-01-01, interpolación de cargas de hasta 7 días, `temperature b`.
- Ventanas térmicas de 7, 15, 30, 60 y 90 días; la de 30 días como referencia.
- Bootstrap por año calendario (semilla 7).
- Control negativo con `h(t+60 d)`.
- PCMCI+ semanal con `tau_max=6` y `pc_alpha=0.01`.

Esta fase reproduce esa especificación sin cambiarla.

## B. Fijado antes de ejecutar (análisis nuevos)

### Refutaciones sobre ICOLD

Estimador: AME del HST. 400 réplicas bootstrap por año, semilla 7.

1. **Tratamiento placebo:** reemplazar `h` por el nivel de otro año con la misma fecha
   (desplazamiento circular de años completos). Se espera un IC95 que contenga 0.
2. **Causa común aleatoria:** agregar una covariable de ruido. Se espera un cambio del
   AME menor al 5 %.
3. **Estabilidad temporal:** estimar por separado 2000-2006 y 2007-2012. Se informa si
   los IC95 se solapan.
4. **Historia del nivel:** agregar la media de `h` de los 30 días previos. Se informa
   cuánto cambia el AME; no hay umbral de aprobación.

Si una refutación falla, se informa como falla. No se cambia la especificación.

### Criterio para Hellgren

La simulación permite conocer un efecto verdadero del nivel o de la temperatura solo si
el archivo incluye esa variable y corridas que la intervengan con todo lo demás fijo.
Al fijar este criterio ya se había visto el encabezado del archivo: no tiene columna de
nivel y trae una sola realización de las tres temperaturas.

### Simulación propia con efecto conocido

Datos **sintéticos**, no representan ninguna presa real. Serie diaria 2000-2012,
observada cada 7 días. `s = 2π·díaDelAño/365,25`.

- `T_aire = 9 − 11 cos(s − 0,35) + AR(1)` (φ = 0,8; desvío 3 °C).
- `T_h` = media exponencial de `T_aire` con τ = 30 d (temperatura interna, **no observada**
  por los estimadores salvo el oráculo).
- `h = 215 − 10 cos(s − 0,05) + AR(1)` (φ = 0,98; desvío 4 m).
- `y = 0,9 (h−215) + 0,012 (h−215)² − 0,8 T_h + 0,25 t + 0,5 log t + AR(1)`
  (φ = 0,7; desvío 0,5 mm).

Escenarios:

- **A, confusión estacional:** la estructura anterior.
- **B, mediador:** `T_h` suma `0,05 °C/m · (h_suavizado − 215)`, es decir `h → T_h → y`.
- **C, confusor no medido:** un efecto anual `U ~ N(0,1)` suma 3 m a `h` y 1 mm a `y`.

Verdad: efecto de `do(h := h + δ)` sostenido, calculado re-simulando con el mismo ruido
(diferencia central, δ = 0,05 m), promediado sobre las fechas observadas.

Estimadores: ingenuo (solo polinomio en `h`), primer coeficiente del HST leído como
mm/m, AME del HST, AME del HST + T30 de aire y AME con `T_h` (oráculo).

Monte Carlo: 500 réplicas, semilla 20261121. Cobertura del IC95 bootstrap por año en
200 réplicas con 200 remuestreos. Predicciones escritas antes de correr:

- En A y B, el AME del HST queda a menos de 10 % de la verdad total.
- En B, ajustar por `T_h` (mediador) se aleja de la verdad total y se acerca al efecto directo.
- En C, ningún estimador recupera la verdad, porque `U` no está medido.

## C. Decidido después de ver resultados de esta fase

1. **Efecto de un aumento sostenido.** Se agregó después de ver que, con la historia de
   30 días fija, el AME caía 24 % en CB2 y 29 % en CB3. Es el AME del nivel actual más el
   coeficiente de la media de 30 días. Es un análisis posterior y se rotula así.
2. **Placebo con los 12 desplazamientos posibles.** El registro decía "otro año" sin fijar
   cuál. Para no elegir uno, se informan todos. Resultado: 3 de 24 IC95 excluyen el 0, de
   modo que la expectativa escrita en B.1 **no se cumplió por completo**. No se cambió la
   especificación.
3. **Las figuras no muestran mediciones crudas**, porque la licencia no está confirmada.

### Resultado de las predicciones de la simulación

- A y B: el AME del HST quedó a 0,1 % y 2,0 % de la verdad. Se cumplió.
- B: ajustar por `T_h` llevó la estimación al efecto directo. Se cumplió.
- C: ningún estimador recuperó la verdad (sesgo cercano a 12 %). Se cumplió.
- No anticipado: en B la cobertura del IC95 del HST fue 86 %, por debajo del 95 % nominal.
