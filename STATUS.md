# STATUS: causal-dams

## Etapa

Repo unificado: análisis con datos reales, guía PDF y la serie completa de módulos 01–08 (`series/`). La consulta de licencia está redactada fuera del repo y no se envió; el repo es público desde el 2026-11-28.

## Próximo paso

El owner aprueba la serie completa (8 módulos y sus textos, fuera del repo), revisa el PDF y el README unificado, completa `[NOMBRE]` y `[AFILIACIÓN]` en el borrador de consulta de licencia (fuera del repo) y decide si lo envía.

## Camino a producción

1. Revisar PDF, README y `docs/decisiones.md`.
2. Confirmar la licencia de los datos ICOLD con EDF o los organizadores del taller. Borrador listo y sin enviar, guardado fuera del repo.
3. Comparar el CSV de Canari con el libro original `ThemeA_data_fmt03.xlsx`. Hecho: coinciden; la formulación cuenta la serie original (703/698) y el libro diario, 688/681. Ver `docs/verificacion_datos_icold.md`. El PDF ya lo dice.
4. Pasar el repo de privado a público. Hecho el 2026-11-28, sin datos crudos.
5. Serie `series/` completa: módulos 01–08 hechos.

## Pendientes del usuario

- Revisar que el DAG refleje su criterio de ingeniería, sobre todo `h → T interna` y `U`.
- Decidir si el PDF lleva su nombre como autor. Hoy figura solo el proyecto.
- Completar y, si corresponde, enviar la consulta de licencia. El borrador deja `[NOMBRE]` y `[AFILIACIÓN]` vacíos.

## Bitácora

- 2026-11-28: el owner aprobó la serie y el repo pasa a público, sin datos crudos. La consulta de licencia de ICOLD sigue sin enviar.
- 2026-11-27: historial de git reemplazado por un único commit limpio (sin textos de difusión ni rutas locales en el historial); respaldo del historial anterior en un bundle local fuera del repo. Textos de los 8 posts (EN/ES) y notas de estudio terminados fuera del repo.
- 2026-11-27: módulo 08 de la serie (`series/08-takeaways`): las siete conclusiones con enlace a cada módulo, checklist para aplicarlo a un instrumento propio y límites de toda la serie; `causal_workflow.py` corre el flujo completo en la presa de juguete (pregunta, DAG como lista de aristas con chequeo de puerta trasera, HST, AME con bootstrap por años, refutaciones, informe). Instantáneo 0,41 (IC 0,38–0,43; verdad 0,40) con ajuste {nivel 30 d, estación}; sostenido 0,81 (IC 0,79–0,84; verdad 0,80) con ajuste {estación}; con todos los sensores −0,24. Control negativo pasa, placebos 11/11 y 10/11, mitades solapadas. Figura del flujo, notebook ejecutado, test y README raíz como serie terminada.
- 2026-11-27: módulo 07 de la serie (`series/07-causal-discovery-and-its-limits`): PCMCI+ (tigramite, ParCorr, lags 0–3, alfa 0,01) sobre una presa simulada semanal (T, h, piezómetro, péndulo), 20 semillas por escenario. Limpio: precisión 0,97 y recall 1,00; confusor oculto (temperatura interna): precisión 0,54; estacionalidad sin quitar: 0,72; registro corto (78 semanas): recall 0,85; regla de operación rígida: recall 0,56 (`h → d` aparece en 20 %). Fallback en numpy si falta tigramite. README con lo que dio PCMCI+ real en CB2 y CB3 leído de `results/results.json` (grafos inconsistentes: se presenta como advertencia). Notebook ejecutado, script, figuras y test.
- 2026-11-27: módulo 06 de la serie (`series/06-try-to-break-your-result`): refutaciones sobre la presa simulada (efecto verdadero 0,80) con y sin un confusor oculto lento (anomalía de temperatura interna). Mundo limpio: AME 0,82 (IC 0,78–0,87), control negativo con h(t+60 d) −0,01 (IC −0,05–0,04), 10 de 11 placebos contienen 0 (el modelo sin estación: 0 de 11), mitades solapadas, cobertura 89 % en 300 réplicas. Con confusor: sesgo +7 %, IC igual de angostos, cobertura 52 %; el control negativo suena solo en 24 % de las réplicas y en el registro de muestra todas las refutaciones pasan con la estimación errada. README con las refutaciones reales de CB2/CB3 y los escenarios A/B/C leídos de `results/` (3 de 24 placebos fallan). Notebook ejecutado, script, dashboard y test.
- 2026-11-27: módulo 05 de la serie (`series/05-raise-one-metre`): "subir 1 m" no es una sola pregunta; presa simulada con efecto instantáneo (0,40) y diferido por la media de 30 días (sostenido 0,90). El modelo con la media de 30 días recupera ambos (0,37 IC 0,32–0,43; 0,88 IC 0,83–0,93); el HST con solo el nivel actual da 0,67 (operación lenta) o 0,47 (rápida) y no cubre ninguna verdad. README con CB2/CB3 reales (historia fija, sostenido y AME del HST) leídos de `results/`. Notebook ejecutado, script, figuras y test.
- 2026-11-27: módulo 04 de la serie (`series/04-the-number-that-matters`): AME de +1 m por g-computation con bootstrap por años; con confusión estacional fuerte el HST ajustado da 0,62 (IC 0,58–0,67; verdad 0,62) y el ingenuo 1,05; con confusión débil 0,61 vs 0,65 (verdad 0,60). README con los resultados reales de CB2 y CB3 leídos de `results/numeros.json`. Notebook ejecutado, script, figuras y test.
- 2026-11-27: módulo 03 de la serie (`series/03-draw-the-dag-first`): DAG con confusor, mediador (piezómetro) y colisionador (extensómetro); con temperatura sale el efecto total (0,77; verdad 0,80), con piezómetro el directo (0,44; verdad 0,50), y con todos los sensores el efecto se anula (0,00). Notebook ejecutado, script, figuras y test.
- 2026-11-27: módulo 02 de la serie (`series/02-seeing-vs-doing`): correlación vs `do()`; la pendiente ingenua da 1,31 mm/m frente a 0,80 verdaderos, y `do()` o el ajuste por temperatura la recuperan.
- 2026-11-27: repos unificados: el módulo 01 de `causal-inference-for-engineers` pasa a `series/`, README raíz reescrito en inglés, licencia MIT; los textos de difusión y el borrador de licencia salen del repo.
- 2026-11-23: el PDF recoge que el CSV coincide con el libro diario y que la fuente no declara licencia; la consulta de licencia está redactada y no se envió.
- 2026-11-23: el CSV de Canari coincide con `ThemeA_data_fmt03.xlsx`; la fuente oficial no declara licencia de esas mediciones.
- 2026-11-22: repo subido a GitHub como privado, sin datos crudos.
- 2026-11-21: se reprodujo el piloto, se registraron decisiones antes de los análisis nuevos, y se agregaron paquete, refutaciones, auditoría de Hellgren, simulación con efecto conocido, notebook, PDF y tests.
