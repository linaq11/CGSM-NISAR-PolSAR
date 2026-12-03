# Preregistro: ¿la señal de Sentinel-2 sobre rh98 viene de la composición intacto / degradado? (P11c)

Fijado el 19 de noviembre de 2026, antes de ajustar ningún modelo sobre estos subconjuntos. Lo que ya se conoce (`nisar_gedi_sens_resultado.txt`): con los filtros de P11 (F0), Sentinel-2 da R² por bloques de 0,363 sobre 3.623 píxeles (3.184 huellas de intacto y 440 de degradado); con `sensitivity` ≥ 0,98 (F1) da 0,073 sobre 581 píxeles, de los cuales 550 son de intacto y 31 de degradado. La desviación de rh98 es parecida en F0 y F1 (5,85 y 5,62 m).

1. **Pregunta.** La caída de Sentinel-2 de F0 a F1, ¿se explica por la composición de clases, por el tamaño de la muestra o por la calidad de las huellas?

2. **Datos.** Los píxeles de F0 (3.623), con la clase del mapa v1.1 que trae `preparar` (3 degradado, 4 intacto) y las 30 variables de Sentinel-2. Tres subconjuntos de F0:
   - **A**, todos los píxeles de intacto de F0.
   - **B**, cinco sorteos aleatorios de 581 píxeles de F0 sin estratificar (semillas 1 a 5).
   - **C**, cinco sorteos de 581 píxeles de F0 con la composición de F1: 550 de intacto y 31 de degradado (semillas 1 a 5).

3. **Modelo.** El de P11: Random Forest de 100 árboles, `random_state` 0 a 4, cinco pliegues por bloques de 12 km con búfer de 2,6 km. Brazos: s2 (30) y nisar (6, píxel del 16 de diciembre). Estadístico de cada subconjunto: mediana del R² por bloques sobre repeticiones; en B y C, mediana sobre los cinco sorteos de esas medianas.

4. **Regla, fijada antes** (umbral de "señal débil" de P11, 0,25, sobre el brazo s2):
   - Composición: A < 0,25 y C < 0,25, con B ≥ 0,25.
   - Tamaño de muestra: B < 0,25 (entonces composición y tamaño no se separan con estos datos y se dice así).
   - Calidad de las huellas: C ≥ 0,25 y B ≥ 0,25 (la misma composición y el mismo tamaño que F1 conservan la señal, de modo que lo que la quita en F1 es la selección por sensibilidad).
   - Cualquier otra combinación se reporta como no concluyente.
   - Un sorteo con menos de 8 bloques se descarta y se reemplaza por la semilla siguiente.

5. **Contrapruebas.** F0 completo debe reproducir s2 0,363 (± 0,005). Los sorteos deben tener exactamente 581 píxeles y, en C, 550 y 31 por clase.

6. **Límite declarado.** Es un análisis posterior a ver F1: la hipótesis se formuló al ver la composición de F1, de modo que el resultado es exploratorio aunque la regla se fije antes de calcular.

7. **Salidas.** `polsar_nisar/23_gedi_s2_composicion.py`; resultados en `polsar_nisar/gedi_s2_composicion_*`.
