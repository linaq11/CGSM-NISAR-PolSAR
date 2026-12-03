# Preregistro: ¿NISAR sigue la altura de dosel que mide GEDI en el manglar de la CGSM? (P11)

Fijado el 19 de noviembre de 2026, antes de leer NISAR o Sentinel-1 en las huellas GEDI. Lo que ya se conoce: el conteo de huellas y la regresión de rh98 desde Sentinel-2 (`PERCEPCION REMOTA AVANZADA/enmapbox_agb/PREREGISTRO_gedi_cgsm.md`): 3.624 huellas de 2024 y 2025 sobre manglar, 3.623 píxeles, 15 bloques; Sentinel-2 dio R² por bloques de 0,363 (señal débil). No se ha cruzado ninguna variable de radar con GEDI.

1. **Pregunta.** ¿Las variables polarimétricas de NISAR en banda L (HH, HV, HH − HV, H, alfa y DpRVI del 16-dic-2025) predicen la altura de dosel GEDI (rh98) del manglar de la CGSM, y lo hacen mejor que Sentinel-1 en banda C y que Sentinel-2? GEDI sirve aquí como referencia de estructura que no depende de la interpretación visual de la muestra.

2. **Datos.**
   - Huellas y píxeles: exactamente los del análisis principal de `gedi_cgsm` (2024 y 2025, `quality_flag` 1, `degrade_flag` 0, `sensitivity` ≥ 0,95, sin repetidas, manglar = clases 3 y 4 del mapa v1.1 de seis clases, media de rh98 por píxel), con la función `preparar` de `06_gedi_regresion.py`.
   - NISAR: rásteres de `polsar_nisar/malla10m/20251216_P011/` (C11, C22, H, alfa, DpRVI; HH − HV = C11 − C22), leídos en el píxel de 10 m que contiene el centro de la huella. Sensibilidades: media 3 x 3 y fecha 4-dic-2025.
   - Sentinel-1: las 14 variables por píxel de `informe2_ampliada/24_s1_entrada.py` (cubo S1 de 2025), extraídas en Earth Engine con el mismo reductor.
   - Sentinel-2: las 30 variables ya extraídas en `salidas/gedi_cgsm_variables.csv`.

3. **Modelo y validación.** Los de `06_gedi_regresion.py`: Random Forest de 100 árboles, `random_state` 0 a 4, cinco pliegues por bloques de 12 km con búfer de 2,6 km. Todos los brazos usan los mismos pliegues en cada repetición. Brazos: s2 (30), nisar (6), s1 (14), s2 + nisar y s2 + s1. Los brazos se comparan sobre los píxeles con todas las variables completas; se reporta cuántos quedan. Descriptivo: rho de Spearman de cada variable NISAR con rh98, con IC por remuestreo de bloques (2.000, semilla 42).

4. **Reglas, fijadas antes.**
   - Capacidad de cada brazo, con la escala de `gedi_cgsm` (R² por bloques, mediana de 5): 0,50 o más, "predice la altura"; de 0,25 a 0,50, "señal débil"; menos de 0,25, "no predice".
   - Un brazo A supera a otro B si la diferencia de R² por bloques es mayor de 0,05 en la mediana y positiva en al menos 4 de las 5 repeticiones. Contrastes: nisar frente a s2, nisar frente a s1, s2 + nisar frente a s2, s2 + s1 frente a s2.
   - Expectativa declarada: NISAR entre "no predice" y "señal débil", y s2 + nisar sin superar a s2. Para nisar frente a s1 no hay expectativa de dirección.

5. **Contrapruebas, antes de reportar.**
   - (a) Lector de NISAR: aplicado a los 880 puntos de la muestra debe reproducir C11 y DpRVI de `polsar_puntos_20251216_P011.csv` con diferencia máxima menor de 1e-4. Si no, se detiene.
   - (b) El brazo s2 sobre el conjunto completo de `gedi_cgsm` debe reproducir el R² por bloques de 0,363 (± 0,005). Si no, se detiene.
   - (c) Con rh98 barajado, el R² por bloques del brazo nisar debe quedar en 0,05 o menos.

6. **Límites declarados.** NISAR es de diciembre de 2025 y las huellas de 2024 y 2025, con hasta 18 meses de diferencia. La coordenada de la huella es el centro de la celda de 25 m del producto mensual. La máscara de manglar es el mapa, con sus errores. GEDI mide altura, no condición.

7. **Salidas.** `polsar_nisar/21_nisar_gedi_altura.py`; resultados en `polsar_nisar/nisar_gedi_*`.

## Resultado (19 de noviembre de 2026)

Cifras de `nisar_gedi_resultado.txt`, `nisar_gedi_comparaciones.csv` y `nisar_gedi_rho.csv`.

- **Contrapruebas.** (a) El lector reproduce C11 y DpRVI de los 880 puntos con diferencia máxima de 9,5e-7 y sin NaN distintos. (b) Sentinel-2 sobre el conjunto completo dio R² por bloques de 0,363. (c) Con rh98 barajado, NISAR dio −0,137.
- **Principal (3.623 píxeles, 15 bloques).** Sentinel-2 0,363 (señal débil); NISAR −0,083 (no predice); Sentinel-1 −0,106 (no predice); Sentinel-2 + NISAR 0,362; Sentinel-2 + Sentinel-1 0,337. Ninguna comparación supera la regla: NISAR − Sentinel-2 −0,436; NISAR − Sentinel-1 +0,030 (4 de 5 positivas, por debajo de 0,05); Sentinel-2 + NISAR − Sentinel-2 +0,001.
- **Spearman con rh98:** C11 −0,051, C22 −0,005, HH − HV −0,022, H 0,019, alfa 0,031, DpRVI 0,019; todos los IC incluyen 0.
- **Sensibilidades.** Media 3 x 3: igual. 4-dic: NISAR −0,028, y NISAR supera a Sentinel-1 por la regla (+0,075, 5 de 5), aunque los dos quedan en "no predice".
- **Lectura.** Dentro del manglar, ni la banda L dual-pol ni la banda C siguen la altura de dosel de GEDI a 10 m; la única señal es la óptica. Se cumple la expectativa declarada.
