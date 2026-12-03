# Preregistro: sensibilidad de P11 a los filtros de calidad de GEDI (P11s)

Fijado el 19 de noviembre de 2026, antes de leer la elevación del modo más bajo, el modelo de elevación o la elevación solar en las huellas, y antes de ajustar ningún modelo con los filtros nuevos. Lo que ya se conoce:

- El resultado de P11 (`PREREGISTRO_nisar_gedi_altura.md`): con `quality_flag` 1, `degrade_flag` 0 y `sensitivity` ≥ 0,95, sobre 3.623 píxeles, Sentinel-2 0,363, NISAR −0,083 y Sentinel-1 −0,106.
- Un conteo descriptivo sobre las 3.624 huellas de 2024 y 2025: 581 tienen `sensitivity` ≥ 0,98; por haz, 891 son de los haces de cobertura (0 a 3) y 2.733 de los de potencia completa (5, 6, 8 y 11).
- El piloto de un gránulo L2B (2024-334): de 349 huellas con 0,95 dentro del AOI quedaron 103 con 0,98, todas nocturnas y de potencia completa. Es otro producto (L2B) y un solo gránulo.

1. **Pregunta.** ¿Cambia la lectura de P11 si se aplican los filtros de calidad adicionales presentados en clase (Lizarazo, 12 de noviembre de 2026): sensibilidad de 0,98 para trópico denso, diferencia con el modelo de elevación y, como opcionales, disparos nocturnos y haces de potencia completa?

2. **Datos.** Las mismas huellas de 2024 y 2025 de `enmapbox_agb/salidas/gedi_cgsm_variables.csv`. Se añaden `elev_lowestmode`, `digital_elevation_model` y `solar_elevation` de `LARSE/GEDI/GEDI02_A_002_MONTHLY`, con el mismo muestreo de `04_gedi_conteo.py` (máscara de calidad con 0,95, `sample` a 25 m sobre el AOI), unidas por longitud, latitud y mes. Conjuntos:
   - **F0**, control: las huellas de P11, sin filtro adicional.
   - **F1**: F0 con `sensitivity` ≥ 0,98 y |`elev_lowestmode` − `digital_elevation_model`| < 50 m.
   - **F2**: F1 con `solar_elevation` < 0 y haz de potencia completa (`beam` 5, 6, 8 u 11).

3. **Modelo y validación.** Los de P11 sin cambios (`21_nisar_gedi_altura.py`): brazos s2 (30), nisar (6), s1 (14), s2 + nisar y s2 + s1; Random Forest de 100 árboles; `random_state` 0 a 4; cinco pliegues por bloques de 12 km con búfer de 2,6 km; solo la variante principal (píxel, 16 de diciembre), que es la que decide la regla de P11. Las variables de NISAR y Sentinel-1 son las mismas de P11; solo cambia qué píxeles entran y su rh98 medio.

4. **Reglas, fijadas antes.**
   - Lectura y comparación de brazos idénticas a P11 (0,50 o más, predice; 0,25 a 0,50, señal débil; menos de 0,25, no predice; A supera a B con mediana de la diferencia > 0,05 y al menos 4 de 5 repeticiones positivas).
   - La conclusión de P11 sobre NISAR ("no predice la altura") cambia si NISAR alcanza un R² por bloques de 0,25 o más en F1 o en F2, variante principal.
   - Un conjunto con menos de 300 píxeles o menos de 8 bloques se reporta como no evaluable y no decide nada.
   - Expectativa declarada: NISAR sigue en "no predice" en F1 y F2. Para Sentinel-2 no se declara dirección.

5. **Contrapruebas, antes de reportar.**
   - (a) La unión debe recuperar al menos el 99 % de las 3.624 huellas. Si no, se detiene.
   - (b) F0 debe dar 3.623 píxeles y reproducir el R² de Sentinel-2 de 0,363 (± 0,005). Si no, se detiene.
   - (c) Un filtro imposible (`sensitivity` > 1) debe dejar 0 huellas.
   - (d) En F1 y F2, NISAR con rh98 barajado debe quedar en 0,05 o menos.
   - Se reporta además la mediana de `elev_lowestmode` − `digital_elevation_model`; si su valor absoluto pasa de 30 m, se declara una posible diferencia de referencia vertical entre los dos campos.

6. **Límites declarados.** Siguen las coordenadas del centro de la celda de 25 m del producto mensual, no `lat_lowestmode`. El modelo de elevación del producto es de superficie y en manglar puede incluir el dosel, de modo que el umbral de 50 m es un filtro de errores grandes, no de precisión.

7. **Salidas.** `polsar_nisar/22_nisar_gedi_sensibilidad.py`; resultados en `polsar_nisar/nisar_gedi_sens_*`.
