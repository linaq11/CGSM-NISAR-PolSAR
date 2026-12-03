# Preregistro: ¿el DpRVI de NISAR sigue la cobertura de dosel de GEDI L2B donde no sigue la altura? (P12)

Fijado el 19 de noviembre de 2026, antes de leer el DpRVI en las huellas L2B y antes de calcular ninguna correlación con `cover` o `pai`. Lo que ya se conoce:

- P2: el DpRVI se correlaciona con la fracción de copa interpretada (rho 0,55 a 0,56) en manglar intacto, degradado y herbácea.
- P11: dentro del manglar, el DpRVI no se correlaciona con rh98 de GEDI L2A (rho 0,019, IC con cero).
- El piloto de un gránulo L2B (2024-334) mostró medianas de `cover` por haz entre 0,03 y 0,40 dentro del AOI, sin ningún cruce con radar.

1. **Pregunta.** En las mismas huellas, ¿el DpRVI se correlaciona más con la cobertura de dosel (`cover`) y el índice de área vegetal (`pai`) de GEDI L2B que con la altura (`rh100`)? Es la prueba directa, con una fuente independiente de la interpretación visual, de la lectura del Informe 2: la banda L dual-pol mide la apertura del dosel y no su altura.

2. **Datos.**
   - Huellas GEDI L2B v002 de los 33 gránulos de 2024 y 2025 descargados en `D:/GEDI_L2B_CGSM/granulos`, dentro del AOI, en `lat_lowestmode` y `lon_lowestmode`.
   - Filtros (los de la clase, Lizarazo 2026): `l2b_quality_flag` 1, `degrade_flag` 0, `sensitivity` ≥ 0,95, `cover`, `pai` y `rh100` válidos, y |`elev_lowestmode` − `digital_elevation_model`| < 50 m.
   - Clase de cada huella en el mapa v1.1 de seis clases (`mapa_pixel_2025.tif`). Conjunto principal: herbácea, manglar degradado e intacto (clases 2, 3 y 4), el mismo subconjunto donde se evaluó P2. Secundario: solo manglar (3 y 4), el de P11.
   - DpRVI de NISAR del 16 de diciembre de 2025 (`polsar_nisar/malla10m/20251216_P011/dprvi_malla10m.tif`) en el píxel de 10 m que contiene la huella; media 3 x 3 como sensibilidad.
   - Bloques de 12 km en UTM 18N, como en P11.

3. **Estadísticos.** rho de Spearman del DpRVI con `cover`, con `pai` y con `rh100`, y las diferencias rho(cover) − rho(rh100) y rho(pai) − rho(rh100), con IC del 95 % por remuestreo pareado de bloques (2.000, semilla 42).

4. **Reglas, fijadas antes** (conjunto principal, píxel):
   - "El DpRVI sigue la cobertura" si rho(cover) ≥ 0,30 con IC que excluye cero.
   - "Sigue más la cobertura que la altura" si además rho(cover) − rho(rh100) > 0,10 con IC que excluye cero.
   - Lo mismo se reporta para `pai`, como segunda medida de estructura, sin que decida.
   - Expectativa declarada: las dos condiciones se cumplen en el conjunto principal; en el secundario, solo manglar, no se declara expectativa.

5. **Contrapruebas, antes de reportar.**
   - (a) El lector del DpRVI debe reproducir el DpRVI de `polsar_puntos_20251216_P011.csv` en los 880 puntos con diferencia máxima menor de 1e-4.
   - (b) Con `cover` barajado, |rho| debe quedar por debajo de 0,05.
   - (c) Se reportan el número de huellas tras cada filtro y por clase, y el de bloques.

6. **Límites declarados.** Las huellas son de 2024 y 2025 y el radar de diciembre de 2025, con hasta unos 20 meses de diferencia. La huella de GEDI mide unos 25 m y el píxel 10 m. `cover` es la fracción de suelo oculta por vegetación según la probabilidad de hueco, no la fracción de copa leñosa de la interpretación. La clase viene del mapa, con sus errores.

7. **Salidas.** Sección final de `RADAR/Lab2_GEDI_L2B_CGSM.ipynb`; tabla en `polsar_nisar/dprvi_gedi_cover.csv`.
