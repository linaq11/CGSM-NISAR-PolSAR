# Discriminación de estados estructurales del manglar en la Ciénaga Grande de Santa Marta mediante polarimetría dual-pol de NISAR en banda L: comparación con Sentinel-1, Sentinel-2 y AlphaEarth

Código, resultados agregados y figuras de un estudio de teledetección radar desarrollado en la Maestría en Geomática de la Universidad Nacional de Colombia (2026).

**Autora:** Lina María Quintero Fonseca

## Descripción

El estudio evalúa la capacidad de la polarimetría dual-pol de NISAR en banda L para discriminar estados estructurales del manglar de la Ciénaga Grande de Santa Marta (CGSM), mediante la descomposición H/alfa y el índice de vegetación dual-pol (DpRVI). El análisis comprende cuatro adquisiciones GSLC de NISAR, una serie de 14 productos GCOV, 880 puntos de referencia y contrastes definidos antes del procesamiento. El desempeño de NISAR se compara con Sentinel-1 en banda C y con Sentinel-2 combinado con AlphaEarth Foundations, y la interpretación estructural se contrasta con estimaciones independientes de altura y cobertura del dosel de GEDI.

**Pregunta de investigación:** ¿qué estados estructurales del manglar de la CGSM pueden discriminarse mediante la polarimetría dual-pol y la coherencia interferométrica de NISAR en banda L y cuál es su aporte respecto a Sentinel-1 en banda C y a Sentinel-2 combinado con AlphaEarth?

## Principales resultados

- **Bosque muerto en pie.** Presentó menores valores de alfa, entropía y DpRVI que la vegetación herbácea en las cuatro adquisiciones y ambas geometrías orbitales. La respuesta contradice la hipótesis del doble rebote y es compatible con dispersión superficial.
- **DpRVI.** Se correlacionó con la fracción de copa leñosa interpretada (rho de 0,55 y 0,56) y discriminó el manglar intacto de una clase abierta que agrupa manglar degradado y humedal herbáceo (AUC de 0,83 a 0,84). La discriminación entre esas dos coberturas fue limitada.
- **Comparación entre sensores.** Las diferencias entre NISAR y Sentinel-1 no fueron significativas tras la corrección de Holm, lo que no demuestra que rindan igual. Ninguno de los radares mejoró la clasificación basada en Sentinel-2 y AlphaEarth.
- **Evaluación con GEDI.** NISAR y Sentinel-1 no predijeron la altura del dosel de GEDI bajo los criterios establecidos. La asociación entre el DpRVI y la cobertura de GEDI L2B no alcanzó el umbral definido a priori (rho de 0,119; IC del 95 % de −0,095 a 0,342), aunque el intervalo no descarta una relación moderada.
- **Productos de NISAR.** El GSLC y el GCOV cumplieron los criterios de intercambiabilidad operacional para las intensidades HH y HV; la conclusión no se extiende a H, alfa y DpRVI.
- **Detección de cambios.** El log-cociente de HV a 12 días separó débilmente la vegetación flotante del manglar intacto (AUC de 0,609), sin identificar específicamente su desplazamiento.

### Desempeño en cinco clases

| Configuración | Macro-F1 |
|---|---|
| NISAR, una adquisición | 0,448 |
| NISAR, serie de 14 adquisiciones | 0,483 |
| Sentinel-1 | 0,525 |
| Sentinel-2 + AlphaEarth | 0,662 |
| Sentinel-2 + AlphaEarth + NISAR (una adquisición) | 0,655 |
| Sentinel-2 + AlphaEarth + NISAR (serie) | 0,648 |
| Sentinel-2 + AlphaEarth + Sentinel-1 | 0,657 |

Macro-F1 fuera de pliegue de Random Forest sobre los mismos 880 puntos, con validación espacial por bloques de 12 km y zona de exclusión de 2,6 km. La discriminación entre manglar intacto y clase abierta se sustenta en la muestra interpretada; su asociación con la apertura del dosel no se confirmó con estimaciones independientes de cobertura.

## Contenido del repositorio

| Carpeta o archivo | Contenido |
|---|---|
| `CGSM_NISAR_PolSAR_Results.ipynb` | Cuaderno de consulta de los resultados, ordenado por prueba, sin repetir el procesamiento satelital |
| `scripts/polsar_nisar/` | Procesamiento polarimétrico, contrastes, clasificación, comparación entre sensores y evaluación con GEDI; plan de análisis y protocolos definidos a priori |
| `scripts/polsar_nisar/preregistros/` | Versiones congeladas del plan de análisis y sus huellas SHA-256 (`huellas.txt`) |
| `scripts/condicion/` | Coherencia interferométrica por clase (P8) y su protocolo |
| `scripts/referencias_oficiales/` | Comparación con la cartografía institucional, su protocolo y la documentación de fuentes |
| `scripts/construir_lab2_cgsm.py` | Cuaderno de GEDI L2B aplicado a la CGSM, usado en P12 |
| `resultados/polsar_nisar/` | Resultados agregados de los contrastes |
| `resultados/condicion/` | Contrastes de coherencia interferométrica por clase (P8) |
| `figuras/` | Figuras del estudio en PNG |

Los productos satelitales, las capas intermedias y los datos por punto no se incluyen. Los scripts que no aparecen en la tabla de flujo son auxiliares o exploratorios.

## Criterios definidos a priori y trazabilidad

Las hipótesis y los criterios de decisión se documentaron antes de cada procesamiento en `scripts/polsar_nisar/PLAN_polsar_nisar_cgsm.md` y en los protocolos específicos (`PREREGISTRO_*.md`). Las versiones congeladas y sus huellas SHA-256 están en `scripts/polsar_nisar/preregistros/`. Se distinguen los contrastes definidos a priori, los análisis posteriores a los contrastes iniciales (P10) y los exploratorios (P11c).

## Flujo de procesamiento

| Prueba | Scripts principales | Resultados |
|---|---|---|
| Procesamiento polarimétrico y discriminación estructural (P1 a P4) | `01_recorte_gslc`, `02_procesar_polsar`, `03_contrastes`, `04_figuras_cuaderno` | `contrastes_*.csv`, `figuras_cuaderno_numeros.csv` |
| Clasificación en seis clases (P5) | `06_rf_polsar` | `rf_polsar_*.csv` |
| Detección de cambios con HV (P6) | `26_p6_log_cociente_hv` | `p6_*` |
| Comparación GSLC y GCOV (P7) | `27_p7_gslc_gcov` | `p7_*` |
| Coherencia interferométrica (P8) | `condicion/01_coherencia_puntos`, `condicion/03_contrastes_condicion`, `condicion/04_coherencia_clase_unida`, `condicion/17_coherencia_por_clase` | `condicion_contrastes.csv`, `coherencia_clase_unida.csv`, `coherencia_por_clase.csv` |
| Referencia óptica del mismo día (P9) | `07_planet_nisar` | `planet_nisar_*` |
| Manglar intacto frente a clase abierta (P10) | `08_p10_intacto_unida` | `p10_intacto_unida.csv` |
| Cinco clases y comparación con Sentinel-1 (P5b y P3b) | `19_rf_cinco_clases_s1`, `20_p3_cinco_clases`, `25_referencia_optica_mismos_puntos` | `rf_5c_s1_*.csv`, `p3_cinco_clases.csv`, `referencia_optica_mismos_puntos.csv` |
| Altura del dosel de GEDI y filtros de calidad (P11, P11s y P11c) | `21_nisar_gedi_altura`, `22_nisar_gedi_sensibilidad`, `23_gedi_s2_composicion` | `nisar_gedi_*`, `gedi_s2_composicion_resultado.txt` |
| Cobertura del dosel de GEDI (P12) | `construir_lab2_cgsm` | `dprvi_gedi_cover.csv` |
| Serie de NISAR frente a Sentinel-1 (P5c) | `28_p5c_serie_nisar` | `p5c_*` |
| Cambio observado de NDVI (P6b) | `29_p6b_cambio_observado` | `p6b_*` |
| Desfase temporal de GEDI (P12b) | `31_p12b_gedi_cercano` | `p12b_*` |
| Parcelas de campo de INVEMAR | `24_gedi_invemar_campo`, `30_invemar_campo_dprvi` | Los valores por estación no se distribuyen |
| Cartografía institucional | `referencias_oficiales/32_acuerdo_referencias_oficiales` | `acuerdo_referencias_oficiales.*` |
| Figuras de comparación | `33_figura_macro_f1` | `figuras/fig_polsar_6_macro_f1.png` |

## Datos externos

- **NISAR L2 GSLC y GCOV** (NASA ASF DAAC), obtenidos con el catálogo CMR y `earthaccess`; requieren cuenta de NASA Earthdata. GSLC: cuatro adquisiciones dual-pol HH/HV de 5 m (4 y 16 de diciembre de 2025, 4 y 8 de julio de 2026). GCOV: 14 adquisiciones de la trayectoria descendente 11, de octubre de 2025 a septiembre de 2026. Coherencia: pares del 4 y 16 de diciembre de 2025 y del 8 y 20 de julio de 2026. Procesamiento con `polsartools` v0.13: *multilooking* de 2 por 2, filtro de Lee refinado de 7 por 7 y remuestreo a 10 m.
- **Sentinel-1 GRD** de 2025 (VV y VH), en Google Earth Engine; 14 variables estacionales y temporales.
- **Sentinel-2 y AlphaEarth Foundations**, en Google Earth Engine; 94 variables para la clasificación y 30 de Sentinel-2 para la regresión de altura.
- **PlanetScope**: 14 escenas de ocho bandas y 3 m del 16 de diciembre de 2025, con máscara UDM2.
- **GEDI L2A** (rh98) de la colección `LARSE/GEDI/GEDI02_A_002_MONTHLY`, y **GEDI L2B** (`cover`, `pai` y altura), incluida la versión 003 de julio de 2025 a enero de 2026 para el desfase temporal.
- **Cartografía de coberturas** de Parques Nacionales Naturales de Colombia (Corine Land Cover adaptada para Colombia, 1:100.000; 2024 y 2022). Las métricas representan concordancia entre fuentes de distinta escala y fecha, no exactitud.
- **Parcelas de monitoreo de INVEMAR**: 16 parcelas medidas en 2015 y 2017 (Beltrán et al., 2022); evaluación descriptiva.

## Muestra de referencia

La muestra comprende 880 puntos y amplía la de 720 puntos del estudio previo. Leyenda principal de seis clases:

| Clase | Puntos |
|---|---|
| Agua | 241 |
| Vegetación flotante | 134 |
| Manglar intacto | 182 |
| Manglar degradado | 134 |
| Humedal herbáceo | 120 |
| Otras coberturas | 69 |
| **Total** | **880** |

Una leyenda de cinco clases agrupa el manglar degradado y el humedal herbáceo en una clase abierta. En 436 puntos se interpretó además la fracción de copa leñosa. La muestra es un producto propio en elaboración y no se distribuye.

## Ejecución

Entorno: Python 3.12 con las dependencias de `requirements.txt`, además de `polsartools` v0.13. El acceso a NISAR requiere autenticación de NASA Earthdata, y los scripts que usan Google Earth Engine requieren un proyecto habilitado:

```python
import ee
ee.Initialize(project="su-proyecto")
```

Las rutas locales de los productos satelitales y de los archivos intermedios deben adaptarse al entorno. Para consultar los resultados sin repetir el procesamiento, abra `CGSM_NISAR_PolSAR_Results.ipynb`.

## Reproducibilidad

El repositorio incluye los scripts, los protocolos definidos a priori, los resultados agregados y las figuras. La reproducción integral de algunos análisis requiere la muestra de referencia, las imágenes PlanetScope, las observaciones de INVEMAR y los archivos intermedios, que no se distribuyen. Los productos satelitales externos se recuperan de sus fuentes, sujetos a sus condiciones de acceso y uso.

## Limitaciones

- La polarización dual limita la identificación inequívoca de los mecanismos de dispersión.
- La referencia temática procede de interpretación visual, con incertidumbre en la separación entre manglar degradado y humedal herbáceo.
- Las diferencias de periodo, frecuencia de adquisición, polarización y versiones de producto limitan la comparación directa entre las bandas L y C.
- El desfase temporal y la diferencia de soporte espacial entre GEDI y NISAR condicionan la lectura de las relaciones estructurales.
- La validación espacial por bloques no sustituye una validación temática sobre una muestra independiente.

## Trabajo previo

Este estudio amplía el análisis de retrodispersión en bandas L y C de *Respuesta de la banda L a la inundación bajo dosel de manglar: comparación con banda C en la Ciénaga Grande de Santa Marta y Bahía de Málaga* (https://github.com/linaq11/CGSM-radar-banda-L, DOI: https://doi.org/10.5281/zenodo.23709974).

## Cómo citar

Quintero Fonseca, L. M. (2026). *Discriminación de estados estructurales del manglar en la Ciénaga Grande de Santa Marta mediante polarimetría dual-pol de NISAR en banda L: comparación con Sentinel-1, Sentinel-2 y AlphaEarth*. Universidad Nacional de Colombia. Véase también `CITATION.cff`.

## Licencia

El código se distribuye bajo licencia MIT (`LICENSE`). Los datos y productos de terceros conservan las condiciones de sus proveedores: NISAR (NASA ASF DAAC), Sentinel-1 y Sentinel-2 (Copernicus/ESA), AlphaEarth Foundations (Google DeepMind y Google Earth Engine), PlanetScope (Planet Labs), GEDI (NASA), cartografía institucional (Parques Nacionales Naturales de Colombia) y datos de campo (INVEMAR).
