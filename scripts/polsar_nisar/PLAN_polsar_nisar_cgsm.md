# Plan preregistrado: polarimetría dual-pol NISAR (H/α y DpRVI) en la Ciénaga Grande de Santa Marta

Fecha: 2026-10-22. Para el Informe 2 del curso Radar y LiDAR (entrega en más de un mes) y, por extensión, el capítulo 3 de la tesis. Escrito antes de bajar un solo producto. Reproduce el cuaderno `GSLC_Basic_PolSARtools_Colombia_Guaviare.html` (NISAR dual-pol GSLC, `polsartools`) en otra región de Colombia: la CGSM.

## 1. Pregunta

¿La descomposición dual-pol H/α y el índice DpRVI de NISAR en banda L separan los estados del manglar que la óptica y Sentinel-1 en banda C no separan a 10 m, en particular el bosque muerto con troncos en pie frente a la herbácea sin troncos?

## 2. Datos (verificados el 2026-10-22 con `asf_search`)

- NISAR L2 GSLC dual-pol (HH, HV; sufijo DHDH) sobre el AOI de la tesis: 24 productos entre 2025-10-29 y 2026-10-20, dos órbitas (path 11: 15 productos; path 119: 9). Mismas fechas y conteos en GCOV.
- Puntos de referencia: los 436 con fracción de copa e indicador de troncos muertos (`MUESTRA_2025/revision/fraccion_copa_resultado_20261022.csv`), etiquetas v1.1 y v1.3 de los 820, y la reserva de validación como límite de uso (ningún punto de la reserva).
- Sentinel-2 2025: compuestos seco y húmedo del cubo, para la comparación óptica del cuaderno.
- Escenas que se usan para los contrastes: las de 2025-10 a 2025-12 (más cercanas al año de las etiquetas), una por órbita; las demás solo para la serie.

## 3. Procesamiento (el del cuaderno, sin cambios de método)

1. Descarga de los productos GSLC de una fecha por órbita (Earthdata Login de Lina).
2. Matriz de covarianza C2 (HH, HV) por producto; filtro Lee refinado de 7 x 7.
3. Compuesto RGB dual-pol; descomposición H/α dual-pol (entropía H, ángulo α); DpRVI.
4. Subconjunto de alta resolución sobre el núcleo del manglar (bloque 450099, el de 132 puntos) y otro sobre Pajarales.
5. Remuestreo de H, α y DpRVI a la malla del cubo (10 m, EPSG:9377) para extraer valores en los puntos.

## 4. Contrastes preregistrados

Todos con los puntos fuera de la reserva, una sola fecha por órbita, valores extraídos en el píxel de 10 m y en la media de 3 x 3.

| # | Contraste | Grupos (regla declarada) | Estadístico | Qué refutaría la lectura |
|---|---|---|---|---|
| P1 (primario) | α separa bosque muerto con troncos de herbácea sin troncos | muerto = fracción < 20 e indicador troncos = sí; herbáceo = fracción < 20 e indicador = no (regla de `capitulo2_linea_de_corte.md`) | AUC de α (y de H) con IC bootstrap de 2.000 | AUC con IC que incluya 0,5, o menor que el de S1 en banda C (0,43 a 0,59) |
| P2 | DpRVI crece con la fracción de copa | seis cajas, punto medio | Spearman de DpRVI con el punto medio de caja, IC bootstrap; además RMSE de una regresión lineal por bloques | ρ con IC que incluya 0 |
| P3 | el mapa bosque / no bosque del cuaderno (umbral de DpRVI o de H/α) concuerda con manglar / no manglar de v1.1 | nivel 1: manglar = intacto + degradado; no manglar = humedal + otro | macro-F1 y exactitud por bloque; comparación con el 0,64 de la unión óptica | macro-F1 por debajo de 0,64 |
| P4 (sensibilidad) | P1 repetido con las dos órbitas por separado y con 3 x 3 | | mismas métricas | discrepancia de signo entre órbitas |

Corrección por multiplicidad: Holm sobre P1 a P3. P4 no cuenta.

### 4b. P4 concretado (preregistrado el 2026-10-24, antes de procesar)

Fechas: 2026-07-04 (trayectoria ascendente 119) y 2026-07-08 (descendente 11), cuatro días entre sí y misma estación (río alto), para que la diferencia sea de geometría y no de fenología. Se repiten P1, P2 y P3 en cada fecha con la misma regla y los mismos puntos. Expectativa declarada: misma dirección que en diciembre (bosque muerto con alfa, H y DpRVI menores que la herbácea; HH mayor) en las dos órbitas. Refutaría: AUC de alfa a lados opuestos de 0,5 entre órbitas, o IC del AUC de una órbita que incluya 0,5. Comparación secundaria, exploratoria: 8-jul frente a 4-dic y 16-dic (misma órbita 11) como efecto de estación. Se reporta en el informe tal como salga.

Resultado (2026-10-26, tras procesar las dos fechas): no refutado. AUC de alfa 0,66 [0,59; 0,73] en A119 y 0,62 [0,54; 0,69] en D11, misma dirección en los cinco descriptores, ningún IC de alfa, H o DpRVI incluye 0,5; P2 rho 0,55 en ambas, P3 macro-F1 0,58 y 0,56. Estación (exploratorio): AUC de alfa, H y DpRVI 0,04 a 0,05 menores en julio que en diciembre, IC solapados; umbral de Otsu del DpRVI 0,32 en diciembre y 0,40 a 0,41 en julio. Reportado en la sección 3.10 y en la Tabla 14 del informe.

### 4c. Tareas del Informe 2 pedidas en clase (diapositiva 50, 22-oct-2026), preregistradas el 2026-10-26 antes de calcular

**P5. Random Forest con las variables polarimétricas** (HH, HV, HH − HV en dB, H, alfa, DpRVI; píxel, y media 3 x 3 como sensibilidad), sobre los 880 puntos v1.3, con los mismos pliegues de 12 km y zona de exclusión de 2,6 km de la cadena de la tesis, 500 árboles, semilla 20261007, macro-F1 de seis clases fuera de pliegue.
- Brazos: radar solo (6 variables), unión óptica S2 + AlphaEarth (94), unión + radar (100). Fecha principal 16-dic-2025; 4-dic como sensibilidad; las dos fechas apiladas (12 variables) como tercera variante.
- Expectativa declarada: radar solo entre 0,30 y 0,45 de macro-F1 (muy por debajo del 0,56 de la unión óptica); unión + radar frente a unión, ganancia de 0,01 o menos, como ocurrió con Sentinel-1 (+0,005). Refutaría la lectura "el radar no añade información a 10 m": ganancia mayor de 0,02 con p de permutación por bloques menor de 0,05, o una mejora de F1 del par degradado / humedal mayor de 0,05.
- Falta de datos: los NaN de las variables ópticas se rellenan con la mediana de la columna (no por clase, para no filtrar la etiqueta).
- Resultado (2026-10-26): dentro de lo preregistrado. Radar solo 0,34 a 0,36; unión + radar frente a unión entre −0,004 y +0,010 con p > 0,48 (McNemar p >= 0,50); degradado / humedal no mejoran más de 0,015. Reportado en la sección 3.10 y en la Tabla 15 del informe; P6 a P8 quedan en el trabajo futuro del informe como pendientes preregistrados.
**P6. Detección de cambio entre dos fechas** con el log-cociente de HV (16-dic frente a 4-dic de 2025, y julio frente a diciembre cuando esté procesado): se preregistrará aparte cuando se defina qué cambio real se espera detectar (candidato: el avance de Hydrilla en la planicie, verificado por Salzwedel et al. 2026).
**P7. Comparación GSLC frente a GCOV** en los 880 puntos (sigma cero de GCOV ya extraído para el informe 1 de radar frente a C11/C22 del GSLC): correlación y sesgo por clase; se preregistra cuando se elija la fecha común.
**P8. Coherencia a 12 días** (par 4-dic / 16-dic): el recorte conserva la fase compleja y las mallas son idénticas. Preregistrada el 2026-10-30 en `AVANCE TESIS/CONDICION/PREREGISTRO_coherencia_trayectoria.md`, con par de julio como sensibilidad. Resultado: no pasa la regla (AUC 0,75 y superar a DpRVI). Muerto frente a herbácea: HH 7 x 7 0,713 en diciembre y 0,627 en julio, frente a DpRVI 0,706; misma dirección en los dos pares.

**P10. Manglar intacto frente a la clase unida (degradado + humedal, v1.1), 2026-10-30.** AUC de DpRVI, H, alfa, HH y HV en media 3 x 3, IC bootstrap por bloques, en las cuatro fechas (`polsar_nisar/08_p10_intacto_unida.py`). Declaración: el valor de diciembre ya se había visto al preparar P8 y P10 se definió después, de modo que es análisis posterior; las dos fechas de julio funcionan como confirmación. Resultado: DpRVI 0,826 a 0,842, H igual, alfa 0,799 a 0,828, HH 0,595 a 0,619 y HV 0,589 a 0,636.

### 4d. P9: PlanetScope del 16 de diciembre frente a NISAR del mismo día (preregistrado el 2026-10-28, antes de calcular)

Pregunta. ¿El DpRVI (y H, alfa) de NISAR del 16-dic-2025 sigue mejor la cobertura de copa observada el mismo día a 3 m en PlanetScope que la fracción de copa interpretada en la muestra, que es de otra fecha? Cierra el cabo de P2: la rho de 0,55 podía estar limitada por el radar o por la referencia desfasada.

Datos. `planet_puntos_20251216.csv` (880 puntos, escena, clear de udm2, medias 3 x 3 a 3 m, NDVI 3 x 3), escenas SR a 3 m del pedido 5c903e33, `polsar_puntos_20251216_P011.csv`. Solo puntos con clear = 1 (705).

Referencias ópticas del mismo día: (a) NDVI de Planet en 3 x 3 (9 m); (b) proxy de copa: fracción de píxeles de 3 m con NDVI > 0,5 en la ventana 3 x 3, con 0,4 y 0,6 como sensibilidad.

Estadísticos. Spearman con IC bootstrap (2.000, semilla 20261028) de DpRVI (primaria), H y alfa frente a (a), (b) y a la fracción de copa interpretada (punto medio de caja, como en P2); diferencia pareada rho(Planet) − rho(interpretada) sobre los mismos puntos con IC bootstrap. Píxel como principal, 3 x 3 como sensibilidad. Medianas por clase v1.3 de NDVI, proxy de copa y DpRVI.

Regla de lectura. Si la diferencia pareada rho(Planet) − rho(interpretada) para DpRVI es mayor de 0,05 con IC que excluye 0, la referencia desfasada era el límite de P2 y el radar sigue la copa del mismo día mejor de lo que P2 mostró. Si la diferencia es menor de 0,05 o su IC incluye 0, el límite está en el radar: el DpRVI ordena la copa pero no la estima, con cualquier referencia. Se reporta tal como salga en la sección 3.10 y la tarea de Planet deja de ser futuro. Script `07_planet_nisar.py`.

Resultado (2026-10-28): límite en el radar. Sobre los 341 puntos interpretados y despejados, DpRVI frente a NDVI Planet del mismo día rho 0,604, frente a fracción interpretada 0,558; diferencia pareada 0,046 [−0,020; 0,114], IC incluye 0. H y alfa igual. Proxy de copa a 3 m con NDVI > 0,5 saturado (mediana 1,0 en vegetación), rho 0,318: descartado. Sobre los 705 puntos de todas las clases la relación se invierte (rho −0,191) por el agua (NDVI bajo, DpRVI alto). Reportado en 3.10; Planet sale del trabajo futuro.

### 4e. P5b: P5 en cinco clases y con Sentinel-1 como brazo (preregistrado el 2026-11-19, antes de calcular)

Motivo, independiente de los resultados de radar. La prueba de repetibilidad de la lectura dio un acuerdo de clase de 0,525 y kappa 0,40, y el director aprobó el 2026-11-18 unir manglar degradado y humedal herbáceo en una clase abierta para la tesis. Además, el título propuesto para el Informe 2 compara con Sentinel-1, comparación que el informe todavía no hace de forma directa.

Diseño. Igual a P5 en todo lo demás: 880 puntos con etiquetas v1.3, pliegues de 12 km, búfer de 2,6 km, Random Forest de `40_ablacion_entradas` (500 árboles, misma semilla), permutación pareada por bloques con 5.000 repeticiones y semilla 20261026. Cambia la leyenda, a cinco clases (agua, abierto, manglar intacto, otro, vegetación flotante). Variante principal: NISAR del 16-dic-2025 por píxel. Sensibilidades: 4-dic, las dos fechas, media 3 x 3, y etiquetas v1.1 de los mismos 880 puntos (`clase_final_v11` de `etiquetas_2025_ampliada3.csv`).

Brazos: NISAR solo (6 variables), Sentinel-1 solo (las 14 variables por píxel de `informe2_ampliada/24_s1_entrada.py`: medianas seca y húmeda de VV, VH y VH − VV, y mínimo, máximo, amplitud y desviación anual de VV y VH, del cubo S1 de 2025), unión óptica (94), unión + NISAR, unión + Sentinel-1 y unión + NISAR + Sentinel-1. Los 60 puntos de la tercera ronda que no tienen Sentinel-1 se extraen del mismo cubo con el mismo código antes de calcular; los NaN se rellenan con la mediana de la columna, no por clase.

Contrastes, con Holm sobre los tres en la variante principal: (a) NISAR solo − Sentinel-1 solo; (b) unión + NISAR − unión; (c) unión + Sentinel-1 − unión. Se reporta la F1 por clase, en especial manglar intacto y abierto.

Expectativa declarada. NISAR solo y Sentinel-1 solo por debajo de la unión óptica; (b) y (c) de 0,01 o menos, como en P5 y en la extensión de Sentinel-1 del Informe 2 de PRA. Para (a) no hay expectativa de dirección. Regla: el radar añade información a 10 m si (b) o (c) pasan de +0,02 con p de Holm menor de 0,05; la banda L supera a la C como entrada sola si (a) pasa de +0,02 con p de Holm menor de 0,05, y la C supera a la L con la regla simétrica. Script `polsar_nisar/19_rf_cinco_clases_s1.py`.

P3b, misma fecha de preregistro. P3 con la leyenda de cinco clases: el umbral de Otsu sobre DpRVI, sin cambios de método, separa manglar (solo intacto) de no manglar (abierto + otro), con etiquetas v1.1 y agua y vegetación flotante fuera, como en P3. Referencia óptica: el mismo contraste binario con las predicciones fuera de pliegue del Random Forest de la unión en cinco clases (v1.1, los mismos puntos). Fechas: 16-dic (principal) y 4-dic, píxel y media 3 x 3. Se reporta la macro-F1 binaria y los cuartiles por bloque, sin prueba, como P3. Script `polsar_nisar/20_p3_cinco_clases.py`.

Resultado P5b (2026-11-19, `rf_5c_s1_resultados.csv`, `rf_5c_s1_contrastes.csv`, `rf_5c_s1_f1_clases.csv`). Principal: NISAR 0,448, Sentinel-1 0,525, unión 0,662, unión + NISAR 0,655, unión + Sentinel-1 0,657, unión + ambos 0,657. (a) NISAR − Sentinel-1 −0,077 (p 0,038, p de Holm 0,114): por la regla no se afirma que la C supere a la L, aunque las cuatro sensibilidades van en la misma dirección (−0,08 a −0,11, p de 0,002 a 0,081). (b) −0,008 (p de Holm 0,94) y (c) −0,005 (0,94): el radar no añade a la óptica, como se esperaba. F1 por clase, descriptivo: NISAR mejor en abierto (0,624 frente a 0,577) y peor en vegetación flotante (0,251 frente a 0,539) y agua (0,696 frente a 0,789).

Resultado P3b (`p3_cinco_clases.csv`). Otsu sobre DpRVI, manglar intacto frente a abierto + otro: macro-F1 0,653 (16-dic, píxel), 0,644 (3 x 3), 0,676 y 0,665 (4-dic); referencia óptica 0,813. En seis clases P3 daba 0,55 a 0,57 frente a 0,65.

### 4f. P11: NISAR frente a la altura de dosel GEDI

Preregistro y resultado en `polsar_nisar/PREREGISTRO_nisar_gedi_altura.md`; resultado del 2026-11-19 en `nisar_gedi_resultado.txt`: Sentinel-2 R² por bloques 0,363, NISAR −0,083, Sentinel-1 −0,106, Sentinel-2 + NISAR 0,362; rho de Spearman de las seis variables NISAR con rh98 entre −0,05 y 0,03, todos los IC con cero. Contrapruebas superadas.

### 4g. P6 y P7 (preregistrados el 2026-11-23, antes de calcular)

Lo único consultado antes de escribir esto: los nombres de las columnas de `polsar_puntos_*.csv`, el conteo de clases v1.1 de los 880 puntos (agua 217, manglar intacto 179, vegetación flotante 140, humedal herbáceo 139, manglar degradado 137, otro 68) y la estructura de los HDF5 GCOV y GSLC (capas, malla y factor `rtcGammaToSigmaFactor`). Ningún valor de retrodispersión se miró.

**P6. Log-cociente de HV entre fechas de la misma trayectoria.** Cambio real que se espera detectar: el movimiento y crecimiento de la vegetación flotante en la planicie, la única cobertura de la leyenda que puede cambiar de sitio en 12 días; el manglar intacto sirve de control estable. La muestra no registra el cambio punto a punto, de modo que la prueba mide si el log-cociente responde más donde la cobertura es móvil, no valida un mapa de cambio.

Datos. C22 (HV en dB, 2 x 2 looks y Lee refinado 7 x 7, malla de 10 m) en los 880 puntos, de `polsar_puntos_<fecha>_P011.csv`. Par principal: 16-dic menos 4-dic de 2025 (12 días). LR = HV(fecha 2) − HV(fecha 1), centrado restando la mediana de LR de los 880 puntos, para quitar una diferencia de calibración entre fechas sin usar la clase de control; |LR| es el estadístico. Etiquetas v1.1 (`clase_final_v11`), como P5b.

Prueba principal. AUC de |LR| para vegetación flotante (140) frente a manglar intacto (179), con IC bootstrap de 2.000 remuestreos de puntos (semilla 20261123). Regla: si el AUC es de 0,65 o más y el límite inferior del IC supera 0,5, el log-cociente a 12 días señala la cobertura móvil; si el AUC es menor de 0,55 o el IC incluye 0,5, no la separa del ruido; entre ambos, señal débil. Expectativa declarada: AUC entre 0,60 y 0,75.

Sensibilidades, sin regla propia: sin centrar; con C22_3x3; IC bootstrap por bloques de 12 km; flotante frente a agua (el agua está cerca del piso de ruido en HV); fracción de puntos de cada clase con |LR| sobre el percentil 95 del manglar intacto (5 % esperado en el control). Descriptivo: el par estacional 8-jul-2026 menos 16-dic-2025 (misma trayectoria 11), con la mediana de LR con signo por clase, sin prueba. Script `polsar_nisar/26_p6_log_cociente_hv.py`.

**P7. GSLC frente a GCOV de la misma adquisición.** Fechas: 16-dic-2025 (principal) y 4-dic-2025 (sensibilidad), trayectoria 11, frame 83; el GCOV y el GSLC salen del mismo dato, de modo que toda diferencia es de procesamiento.

Datos. GCOV: HHHH y HVHV (gamma cero con RTC, lineal) de `NISAR_AOI_<fecha>_083_4.h5`, y sigma cero = gamma cero por `rtcGammaToSigmaFactor`; se remuestrean por bilineal a la malla del cubo (10 m, EPSG:9377, la misma referencia de `02_procesar_polsar.py`), se pasan a dB y se extraen en los 880 puntos, en píxel y media 3 x 3. GSLC: C11 y C22 de `polsar_puntos_<fecha>_P011.csv`. El GSLC lleva Lee 7 x 7 y el GCOV no; por eso la comparación principal es en 3 x 3 y el píxel queda como sensibilidad.

Estadísticos. Para HH y HV, en todos los puntos y por clase v1.1: rho de Spearman y sesgo mediano GCOV − GSLC en dB, con sigma cero (principal) y gamma cero. Regla: los productos son intercambiables para los contrastes del informe si rho es de 0,85 o más en HH y en HV y el rango de los sesgos medianos entre las seis clases no pasa de 1 dB; no lo son si rho es menor de 0,75 o el rango pasa de 1,5 dB; entre ambos, intercambiables con reserva. El valor absoluto del sesgo se reporta y se explica por la convención radiométrica de cada producto, sin regla. Descriptivo: AUC de HV para manglar intacto frente a abierto (degradado + herbáceo) con cada producto. Script `polsar_nisar/27_p7_gslc_gcov.py`.

Contrapruebas antes de reportar: el AUC de P6 con las etiquetas barajadas debe quedar cerca de 0,5, y el rho de P7 con los valores del GCOV barajados entre puntos debe caer cerca de 0. Para P7 se comprueba además que el script lee el GCOV de la fecha pedida (se imprime el atributo `origen` del archivo).

Resultado P6 (2026-11-23, `p6_resultado.txt`, `p6_log_cociente_hv.csv`, `p6_log_cociente_hv_clases.csv`): señal débil. AUC flotante frente a intacto 0,609 [0,543; 0,670]; sin centrar 0,594, 3 x 3 0,603, IC por bloques (23) 0,549 a 0,652. Flotante frente a agua 0,512 [0,450; 0,573]. Contraprueba con etiquetas barajadas 0,499. Fracción sobre el percentil 95 del intacto (1,29 dB): flotante 20 %, agua 12 %, intacto 5 %. Exploratorio, posterior a ver el resultado: HV medio de las dos fechas −23,3 dB en flotante, −25,0 en agua y −15,8 en intacto, de modo que la señal no se puede atribuir al movimiento antes que al bajo nivel de retrodispersión. Par estacional: LR positivo en todas las clases (+0,63 a +1,39 dB), confundido con el cambio de versión del producto (X05009 frente a P05023).

Resultado P7 (2026-11-23, `p7_resultado.txt`, `p7_gslc_gcov.csv`, `p7_gslc_gcov_clases.csv`): intercambiables en las dos fechas. 3 x 3, sigma cero: rho HH 0,973 y 0,975, HV 0,963 y 0,968; rango de sesgos entre clases 0,26 a 0,34 dB. Sesgo GCOV − GSLC: sigma cero −1,21 a −1,56 dB, gamma cero +0,05 a +0,12 (HH) y −0,24 a −0,25 (HV). Contraprueba: rho barajado entre −0,045 y 0,04. AUC de HV intacto frente a abierto: GSLC 0,635 y 0,631, GCOV 0,624 y 0,618.

Revisión del Auditor (2026-11-23) y cambios. (1) P6: en un análisis exploratorio, todas las clases superan al intacto en |LR| (AUC de 0,57 a 0,61; columna `auc_vs_intacto_exploratorio` de `p6_log_cociente_hv_clases.csv`), y el herbáceo y el degradado lo hacen con un HV casi igual al del intacto. La lectura pasa a ser que la prueba mide la estabilidad del intacto, no el movimiento de la flotante. (2) P7 se extendió a julio como sensibilidad posterior, no preregistrada (`27_p7_gslc_gcov.py julio`, `p7_resultado_julio.txt`): 8-jul D083 y 4-jul A007 (P119), versión P05023, intercambiables, con rho de 0,959 a 0,967 y rango de 0,15 a 0,36 dB. (3) Lo del término cruzado se limita a los recortes usados. (4) El rho barajado en diciembre va de −0,04 a 0,04 (antes se escribió −0,045). (5) El preregistro 4g se escribió antes de correr los scripts, pero en este archivo y sin una copia fechada aparte, de modo que el disco no lo puede demostrar.

### 4h. P5c: serie de NISAR frente a la serie de Sentinel-1 (preregistrado el 2026-11-23, antes de calcular)

Motivo. En P5b, NISAR entró con una fecha y Sentinel-1 con estadísticos de 12 meses, de modo que la diferencia de −0,077 mezcla banda y número de fechas. P7 mostró que las intensidades del GCOV equivalen a las del GSLC, así que la serie se arma con los GCOV ya recortados, sin reprocesar GSLC.

Datos. GCOV de la trayectoria descendente 11, frame 83, en `D:\TESIS_DATACUBE\NISAR`: 14 fechas (2025-10-29, 11-22, 12-04, 12-16, 12-28, 2026-01-09, 06-26, 07-08, 07-20, 08-13, 08-25, 09-06, 09-18, 09-30). HH y HV en gamma cero, remuestreados a la malla del cubo y extraídos en los 880 puntos como en `27_p7_gslc_gcov.py`, en dB, píxel (principal) y 3 x 3 (sensibilidad). Variables, las 14 de Sentinel-1 con la misma definición: medianas de época seca y húmeda de HH, HV y HV − HH, y mínimo, máximo, amplitud y desviación de HH y HV sobre las 14 fechas. Como NISAR no tiene enero a marzo completos, seca = 16-dic, 28-dic y 9-ene; húmeda = las fechas de septiembre a noviembre (06-sep, 18-sep, 30-sep, 29-oct y 22-nov). Diferencias declaradas: NISAR cubre oct-2025 a sep-2026 con un hueco de febrero a mayo, Sentinel-1 cubre el año calendario 2025 con compuestos mensuales, y las fechas de 2025 y 2026 son de versiones distintas del producto.

Diseño. Igual que P5b: 880 puntos, cinco clases v1.3 (principal) y v1.1 (sensibilidad), pliegues de 12 km, búfer de 2,6 km, Random Forest de `40_ablacion_entradas`, permutación pareada por bloques de 5.000 con semilla 20261026. Brazos: nisar_serie (14), s1 (14), nisar_1fecha (las 6 variables del 16-dic de P5b), union (94), union + nisar_serie.

Contrastes con Holm sobre los tres en la variante principal: (a) nisar_serie − s1; (d) nisar_serie − nisar_1fecha; (b) union + nisar_serie − union. Regla, la de P5b: una diferencia mayor de +0,02 con p de Holm menor de 0,05 cuenta como mejora, y la simétrica como empeoramiento. Expectativa declarada: (d) positiva y mayor de 0,02; (b) de 0,01 o menos; para (a) sin dirección. Si (a) sigue siendo negativa con la serie, la ventaja de Sentinel-1 en P5b no se explica por el número de fechas. Contraprueba: con las etiquetas barajadas dentro de los bloques, nisar_serie debe caer cerca del azar (macro-F1 de unos 0,2). Script `polsar_nisar/28_p5c_serie_nisar.py`.

### 4i. P6b: log-cociente de HV frente a un cambio observado (preregistrado el 2026-11-23, antes de calcular)

Motivo. P6 evaluó el log-cociente contra la clase, no contra un cambio registrado, y la revisión mostró que mide sobre todo la estabilidad del manglar intacto. Lo único consultado antes de escribir esto: la lista de escenas de Sentinel-2 SR entre el 25-nov y el 28-dic de 2025 y la fracción de puntos de agua, flotante e intacto con SCL despejado en cada una. Ningún NDVI se miró.

Cambio observado. NDVI de Sentinel-2 SR (B8, B4) en media de 3 x 3 a 10 m, del 6-dic-2025 (dos días después de la primera fecha de NISAR) y del 16-dic-2025 (el mismo día de la segunda); |ΔNDVI| = |NDVI(16-dic) − NDVI(6-dic)|. Un punto entra solo si su píxel tiene SCL 4 a 7 en las dos fechas. Población: puntos de agua y vegetación flotante (v1.1), las clases donde la cubierta puede aparecer o desaparecer. Radar: |LR| centrado de P6 (C22, píxel), sin cambios.

Prueba principal. rho de Spearman entre |LR| y |ΔNDVI|, con IC por remuestreo de bloques de 12 km (2.000, semilla 20261123). Regla: si rho es de 0,30 o más con IC que excluye 0, el log-cociente sigue el cambio observado; si rho es menor de 0,10 o el IC incluye 0, no lo sigue; entre ambos, señal débil. Expectativa declarada: rho entre 0,10 y 0,30. Secundaria, sin regla: AUC de |LR| para puntos con |ΔNDVI| mayor de 0,20 frente a puntos con |ΔNDVI| menor de 0,05. Sensibilidades: 3-dic en lugar de 6-dic (un día antes de NISAR, menos puntos despejados); C22_3x3; solo vegetación flotante. Contraprueba: |ΔNDVI| barajado entre puntos, rho cerca de 0. Limitaciones declaradas: dos días de desfase en la primera fecha; |ΔNDVI| sobre agua también recoge turbidez y brillo solar. Script `polsar_nisar/29_p6b_cambio_observado.py`.

### 4j. Chequeo de campo independiente con las estaciones de INVEMAR (preregistrado el 2026-11-23, antes de calcular)

Motivo. Todas las pruebas usan los mismos 880 puntos interpretados y la reserva de validación de la tesis no se toca. La única referencia de campo disponible que no viene de la interpretación son las 16 estaciones de monitoreo de INVEMAR (`invemar_arboles_cgsm.csv`, GBIF c1946c8c), en seis sitios (Caño Palos, Costa Verde, Isla Boquerón, Punta Cerro, Punta Chino y Sevilla), todas bosque de manglar medido en 2015 o 2017, con 80 % o más de árboles vivos. Lo único consultado antes de escribir esto: el resumen por estación (año, número de árboles, árboles no vivos y percentil 90 de la altura). Ningún valor de radar ni del mapa se miró en las estaciones.

Prueba, descriptiva y sin regla de decisión: con n de 16 estaciones agrupadas en 6 sitios no hay potencia para una prueba. DpRVI en media de 3 x 3 en la coordenada de cada estación, 16-dic (principal) y 4-dic, clasificado con el umbral de Otsu de P3b de esa fecha y escala (`p3_cinco_clases.csv`). Se reporta cuántas estaciones y cuántos sitios quedan del lado manglar, frente a la proporción de puntos de manglar intacto de la muestra que quedan del mismo lado (recall del intacto con ese umbral). Como contexto, la clase del mapa de coberturas 2025 de la tesis en cada estación. Expectativa declarada: 12 o más de 16 del lado manglar. Menos indicaría que el corte aprendido con la interpretación no se transfiere a rodales de campo, o que los rodales cambiaron desde 2015-2017; el chequeo no separa las dos. Script `polsar_nisar/30_invemar_campo_dprvi.py`.

Resultado P5c (2026-11-23, `p5c_resultado.txt`, `p5c_resultados.csv`, `p5c_contrastes.csv`, `p5c_f1_clases.csv`, `p5c_gcov_puntos.csv`): sin diferencias por la regla. Principal: nisar_serie 0,483, s1 0,525, nisar_1fecha 0,448, union 0,662, union + nisar_serie 0,648. (a) −0,042 (p 0,044, Holm 0,108); (d) +0,035 (p 0,288, Holm 0,288; McNemar 135 frente a 89, p 0,003); (b) −0,015 (p 0,036, Holm 0,108). 3 x 3: 0,480, (a) −0,045, (d) +0,061 (p 0,150). v1.1: 0,502, (a) −0,039, (d) +0,056 (p 0,062). Contraprueba con etiquetas barajadas dentro de bloques: 0,23. Las 14 fechas leídas con su `origen` impreso y sin valores faltantes. Expectativa (d) mayor de 0,02: se cumple en dirección y tamaño, no en significación.

Resultado P6b (2026-11-23, `p6b_resultado.txt`, `p6b_resultados.csv`, `p6b_ndvi_puntos.csv`): no lo sigue. 147 puntos de agua y flotante despejados en las dos fechas, en 11 bloques; rho −0,181 [−0,280; 0,067]; AUC cambio (> 0,20, 30 puntos) frente a estable (< 0,05, 53) 0,401. Sensibilidades: 3-dic rho −0,010 (69 puntos), 3 x 3 −0,166, solo flotante −0,013 (75). Contraprueba: rho barajado −0,040. Control de lectura: medianas de NDVI por clase con sentido (intacto 0,84 a 0,85, agua 0,26 a 0,29, flotante 0,71 y 0,63).

Resultado INVEMAR (2026-11-23, `invemar_campo_dprvi.txt`, `invemar_campo_dprvi.csv`): 14 de 16 estaciones del lado manglar con el umbral de P3b el 16-dic en 3 x 3 (13 en píxel; 14 y 14 el 4-dic), dentro de lo esperado; recall del intacto de la muestra con el mismo umbral 0,86 a 0,90. Sitios con mayoría del lado manglar: 5 o 6 de 6. Mapa 2025: 15 intacto y 1 degradado. Las dos estaciones bajo el umbral el 16-dic son de Costa Verde y Caño Palos-2.

Revisión del Auditor (2026-11-23), correcciones al informe sin cambiar los cálculos: (1) las 16 filas son 16 parcelas (coordenadas) de 15 estaciones; Costa Verde-1 tiene dos, y una tiene 74 % de árboles vivos, no 80 % o más como dice el preregistro; (2) el preregistro no definía "sitio del lado manglar": con mayoría estricta son 4 de 6 el 16-dic y 5 el 4-dic (el script contaba empates; ahora da las dos columnas); (3) P5c: McNemar de (d) significativo (p 0,003), reportado; ventana seca distinta de Sentinel-1 y mezcla de versiones X05009/P05023 declaradas; "se redujo a la mitad" y "explica parte" rebajadas; (4) P6b: alcance limitado a la fuerza fijada.

### 4k. P12b: P12 con disparos GEDI L2B cercanos en fecha (preregistrado el 2026-11-23, antes de calcular)

Motivo. En P12 los disparos (2024 a junio de 2025, v002) precedían entre 6 y 19 meses al radar de diciembre de 2025, y el DpRVI no alcanzó el umbral con la cobertura (rho 0,119). P12b separa el desfase temporal del resto. Lo único consultado antes de escribir esto: la lista de gránulos L2B que tocan la caja de la CGSM después del 27-jun-2025 (12, versión 003, de julio de 2025 a enero de 2026, 8,23 GB). Ningún disparo se ha leído.

Diseño. El de P12 sin cambios (`PREREGISTRO_dprvi_gedi_cover.md`): filtros `l2b_quality_flag` 1, `degrade_flag` 0, `sensitivity` ≥ 0,95, `cover`, `pai` y `rh100` válidos, |`elev_lowestmode` − `digital_elevation_model`| < 50 m; disparos dentro del polígono del AOI; clase del mapa v1.1; DpRVI del 16-dic-2025 en píxel (principal) y 3 x 3; rho de Spearman con `cover`, `pai` y `rh100` y diferencias, IC por remuestreo pareado de bloques de 12 km (2.000, semilla 42); conjunto principal herbácea, degradado e intacto, secundario solo manglar. Contrapruebas de P12: el lector reproduce el DpRVI de los 880 puntos (< 1e-4) y con `cover` barajado |rho| < 0,05. Si un nombre de variable cambió en la versión 003 se usa su equivalente y se declara.

Datos y variantes. Principal: todos los disparos de los 12 gránulos v003 (desfase de 1 a 5 meses). Sensibilidad: solo los de 60 días o menos del 16-dic-2025. Si el principal tiene menos de 300 disparos o menos de 8 bloques, se declara no evaluable, como en P11s.

Regla, la de P12: el DpRVI sigue la cobertura si rho(cover) ≥ 0,30 con IC que excluye 0. Lectura del contraste con P12: si P12b la cumple, el desfase explicaba el resultado de P12; si no, el límite no está en la fecha de los disparos. Expectativa declarada: rho(cover) entre 0,10 y 0,30, sin cumplir la regla. Diferencia declarada: la versión 003 del producto frente a la 002 de P12. Script `polsar_nisar/31_p12b_gedi_cercano.py`.

Resultado P12b (2026-11-23, `p12b_resultado.txt`, `p12b_resultados.csv`, `p12b_disparos.csv`): no evaluable por la regla fijada. 11.518 disparos en el AOI (2025-07-12 a 2026-01-24, 7 de los 12 gránulos con disparos); tras calidad rel3 quedan 771, tras degrade 457, tras sensibilidad ≥ 0,95 quedan 151; 116 en herbácea, degradado e intacto, en 4 bloques (mínimo fijado: 300 y 8). Desfase al radar: mediana −46 días (−134 a −40). Equivalencias de la versión 003, declaradas: coordenadas, elevaciones y DEM en la raíz del haz; `l2b_quality_flag_rel3`; rh100 = `elev_highestreturn` − `elev_lowestmode`, que en un gránulo v002 reproduce `rh100` con diferencia mediana de 0,009 m (41.097 disparos). Contrapruebas: lector del DpRVI 3,0e-8; cover barajado −0,027. La regla se aplicó con rel3; el preregistro no fijaba cuál de las dos banderas de la v003. Sensibilidad posterior a la revisión, sin cambiar el veredicto: rel2 253 disparos en 6 bloques, sin bandera 267 en 6 (en `p12b_resultado.txt`).

## 5. Lo que ya se sabe y acota la expectativa

- Sentinel-1 banda C mensual a 10 m no separa humedal de degradado (AUC 0,43 a 0,59, 2026-10-22).
- En banda L (ALOS-2, informe de radar) el manglar se separa del bosque y la deriva 2017-2025 es de recuperación del manglar.
- La polarimetría dual-pol no tiene la fase cruzada completa (no hay HV·VV*): H/α dual-pol distingue menos mecanismos que la quad-pol. Se declara.
- Las fechas NISAR (oct 2025 en adelante) no coinciden con la imagen de Google con que se etiquetó la fracción (fecha desconocida); se declara como limitación.

## 6. Entregables para el Informe 2 de radar

- Sección "Reproducción del flujo PolSAR dual-pol de NISAR en la CGSM": figuras del cuaderno (RGB, H/α, DpRVI, plano H/α) sobre el núcleo del manglar y Pajarales.
- Tabla con P1 a P4 y sus intervalos.
- Comparación con Sentinel-2 como en el cuaderno (sección 9), usando las clases v1.1 en vez de un mapa bosque/no bosque.
- Scripts en `RADAR/polsar_nisar/` y copia en el repositorio `cgsm-radar-banda-L`.

## 6b. Desviación declarada de herramienta (2026-10-22)

`polsartools` no se instala en el Python 3.14 del equipo (no hay rueda precompilada y la compilación desde fuente falla; tampoco hay enlaces GDAL `osgeo`). Las operaciones del cuaderno se reimplementan en NumPy y rasterio con las mismas ecuaciones: C2 = [[<|HH|²>, <HH·HV*>], [<HV·HH*>, <|HV|²>]]; filtro Lee refinado 7 x 7 (o boxcar 7 x 7 como sensibilidad); autovalores λ1 ≥ λ2 de C2, p_i = λ_i / (λ1 + λ2), H = −Σ p_i log2 p_i, α = Σ p_i α_i con α_i = arccos(|e_i1|) de los autovectores; DpRVI = 1 − m·β con m = √(1 − 4·det(C2)/tr(C2)²) y β = λ1/(λ1 + λ2) (Mandal et al., 2020). Se verifica contra una tesela del cuaderno de Guaviare si se consigue su producto; si no, contra los rangos de valores que el cuaderno reporta.

**Retirada el 2026-10-23.** polsartools 0.13 se instaló en un entorno aparte de Python 3.12 (`C:\LINA\TOOLS\polsar_env`, uv) con GDAL 3.13.3; el procesamiento se hizo con la biblioteca del cuaderno, sin reimplementación. Diferencias que sí quedan: recorte remoto a la AOI en lugar de descarga completa, y 2 x 2 looks (10 m) en lugar de los del cuaderno.

## 7. Costo (corregido el 2026-10-22 con el catálogo real, `RADAR/nisar_gslc_cgsm_catalogo_20261022.csv`)

- Cada producto GSLC pesa 24 a 26 GB (frame completo). No se descargan enteros: se recorta el AOI de forma remota con `earthaccess` + `fsspec` + `h5py`, como ya se hizo con los GCOV (`18_nisar_recorte_remoto.py`), y se escribe un HDF5 recortado con la misma estructura de grupos para que `import_nisar_gslc` lo lea sin cambios. Disco: D: con 442 GB libres.
- Fechas disponibles: path 11 (descendente, frame 83) desde 2025-10-29 cada 12 días hasta 2026-01-09 y de 2026-06-26 a 2026-10-12; path 119 (ascendente, frame 7) solo desde 2026-06-22. Para los contrastes P1 a P3: path 11 de 2025-12-04 (época húmeda tardía) y 2025-12-16. Para P4 (sensibilidad por órbita): path 119 de 2026-07-04 frente a path 11 de 2026-07-08, misma semana. Versiones: las de 2025 traen CRID X0500 (sin P) y las de 2026 P05023; se usa la más reciente de cada fecha, como en el cuaderno.
- Entorno: `C:\LINA\TOOLS\polsar_env` (Python 3.12 con uv): polsartools 0.13, GDAL 3.13.3 (rueda de geospatial-wheels), rasterio, asf_search 14.1, h5py. Orden de importación obligatorio: `h5py` antes que `osgeo` (si no, h5py falla al cargar su DLL).
- Cómputo: una tarde. Redacción: medio día. Antes de empezar: archivo `_netrc` de Earthdata de Lina y autorización de la aplicación ASF.

## 8. Lista de chequeo

Se aplica `AVANCE TESIS/LISTA_DE_CHEQUEO_antes_de_entregar.md` antes de reportar cualquier número.
