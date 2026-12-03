# Preregistro: altura GEDI frente a las parcelas de campo de INVEMAR en la CGSM

Escrito el 2026-11-19, antes de comparar ninguna altura. Chequeo descriptivo, sin prueba de hipótesis.

1. **Pregunta.** Las alturas RH98 de GEDI L2A sobre la CGSM caen dentro del rango de alturas de árboles medido en campo por INVEMAR en las estaciones más cercanas.
2. **Datos.** Árboles vivos (Estado = Vivo) del conjunto "Datos de monitoreo de la estructura de los manglares de la CGSM" (INVEMAR, GBIF c1946c8c-830f-4cd9-999d-b05f5b1fc968) dentro de la caja de la CGSM, agrupados por coordenada de estación. Disparos GEDI L2A versión 2 de las tablas vectoriales de Earth Engine con quality_flag = 1, degrade_flag = 0 y sensibilidad de al menos 0,95, a 100 m o menos de una estación.
3. **Referencia de campo.** Por estación, el percentil 90 de la altura de los árboles vivos, y el mínimo y el máximo. A cada disparo se le asigna la estación más cercana.
4. **Qué se reporta.** Número de disparos y de estaciones con disparo; para cada disparo, RH98 menos el percentil 90 de su estación; la mediana y el rango de esa diferencia; y cuántos RH98 caen entre el mínimo y el máximo de su estación. Se repite con los disparos a 50 m o menos.
5. **Alcance.** Con unos 15 disparos, uno solo con sensibilidad de al menos 0,98, no se compara 0,95 contra 0,98 ni se calcula ningún intervalo. Se reporta como contexto descriptivo, con tres limitaciones dichas de antemano: transectos de 100 × 10 m frente a huellas de 25 m, campo de 2015 y 2017 frente a GEDI desde 2019, y coordenadas de estación sin incertidumbre declarada.
