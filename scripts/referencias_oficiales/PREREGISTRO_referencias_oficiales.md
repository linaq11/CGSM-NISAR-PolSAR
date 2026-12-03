# Preregistro: etiquetas de la muestra frente a referencias oficiales (Corine de PNN e INVEMAR)

Fijado el 2026-11-23, antes de cruzar ninguna etiqueta con las capas. Lo único consultado antes: la lista de códigos y
leyendas de las capas en la caja de la CGSM, el número de puntos que caen dentro de cada capa (sin mirar sus clases) y las
definiciones de la leyenda Corine adaptada para Colombia en PNN, E2-MT-01 versión 2, anexo 1 (vigente desde 2024-10-22).
La equivalencia de clases la aprobó Lina el 2026-11-23, incluidas 421 y 333 en la clase abierta y "perturbación baja" de
INVEMAR como manglar intacto.

## Pregunta

¿Qué tanto coinciden las etiquetas de la muestra (interpretación visual de 2025) con dos referencias institucionales? Es
acuerdo con un mapa, no exactitud: el mapa tiene su propia escala, fecha y error, y un desacuerdo no dice quién se equivoca.

## Datos

- Etiquetas: `clase_final` (v1.3, principal) y `clase_final_v11` (sensibilidad) de `polsar_puntos_20251216_P011.csv`, con
  `borde_final`. Leyenda de cinco clases (degradado + herbáceo = abierto) para Corine; seis clases para INVEMAR.
- Corine Land Cover adaptada para Colombia, 1:100.000, de Parques Nacionales: periodo 2024 (principal, Landsat 9 de enero y
  marzo de 2024) y 2022 (sensibilidad). Solo cubre el SFF Ciénaga Grande de Santa Marta y el VP Isla de Salamanca.
- INVEMAR, Manglar 2018 (Sentinel-2), con condición del manglar; fuera de sus polígonos, no manglar.

## Equivalencias

Corine a cinco clases:
- manglar intacto: 31112 Bosque denso alto inundable.
- abierto: 31212 Bosque abierto alto inundable, 3133 Bosque fragmentado por degradación, 321121 y 321122 Herbazal denso
  inundable, 411 Zonas pantanosas, 421 Pantanos costeros, 333 Tierras desnudas y degradadas.
- agua: 511 Ríos, 521 Lagunas costeras, 522 Mares y océanos.
- vegetación flotante: 413 Vegetación acuática sobre cuerpos de agua.
- otro: 112, 231, 233, 242, 243, 244, 3131, 3132, 3221, 3222, 323, 331, y cualquier otro código.

INVEMAR 2018: intacto = "Bosque de manglar en buen estado" y "con grado de perturbación bajo"; degradado = "con grado de
perturbación moderado" o "alto" y todos los "Parches dispersos"; "por verificar" se excluye.

## Qué se reporta (descriptivo, sin regla de decisión)

1. Corine 2024, principal: puntos dentro de la capa, matriz de confusión, acuerdo global, kappa de Cohen y acuerdo por
   clase (proporción de los puntos de cada clase Corine con la misma etiqueta, y al revés). Sensibilidades: Corine 2022;
   etiquetas v1.1; solo puntos sin borde; sin las clases cuya definición coincide solo en parte (411, 421 y 333).
2. INVEMAR, extensión: en los 880 puntos, manglar (intacto o degradado en la etiqueta) frente a dentro de un polígono de
   manglar; acuerdo y kappa.
3. INVEMAR, condición: en los puntos dentro de un polígono con condición conocida y etiquetados como manglar, intacto
   frente a degradado; acuerdo y kappa. Sensibilidad: "perturbación baja" como degradado.

Expectativa declarada: Corine, acuerdo global entre 0,50 y 0,70 por la diferencia de escala (unidad mínima de 25 ha frente
a un píxel de 10 m); INVEMAR extensión, acuerdo de 0,80 o más; INVEMAR condición, sin expectativa.

## Límites dichos de antemano

- Corine 2024 y 2022 son de PNN con la metodología de IDEAM, no el mapa nacional de IDEAM, que no se encontró en vector.
- 31112 exige dosel de más de 15 m; buena parte del manglar de la CGSM es más bajo, de modo que la clase Corine se usa por
  lo que PNN mapeó en la CGSM, no por su umbral de altura. La leyenda tiene 311122 "Manglar denso alto", que PNN no usó aquí.
- 421 excluye explícitamente el mangle; 333 tiene menos del 30 % de vegetación y en la CGSM puede ser playón de manglar
  muerto o salar; 411 puede incluir cuerpos de agua con vegetación acuática menores de 25 ha.
- INVEMAR no publica en el servicio la definición de los grados de perturbación; la equivalencia es por el nombre.
- INVEMAR es de 2018 y la muestra de 2025.
- La reserva de validación de la tesis no se usa. Solo se reportan agregados, por la regla de cegamiento.

Script: `32_acuerdo_referencias_oficiales.py`, en esta carpeta.

## Desviaciones declaradas después de ver los resultados (2026-11-23)

1. El kappa se retira del reporte por sus limitaciones conocidas (Foody, 2020) y se reemplaza por el desacuerdo de cantidad
   y de asignación (Pontius y Millones, 2011), además del acuerdo global y por clase. El script sigue calculando el kappa
   (`kappa_no_reportado`) para que el cambio sea trazable.
2. La comparación con INVEMAR 2018 se retira del Informe 2 por el desfase de siete años con las etiquetas; se hará en la
   tesis frente a los mapas del mismo año. Sus resultados quedan en `acuerdo_referencias_oficiales.txt`.
3. 421 Pantanos costeros se mantiene en la clase abierta (humedal herbáceo), confirmado por Lina tras revisar la definición.
