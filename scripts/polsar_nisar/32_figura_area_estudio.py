"""Figura de área de estudio para el Informe 2 de radar (estilo artículo: sin título, leyenda fuera del mapa).

Capas: AOI de la tesis (AOI_tesis_CGSM_v1, 2.042 km²), manglar de Global Mangrove Watch v3 2020 (GEE),
ventana de detalle de 16 km de las Figuras de NISAR (centro 4827000 E, 2754000 N, EPSG:9377, como en
04_figuras_cuaderno.py), 880 puntos de la muestra de referencia (solo posición, sin clase) y 16 parcelas
de INVEMAR (invemar_campo_dprvi.csv). Fondo: Esri World Imagery. Recuadro: Colombia (FAO GAUL nivel 0, GEE).
Salida: ../fig_polsar_0_area.png
USO: python 32_figura_area_estudio.py
"""
from pathlib import Path

import contextily as cx
import ee
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from shapely.geometry import box, shape

HERE = Path(__file__).resolve().parent
TESIS = HERE.parents[1] / "AVANCE TESIS"
OUT = HERE.parent / "fig_polsar_0_area.png"

ee.Initialize(project="basic-buttress-338101")

aoi = gpd.read_file(TESIS / "AOI" / "AOI_tesis_CGSM_v1.geojson").to_crs(4326)
pts = pd.read_csv(TESIS / "MUESTRA_2025" / "etiquetas_2025_ampliada3.csv", usecols=["id", "lon", "lat"])
inv = pd.read_csv(HERE / "invemar_campo_dprvi.csv", usecols=["estacion", "lon", "lat"])
cx_, cy_ = 4827000, 2754000
ventana = gpd.GeoSeries([box(cx_ - 8000, cy_ - 8000, cx_ + 8000, cy_ + 8000)], crs=9377).to_crs(4326)
print("leído:", len(pts), "puntos;", len(inv), "parcelas INVEMAR; AOI km2 =",
      round(aoi.to_crs(9377).area.sum() / 1e6, 1))

# Extensión del mapa: AOI con margen
x0, y0, x1, y1 = aoi.total_bounds
pad = 0.03
ext = [x0 - pad, x1 + pad, y0 - pad, y1 + pad]

# Manglar GMW v3 2020 como máscara raster (~30 m) sobre la extensión
gmw = (ee.ImageCollection("projects/sat-io/open-datasets/GMW/extent/GMW_V3")
       .filterDate("2020-01-01", "2021-01-01").mosaic().gt(0).unmask(0).rename("m"))
w = int(round((ext[1] - ext[0]) / 0.0003))
h = int(round((ext[3] - ext[2]) / 0.0003))
arr = ee.data.computePixels({
    "expression": gmw.toByte(),
    "fileFormat": "NUMPY_NDARRAY",
    "grid": {"dimensions": {"width": w, "height": h},
             "affineTransform": {"scaleX": 0.0003, "shearX": 0, "translateX": ext[0],
                                 "shearY": 0, "scaleY": -0.0003, "translateY": ext[3]},
             "crsCode": "EPSG:4326"},
})
mang = arr["m"].astype(float)
print("manglar GMW en la extensión (píxeles):", int(mang.sum()), "de", mang.size)
mang[mang == 0] = np.nan

col = ee.FeatureCollection("FAO/GAUL/2015/level0").filter(ee.Filter.eq("ADM0_NAME", "Colombia"))
col_geom = shape(col.geometry().getInfo())
partes = list(col_geom.geoms) if col_geom.geom_type == "MultiPolygon" else [col_geom]
continente = max(partes, key=lambda g: g.area).simplify(0.02)  # solo el territorio continental
colombia = gpd.GeoSeries([continente], crs=4326)

plt.rcParams["font.family"] = "DejaVu Sans"
fig = plt.figure(figsize=(9, 9.2), dpi=200)
ax = fig.add_axes([0.08, 0.21, 0.88, 0.77])
ax.set_xlim(ext[0], ext[1])
ax.set_ylim(ext[2], ext[3])
cx.add_basemap(ax, crs="EPSG:4326", source=cx.providers.Esri.WorldImagery, attribution=False, zoom=11)
ax.imshow(mang, extent=ext, cmap=matplotlib.colors.ListedColormap(["#39d98a"]), alpha=0.55,
          interpolation="nearest", zorder=2)
aoi.boundary.plot(ax=ax, color="#ff5a36", lw=1.6, zorder=3)
ventana.boundary.plot(ax=ax, color="#ffd84d", lw=1.4, ls="--", zorder=4)
ax.scatter(pts.lon, pts.lat, s=3, c="white", lw=0, alpha=0.8, zorder=5)
ax.scatter(inv.lon, inv.lat, s=34, marker="^", c="#ff2bd6", edgecolor="black", lw=0.5, zorder=6)
for txt, lon, lat in [("Mar Caribe", -74.55, 11.06), ("Ciénaga Grande", -74.42, 10.86),
                      ("Complejo Pajarales", -74.64, 10.84), ("Río Magdalena", -74.80, 10.80)]:
    ax.text(lon, lat, txt, color="white", fontsize=12, style="italic", ha="center",
            bbox=dict(boxstyle="round,pad=0.2", fc="black", ec="none", alpha=0.35), zorder=7)
ax.set_aspect(1 / np.cos(np.radians(10.8)))
ax.tick_params(labelsize=11)
from matplotlib.ticker import FuncFormatter
for eje in (ax.xaxis, ax.yaxis):
    eje.set_major_formatter(FuncFormatter(lambda v, p: ("%g" % v).replace(".", ",").replace("-", "−")))
ax.set_xlabel("Longitud (°)", fontsize=12)
ax.set_ylabel("Latitud (°)", fontsize=12)

# Escala de 10 km y norte
lat_m = ext[2] + 0.03
dlon = 10 / (111.32 * np.cos(np.radians(lat_m)))
xb = ext[1] - 0.04 - dlon
ax.add_patch(Rectangle((xb, lat_m), dlon, 0.004, color="white", zorder=8))
ax.text(xb + dlon / 2, lat_m + 0.008, "10 km", color="white", ha="center", fontsize=12, zorder=8)
ax.annotate("N", xy=(ext[1] - 0.03, ext[3] - 0.03), xytext=(ext[1] - 0.03, ext[3] - 0.075),
            color="white", ha="center", fontsize=14, fontweight="bold",
            arrowprops=dict(arrowstyle="-|>", color="white", lw=1.5), zorder=8)

# Recuadro de Colombia
ins = fig.add_axes([0.085, 0.215, 0.15, 0.22])
colombia.plot(ax=ins, color="#e8e2d6", edgecolor="#555", lw=0.5)
ins.add_patch(Rectangle((ext[0], ext[2]), ext[1] - ext[0], ext[3] - ext[2], fill=False, ec="#ff5a36", lw=1.5))
ins.set_xticks([]); ins.set_yticks([])
ins.set_facecolor("#cfe3ee")
ins.set_xlim(-80, -66.5); ins.set_ylim(-4.5, 13)
ins.text(-73, 4, "Colombia", fontsize=10, ha="center", color="#333")

# Leyenda fuera del mapa
handles = [
    Line2D([], [], color="#ff5a36", lw=1.8, label="Área de interés (2.042 km²)"),
    Patch(color="#39d98a", alpha=0.7, label="Manglar (GMW v3, 2020)"),
    Line2D([], [], color="#ffd84d", lw=1.6, ls="--", label="Ventana de detalle de 16 km (figuras de NISAR)"),
    Line2D([], [], marker="o", ls="", color="#888", markerfacecolor="white", markersize=4,
           label=f"Muestra de referencia ({len(pts)} puntos)"),
    Line2D([], [], marker="^", ls="", markerfacecolor="#ff2bd6", markeredgecolor="black", markersize=7,
           label=f"Parcelas de campo de INVEMAR ({len(inv)})"),
]
fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=11.5, frameon=False, bbox_to_anchor=(0.52, 0.02))
fig.text(0.96, 0.165, "Imagen: Esri World Imagery", fontsize=9, color="#666", ha="right")
fig.savefig(OUT, dpi=200, facecolor="white")
print("escrito:", OUT)
