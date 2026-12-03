# -*- coding: utf-8 -*-
r"""Diagnóstico: ¿por qué la clase "otro" tiene más rango de dh corregido (26 cm) que el manglar degradado (11 cm) en el
par 4-16 dic? Hipótesis que se separan aquí:
 H1 extensión: "otro" está repartido por más área y recoge una señal residual de gran escala (troposfera, ionosfera mal
    estimada) que el degradado, más concentrado, no ve. Prueba: rango dentro de celdas de 5 km frente a rango total, y
    rango tras quitar una superficie cuadrática ajustada con todas las clases.
 H2 la clase misma: si dentro de las mismas celdas de 5 km "otro" sigue variando más que el degradado, la diferencia es
    de la cobertura (humedad del suelo, cultivos, cambios reales) y no de la extensión.
Lee insar_serie/dh_20251204_20251216_25m.tif (ya enmascarado a coherencia > 0,5 y componente principal) y el mapa 2025.
SALIDAS: diag_otro.csv, fig_diag_otro.png
"""
import os
from pathlib import Path

os.environ.pop("PROJ_LIB", None)
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import reproject, Resampling

AQUI = Path(__file__).resolve().parent
MAPA = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA/informe2/datos/v11_mapas/mapa_pixel_2025.tif")
CL = {3: "manglar_degradado", 4: "manglar_intacto", 2: "humedal_herbaceo", 5: "otro"}
TILE = 200                                                                       # 200 px de 25 m = 5 km


def rango(v): return float(np.subtract(*np.percentile(v, [95, 5]))) if v.size >= 50 else np.nan


def main():
    with rasterio.open(AQUI / "insar_serie" / "dh_20251204_20251216_25m.tif") as r:
        dh = r.read(1); tr = r.transform; crs = r.crs
    clase = np.zeros(dh.shape, np.uint8)
    with rasterio.open(MAPA) as s: reproject(s.read(1), clase, src_transform=s.transform, src_crs=s.crs, dst_transform=tr, dst_crs=crs, resampling=Resampling.mode)
    ok = np.isfinite(dh); yy, xx = np.mgrid[0:dh.shape[0], 0:dh.shape[1]]
    X = np.c_[np.ones(ok.sum()), xx[ok], yy[ok], xx[ok] ** 2, yy[ok] ** 2, xx[ok] * yy[ok]] / [1, 1e3, 1e3, 1e6, 1e6, 1e6]
    coef = np.linalg.lstsq(X, dh[ok], rcond=None)[0]; sup = np.full(dh.shape, np.nan); sup[ok] = X @ coef; res = dh - sup
    filas = []
    for cod, nom in CL.items():
        e = ok & (clase == cod); fil, col = np.nonzero(e)
        dentro = []
        for i0 in range(0, dh.shape[0], TILE):
            for j0 in range(0, dh.shape[1], TILE):
                v = dh[i0:i0 + TILE, j0:j0 + TILE][e[i0:i0 + TILE, j0:j0 + TILE]]
                if v.size >= 200: dentro.append(rango(v))
        filas.append(dict(clase=nom, pixeles=int(e.sum()), extension_ew_km=(col.max() - col.min()) * 0.025 if e.any() else np.nan, extension_ns_km=(fil.max() - fil.min()) * 0.025 if e.any() else np.nan,
                          dispersion_espacial_km=float(np.sqrt(fil.var() + col.var()) * 0.025) if e.any() else np.nan,
                          rango_total_cm=rango(dh[e]), rango_sin_superficie_cm=rango(res[e]), rango_mediano_en_celdas_5km_cm=float(np.nanmedian(dentro)) if dentro else np.nan, celdas_5km=len(dentro)))
    # mismas celdas: solo celdas de 5 km donde hay degradado y "otro" a la vez
    pares = []
    for i0 in range(0, dh.shape[0], TILE):
        for j0 in range(0, dh.shape[1], TILE):
            sl = (slice(i0, i0 + TILE), slice(j0, j0 + TILE)); d = dh[sl]; c = clase[sl]; m = np.isfinite(d)
            a, b = d[m & (c == 3)], d[m & (c == 5)]
            if a.size >= 200 and b.size >= 200: pares.append((rango(a), rango(b), float(np.median(b) - np.median(a))))
    t = pd.DataFrame(filas); t.to_csv(AQUI / "diag_otro.csv", index=False); print(t.round(2).to_string(index=False))
    if pares:
        p = np.array(pares)
        print("\nceldas de 5 km con degradado y otro a la vez: %d; rango mediano degradado %.1f cm, otro %.1f cm; otro > degradado en %d de %d celdas; |diferencia de medianas| mediana %.1f cm"
              % (len(p), np.median(p[:, 0]), np.median(p[:, 1]), (p[:, 1] > p[:, 0]).sum(), len(p), np.median(np.abs(p[:, 2]))))
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 5.4), constrained_layout=True)
    im = ax[0].imshow(dh, cmap="RdBu", vmin=np.nanpercentile(dh, 2), vmax=np.nanpercentile(dh, 98)); fig.colorbar(im, ax=ax[0], shrink=0.7, label="cm"); ax[0].set_title("dh corregido, todas las clases", fontsize=9)
    im = ax[1].imshow(np.where(clase == 5, dh, np.nan), cmap="RdBu", vmin=np.nanpercentile(dh, 2), vmax=np.nanpercentile(dh, 98)); ax[1].set_title("solo 'otro'", fontsize=9)
    ax[2].imshow(np.where(clase == 3, dh, np.nan), cmap="RdBu", vmin=np.nanpercentile(dh, 2), vmax=np.nanpercentile(dh, 98)); ax[2].set_title("solo degradado", fontsize=9)
    for x in ax: x.set_xticks([]); x.set_yticks([])
    fig.savefig(AQUI / "fig_diag_otro.png", dpi=150); print("escrito fig_diag_otro.png")


if __name__ == "__main__":
    main()
