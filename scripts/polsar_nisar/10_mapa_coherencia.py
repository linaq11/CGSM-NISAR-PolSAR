# -*- coding: utf-8 -*-
r"""Mapa de coherencia interferométrica NISAR GSLC (frecuencia A) de un par de 12 días sobre la CGSM.
Coherencia |sum(s1 conj(s2))| / sqrt(sum|s1|^2 sum|s2|^2) en ventana de 15 x 15 píxeles de 5 m, la misma de
01_coherencia_puntos.py (AVANCE TESIS/CONDICION): sumas por bloques de 5 x 5 y luego suma móvil de 3 x 3 bloques, con salida
a 25 m. Umbral 0,5, el que usó el profesor con los pares NISAR de Córdoba (clase del 29-oct-2026).
USO: polsar_env/Scripts/python 10_mapa_coherencia.py 20251204 20251216 11 [HH|HV]
SALIDA: coherencia_<f1>_<f2>_P<path>_<pol>_25m.tif y fig_coherencia_<f1>_<f2>_<pol>.png en esta carpeta.
"""
import os
import sys
from pathlib import Path

os.environ.pop("PROJ_LIB", None)   # PROJ_LIB del sistema apunta al proj.db viejo de PostGIS; rasterio usa entonces el suyo
import h5py
import numpy as np
from scipy.ndimage import uniform_filter

F1, F2, PATH = sys.argv[1], sys.argv[2], int(sys.argv[3]); POL = sys.argv[4] if len(sys.argv) > 4 else "HH"
AQUI = Path(__file__).resolve().parent; G = "science/LSAR/GSLC/grids/frequencyA"; B = 5; UMBRAL = 0.5; FRANJA = 100 * B
AOI = "C:/LINA/UNAL 2626-1/AVANCE TESIS/AOI/AOI_tesis_CGSM_v1.geojson"


def abrir(fecha):
    for base in (Path("D:/TESIS_DATACUBE/NISAR_GSLC"), Path("C:/LINA/NISAR_GSLC")):
        f = base / ("NISAR_GSLC_%s_P%03d_cgsm.h5" % (fecha, PATH))
        if f.exists(): return h5py.File(f, "r")
    raise FileNotFoundError(fecha)


def bloques(a):
    """Suma por bloques de B x B (filas y columnas ya recortadas a múltiplos de B)."""
    h, w = a.shape; return a.reshape(h // B, B, w // B, B).sum(axis=(1, 3))


def main():
    a, b = abrir(F1), abrir(F2)
    xa, ya, xb, yb = a[G + "/xCoordinates"][()], a[G + "/yCoordinates"][()], b[G + "/xCoordinates"][()], b[G + "/yCoordinates"][()]
    dx, dy = xa[1] - xa[0], ya[1] - ya[0]
    dc, df = int(round((xa[0] - xb[0]) / dx)), int(round((ya[0] - yb[0]) / dy))
    # región común en la malla de a
    c0, c1 = max(0, -dc), min(len(xa), len(xb) - dc); f0, f1 = max(0, -df), min(len(ya), len(yb) - df)
    nf, nc = (f1 - f0) // B * B, (c1 - c0) // B * B
    print("desplazamiento b-a (col, fil):", dc, df, "| región común:", nf, "x", nc, "px de 5 m", flush=True)
    num = np.zeros((nf // B, nc // B), np.complex128); p1 = np.zeros(num.shape); p2 = np.zeros(num.shape)
    for r in range(0, nf, FRANJA):
        s = min(FRANJA, nf - r)
        s1 = a[G + "/" + POL][f0 + r:f0 + r + s, c0:c0 + nc].astype(np.complex64)
        s2 = b[G + "/" + POL][f0 + df + r:f0 + df + r + s, c0 + dc:c0 + dc + nc].astype(np.complex64)
        ok = np.isfinite(s1) & np.isfinite(s2) & (s1 != 0) & (s2 != 0); s1[~ok] = 0; s2[~ok] = 0
        k = slice(r // B, (r + s) // B)
        num[k] = bloques(s1 * np.conj(s2)); p1[k] = bloques(np.abs(s1) ** 2); p2[k] = bloques(np.abs(s2) ** 2)
        if (r // FRANJA) % 5 == 0: print("  filas %d de %d" % (r + s, nf), flush=True)
    # suma móvil 3 x 3 bloques = ventana de 15 x 15 píxeles
    n = 9
    sn = (uniform_filter(num.real, 3, mode="constant") + 1j * uniform_filter(num.imag, 3, mode="constant")) * n
    gamma = np.abs(sn) / np.sqrt(uniform_filter(p1, 3, mode="constant") * n * uniform_filter(p2, 3, mode="constant") * n)
    gamma[(p1 == 0) | (p2 == 0)] = np.nan
    x0, y0 = xa[c0] - dx / 2, ya[f0] - dy / 2                                    # esquina del primer píxel de 5 m
    gt = (x0, dx * B, 0.0, y0, 0.0, dy * B)
    import rasterio
    from rasterio import features
    import rasterio.transform as rt
    import geopandas as gpd
    tif = AQUI / ("coherencia_%s_%s_P%03d_%s_25m.tif" % (F1, F2, PATH, POL))
    with rasterio.open(tif, "w", driver="GTiff", width=gamma.shape[1], height=gamma.shape[0], count=1, dtype="float32", crs="EPSG:32618",
                       transform=rt.Affine(gt[1], 0, gt[0], 0, gt[5], gt[3]), nodata=np.nan, compress="deflate") as o:
        o.write(gamma.astype(np.float32), 1)
    # dentro del AOI
    aoi = gpd.read_file(AOI).to_crs(32618)
    dentro = features.geometry_mask(aoi.geometry, gamma.shape, rt.Affine(gt[1], 0, gt[0], 0, gt[5], gt[3]), invert=True)
    v = gamma[dentro & np.isfinite(gamma)]
    print("AOI: %d píxeles de 25 m; mediana %.3f; sobre %.1f: %.1f %%" % (v.size, np.median(v), UMBRAL, 100 * (v > UMBRAL).mean()), flush=True)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    ext = (gt[0], gt[0] + gt[1] * gamma.shape[1], gt[3] + gt[5] * gamma.shape[0], gt[3])
    fig, ax = plt.subplots(1, 2, figsize=(12, 6.4), constrained_layout=True)
    g = np.where(dentro, gamma, np.nan)
    im = ax[0].imshow(g, cmap="gray", vmin=0, vmax=1, extent=ext); fig.colorbar(im, ax=ax[0], shrink=0.7, label="Coherencia")
    ax[0].set_title("Coherencia %s, %s a %s (12 días)" % (POL, F1, F2), fontsize=10)
    m = np.where(dentro & np.isfinite(gamma), (gamma > UMBRAL).astype(float), np.nan)
    ax[1].imshow(m, cmap=matplotlib.colors.ListedColormap(["#d9d9d9", "#1c6a56"]), vmin=0, vmax=1, extent=ext)
    ax[1].set_title(("Coherencia mayor de %.1f: %.1f %% del AOI" % (UMBRAL, 100 * (v > UMBRAL).mean())).replace(".", ","), fontsize=10)
    for x in ax:
        aoi.boundary.plot(ax=x, color="#b9771c", lw=0.6); x.set_xticks([]); x.set_yticks([]); x.set_xlabel(""); x.set_ylabel("")
    png = AQUI / ("fig_coherencia_%s_%s_%s.png" % (F1, F2, POL)); fig.savefig(png, dpi=200); print("escrito", tif, png, flush=True)


if __name__ == "__main__":
    main()
