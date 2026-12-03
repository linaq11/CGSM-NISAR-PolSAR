# -*- coding: utf-8 -*-
r"""Prueba preregistrada (PREREGISTRO_insar_degradado.md): ¿la fase del par NISAR del 4 y 16 de diciembre de 2025 sobre
manglar degradado es una señal ordenada y de magnitud compatible con un cambio del nivel del agua?
1. Interferograma HH de la frecuencia A a 25 m (bloques de 5 x 5 y ventana de 3 x 3 bloques = 15 x 15 px, igual que
   10_mapa_coherencia.py), máscara de coherencia > 0,5 y desenrollado con skimage.
2. Ionosfera por división del espectro: interferogramas A y B a 200 m (bloques de 40 filas; 40 columnas en A, 5 en B),
   desenrollados sobre la mayor región conexa con coherencia > 0,5 en las dos frecuencias; fase dispersiva
   b = phiA fA - a fA^2 con a = (phiA fA - phiB fB) / (fA^2 - fB^2); ionosfera en A = b / fA; filtro
   gaussiano normalizado de 2 km y paso a 25 m. Contraste: rampa plana ajustada sobre los píxeles coherentes.
3. Cambio vertical equivalente dh = dphi lambda / (4 pi cos(theta)); el signo depende de la convención y no se interpreta.
4. Criterios C1 (correlación con la media de 8 vecinos >= 0,5) y C2 (rango 5 a 95 % <= 50 cm) en píxeles coherentes
   de manglar degradado del mapa por píxel 2025 (Informe 2, códigos 1 agua ... 6 flotante); intacto y humedal, contraste.
USO: polsar_env/Scripts/python 11_insar_degradado.py
SALIDAS: insar_degradado_resultados.csv, insar_dh_20251204_20251216_25m.tif, fig_insar_degradado.png
"""
import os
import sys
from pathlib import Path

os.environ.pop("PROJ_LIB", None)
import h5py
import numpy as np
import pandas as pd
from scipy import ndimage
from skimage.restoration import unwrap_phase

AQUI = Path(__file__).resolve().parent; F1, F2, PATH = "20251204", "20251216", 11
GA, GBF = "science/LSAR/GSLC/grids/frequencyA", "science/LSAR/GSLC/grids/frequencyB"
MAPA = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA/informe2/datos/v11_mapas/mapa_pixel_2025.tif")
CLASES = {1: "agua", 2: "humedal_herbaceo", 3: "manglar_degradado", 4: "manglar_intacto", 5: "otro", 6: "vegetacion_flotante"}
UMBRAL = 0.5; C = 299792458.0


def abrir_a(f):
    for b in (Path("D:/TESIS_DATACUBE/NISAR_GSLC"), Path("C:/LINA/NISAR_GSLC")):
        p = b / ("NISAR_GSLC_%s_P%03d_cgsm.h5" % (f, PATH))
        if p.exists(): return h5py.File(p, "r")
    raise FileNotFoundError(f)


def abrir_b(f): return h5py.File(Path("C:/LINA/NISAR_GSLC") / ("NISAR_GSLC_%s_P%03d_cgsm_freqB.h5" % (f, PATH)), "r")


def bloques(a, by, bx):
    h, w = a.shape; return a[:h // by * by, :w // bx * bx].reshape(h // by, by, w // bx, bx).sum(axis=(1, 3))


def mayor_region(m):
    lab, n = ndimage.label(m)
    if n == 0: return m
    t = ndimage.sum(m, lab, range(1, n + 1)); return lab == (1 + int(np.argmax(t)))


def suavizar(v, m, sigma):
    """Filtro gaussiano normalizado: rellena fuera de m con la media ponderada de los vecinos válidos."""
    num = ndimage.gaussian_filter(np.where(m, v, 0.0), sigma); den = ndimage.gaussian_filter(m.astype(float), sigma)
    return num / np.maximum(den, 1e-6)


def angulo_incidencia(nombre):
    """Ángulo de incidencia medio sobre la ventana, leído del producto remoto (metadata/radarGrid)."""
    import earthaccess, asf_search as asf
    from datetime import datetime, timedelta
    earthaccess.login(strategy="netrc"); d0 = datetime.strptime(F1, "%Y%m%d")
    r = asf.search(platform="NISAR", processingLevel="GSLC", start=(d0 - timedelta(days=1)).isoformat(), end=(d0 + timedelta(days=1)).isoformat(), intersectsWith="POINT(-74.42 10.85)")
    url = [x for x in r if x.properties["fileName"] == nombre][0].properties["url"]
    fs = earthaccess.get_fsspec_https_session()
    with fs.open(url, "rb", block_size=4 * 1024 * 1024) as fh, h5py.File(fh, "r") as h:
        g = h["science/LSAR/GSLC/metadata/radarGrid"]; inc = g["incidenceAngle"][()]; x = g["xCoordinates"][()]; y = g["yCoordinates"][()]; z = g["heightAboveEllipsoid"][()]
    return inc, x, y, z


def main():
    a1, a2, b1, b2 = abrir_a(F1), abrir_a(F2), abrir_b(F1), abrir_b(F2)
    fA = float(a1[GA + "/centerFrequency"][()]); fB = float(b1[GBF + "/centerFrequency"][()]); lam = C / fA
    xa, ya = a1[GA + "/xCoordinates"][()], a1[GA + "/yCoordinates"][()]; xb, yb = b1[GBF + "/xCoordinates"][()], b1[GBF + "/yCoordinates"][()]
    assert np.array_equal(xa, a2[GA + "/xCoordinates"][()]) and np.array_equal(ya, a2[GA + "/yCoordinates"][()]), "mallas A distintas"
    assert np.allclose(ya, yb), "filas A y B no coinciden"
    k = int(round((xb[0] - xa[0]) / (xa[1] - xa[0])))
    print("fA %.2f MHz, fB %.2f MHz, lambda %.4f m; desfase de columnas B-A: %d px de 5 m" % (fA / 1e6, fB / 1e6, lam, k), flush=True)
    nf = len(ya) // 40 * 40; nc25 = len(xa) // 5 * 5; nb = (len(xb) // 5); nc200 = min(nb * 40, len(xa) - max(k, 0)) // 40 * 40
    n25 = np.zeros((nf // 5, nc25 // 5), complex); q1 = np.zeros(n25.shape); q2 = np.zeros(n25.shape)
    nA = np.zeros((nf // 40, nc200 // 40), complex); r1 = np.zeros(nA.shape); r2 = np.zeros(nA.shape)
    for r in range(0, nf, 400):
        s1 = a1[GA + "/HH"][r:r + 400, :].astype(np.complex64); s2 = a2[GA + "/HH"][r:r + 400, :].astype(np.complex64)
        ok = np.isfinite(s1) & np.isfinite(s2) & (s1 != 0) & (s2 != 0); s1[~ok] = 0; s2[~ok] = 0
        p = s1 * np.conj(s2); i1, i2 = abs(s1) ** 2, abs(s2) ** 2
        n25[r // 5:(r + 400) // 5] = bloques(p[:, :nc25], 5, 5); q1[r // 5:(r + 400) // 5] = bloques(i1[:, :nc25], 5, 5); q2[r // 5:(r + 400) // 5] = bloques(i2[:, :nc25], 5, 5)
        c0 = max(k, 0); sl = slice(c0, c0 + nc200)
        nA[r // 40:(r + 400) // 40] = bloques(p[:, sl], 40, 40); r1[r // 40:(r + 400) // 40] = bloques(i1[:, sl], 40, 40); r2[r // 40:(r + 400) // 40] = bloques(i2[:, sl], 40, 40)
        if (r // 400) % 6 == 0: print("  A: filas %d de %d" % (r + 400, nf), flush=True)
    t1 = b1[GBF + "/HH"][:nf, :].astype(np.complex64); t2 = b2[GBF + "/HH"][:nf, :].astype(np.complex64)
    ok = np.isfinite(t1) & np.isfinite(t2) & (t1 != 0) & (t2 != 0); t1[~ok] = 0; t2[~ok] = 0
    c0b = max(-k, 0) // 40; nBc = nA.shape[1]
    pb = t1 * np.conj(t2)
    nB = bloques(pb, 40, 5)[:, c0b:c0b + nBc]; s1b = bloques(abs(t1) ** 2, 40, 5)[:, c0b:c0b + nBc]; s2b = bloques(abs(t2) ** 2, 40, 5)[:, c0b:c0b + nBc]
    h = min(nA.shape[0], nB.shape[0]); w = min(nA.shape[1], nB.shape[1]); nA, r1, r2, nB, s1b, s2b = [v[:h, :w] for v in (nA, r1, r2, nB, s1b, s2b)]
    gA = abs(nA) / np.sqrt(r1 * r2 + 1e-30); gB = abs(nB) / np.sqrt(s1b * s2b + 1e-30)
    m200 = mayor_region((gA > UMBRAL) & (gB > UMBRAL))
    print("200 m: %d celdas; coherentes en A y B: %d; mayor región conexa: %d" % (gA.size, ((gA > UMBRAL) & (gB > UMBRAL)).sum(), m200.sum()), flush=True)
    uA = unwrap_phase(np.ma.array(np.angle(nA), mask=~m200)).filled(np.nan); uB = unwrap_phase(np.ma.array(np.angle(nB), mask=~m200)).filled(np.nan)
    a_nd = (uA * fA - uB * fB) / (fA ** 2 - fB ** 2); iono = (uA * fA - a_nd * fA ** 2) / fA     # corregido el 3-nov tras la auditoría: antes restaba uB*fB de más
    iono_s = suavizar(np.nan_to_num(iono - np.nanmedian(iono)), m200, 2000 / 200)
    # 25 m
    n25s = ndimage.uniform_filter(n25.real, 3) + 1j * ndimage.uniform_filter(n25.imag, 3)
    g25 = abs(n25s) / np.sqrt(ndimage.uniform_filter(q1, 3) * ndimage.uniform_filter(q2, 3) + 1e-30); m25 = g25 > UMBRAL
    u25 = unwrap_phase(np.ma.array(np.angle(n25s), mask=~m25)).filled(np.nan)
    lab, nisl = ndimage.label(m25)
    zoom = ndimage.zoom(iono_s, 8, order=1)                              # 200 m -> 25 m, alineado en la esquina de A más k
    io25 = np.full(u25.shape, np.nan); off = max(k, 0) // 5
    hh, ww = min(zoom.shape[0], io25.shape[0]), min(zoom.shape[1], io25.shape[1] - off); io25[:hh, off:off + ww] = zoom[:hh, :ww]
    corr = u25 - io25
    yy, xx = np.mgrid[0:u25.shape[0], 0:u25.shape[1]]; v = np.isfinite(u25)
    Aplano = np.c_[xx[v], yy[v], np.ones(v.sum())]; coef = np.linalg.lstsq(Aplano, u25[v], rcond=None)[0]
    rampa = u25 - (coef[0] * xx + coef[1] * yy + coef[2])
    # incidencia
    nombre = a1.attrs["recorte"].split("del producto ")[-1]
    inc, xi, yi, zi = angulo_incidencia(nombre); iz = int(np.argmin(abs(zi)))
    jx = (xi >= xa.min()) & (xi <= xa.max()); jy = (yi >= ya.min()) & (yi <= ya.max()); theta = float(np.nanmean(inc[iz][np.ix_(jy, jx)]))
    print("incidencia media %.2f grados (altura %.0f m); islas coherentes a 25 m: %d" % (theta, zi[iz], nisl), flush=True)
    a_dh = lam / (4 * np.pi * np.cos(np.radians(theta)))
    # mapa de clases a 25 m
    import rasterio
    from rasterio.warp import reproject, Resampling
    dx = xa[1] - xa[0]; dy = ya[1] - ya[0]; tr = rasterio.transform.Affine(5 * dx, 0, xa[0] - dx / 2, 0, 5 * dy, ya[0] - dy / 2)
    clase = np.zeros(u25.shape, np.uint8)
    with rasterio.open(MAPA) as src:
        reproject(src.read(1), clase, src_transform=src.transform, src_crs=src.crs, dst_transform=tr, dst_crs="EPSG:32618", resampling=Resampling.mode)
    with rasterio.open(AQUI / "insar_dh_20251204_20251216_25m.tif", "w", driver="GTiff", width=u25.shape[1], height=u25.shape[0], count=1, dtype="float32", crs="EPSG:32618", transform=tr, nodata=np.nan, compress="deflate") as o:
        o.write((corr * a_dh).astype(np.float32), 1)
    vec = ndimage.uniform_filter(np.nan_to_num(corr), 3) * 9 - np.nan_to_num(corr); nv = ndimage.uniform_filter(np.isfinite(corr).astype(float), 3) * 9 - np.isfinite(corr)
    media_vec = np.where(nv == 8, vec / 8, np.nan)
    filas = []
    for cod in (3, 4, 2):
        sel = (clase == cod)
        for nombre_v, campo in (("division_espectro", corr), ("rampa", rampa)):
            e = sel & np.isfinite(campo); dh = campo[e] * a_dh * 100
            c = e & np.isfinite(media_vec); rc = float(np.corrcoef(campo[c], media_vec[c])[0, 1]) if nombre_v == "division_espectro" and c.sum() > 10 else np.nan
            p5, p95 = (np.percentile(dh, [5, 95]) if dh.size else (np.nan, np.nan))
            filas.append(dict(clase=CLASES[cod], correccion=nombre_v, pixeles_clase=int(sel.sum()), coherentes=int(e.sum()), frac_coherente=e.sum() / max(sel.sum(), 1),
                              C1_correlacion_vecinos=rc, dh_p5_cm=p5, dh_p95_cm=p95, C2_rango_5_95_cm=p95 - p5, dh_mediana_cm=float(np.median(dh)) if dh.size else np.nan))
        # sensibilidad declarada: solo la mayor región conexa (evita saltos de 2 pi entre islas)
        mr = mayor_region(m25); e = sel & mr & np.isfinite(corr); dh = corr[e] * a_dh * 100
        if dh.size: p5, p95 = np.percentile(dh, [5, 95]); filas.append(dict(clase=CLASES[cod], correccion="division_espectro_mayor_region", coherentes=int(e.sum()), dh_p5_cm=p5, dh_p95_cm=p95, C2_rango_5_95_cm=p95 - p5, dh_mediana_cm=float(np.median(dh))))
    t = pd.DataFrame(filas); t.to_csv(AQUI / "insar_degradado_resultados.csv", index=False); print(t.round(3).to_string(index=False), flush=True)
    d = t[(t.clase == "manglar_degradado") & (t.correccion == "division_espectro")].iloc[0]
    print("C1 %.3f (>= 0,5: %s); C2 %.1f cm (<= 50: %s)" % (d.C1_correlacion_vecinos, d.C1_correlacion_vecinos >= 0.5, d.C2_rango_5_95_cm, d.C2_rango_5_95_cm <= 50), flush=True)
    print("ionosfera estimada (200 m, tras filtro): rango 5-95 %% = %.1f cm equivalentes" % (np.subtract(*np.percentile(iono_s[m200] * a_dh * 100, [95, 5]))), flush=True)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.6), constrained_layout=True)
    ax[0].imshow(np.where(m25, np.angle(n25s), np.nan), cmap="hsv", vmin=-np.pi, vmax=np.pi); ax[0].set_title("Interferograma HH envuelto, coherencia > 0,5", fontsize=10)
    im = ax[1].imshow(iono_s * a_dh * 100, cmap="RdBu"); fig.colorbar(im, ax=ax[1], shrink=0.7, label="cm equivalentes"); ax[1].set_title("Ionosfera estimada con la frecuencia B (2 km)", fontsize=10)
    im = ax[2].imshow(np.where(clase == 3, corr * a_dh * 100, np.nan), cmap="RdBu", vmin=-30, vmax=30); fig.colorbar(im, ax=ax[2], shrink=0.7, label="cm"); ax[2].set_title("Cambio vertical equivalente, solo degradado", fontsize=10)
    for x in ax: x.set_xticks([]); x.set_yticks([])
    fig.savefig(AQUI / "fig_insar_degradado.png", dpi=170); print("escrito fig_insar_degradado.png", flush=True)


if __name__ == "__main__":
    main()
