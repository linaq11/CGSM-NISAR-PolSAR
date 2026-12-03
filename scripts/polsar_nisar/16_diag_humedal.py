# -*- coding: utf-8 -*-
r"""Diagnóstico: ¿por qué el rango de dh en humedal herbáceo sube de 68 a 205 cm al restar la ionosfera en el par
4-16 dic (14_insar_serie.py)? Hipótesis: saltos de ciclo en el desenrollado de A o B a 200 m, que la división del espectro
amplifica (un ciclo de B = unos 11,6 ciclos de A). Usa las salidas de SNAPHU ya guardadas en C:/LINA/NISAR_GSLC/insar.
No cambia el método preregistrado; solo describe.
SALIDAS: diag_humedal.csv, fig_diag_humedal.png
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage

AQUI = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ser", AQUI / "14_insar_serie.py"); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
I = S.I; F1, F2 = "20251204", "20251216"; THETA = 42.2


def main():
    D = S.interferogramas(F1, F2); fA, fB = D["fA"], D["fB"]
    A = np.load(S.TMP / ("%s_%s_A200_out.npz" % (F1, F2))); B = np.load(S.TMP / ("%s_%s_B200_out.npz" % (F1, F2))); C25 = np.load(S.TMP / ("%s_%s_A25_out.npz" % (F1, F2)))
    uA, ccA, uB, ccB, u25, cc25 = A["unw"], A["conncomp"], B["unw"], B["conncomp"], C25["unw"], C25["conncomp"]
    a_dh = I.C / fA / (4 * np.pi * np.cos(np.radians(THETA))) * 100           # cm por radián
    amp = fA * fB / (fB ** 2 - fA ** 2)
    print("amplificación de un error en B sobre la ionosfera de A: %.2f; 1 ciclo de B = %.0f cm" % (amp, amp * 2 * np.pi * a_dh))
    # consistencia de cada desenrollado con su fase envuelta: residuo debe ser múltiplo de 2 pi exacto (SNAPHU lo garantiza)
    # saltos: diferencia entre vecinos de la fase desenrollada mayor de pi indica salto de ciclo
    def saltos(u, m):
        dx = np.abs(np.diff(u, axis=1)); dy = np.abs(np.diff(u, axis=0)); mx = m[:, 1:] & m[:, :-1]; my = m[1:] & m[:-1]
        return int((dx[mx] > np.pi).sum() + (dy[my] > np.pi).sum()), int(mx.sum() + my.sum())
    valido = S.principal(ccA) & S.principal(ccB) & (D["gA"] > 0.3) & (D["gB"] > 0.3)
    for nom, u, g in (("A200", uA, D["gA"]), ("B200", uB, D["gB"])):
        for umbral in (0.3, 0.5):
            m = g > umbral; s, n = saltos(u, m); print("%s: saltos > pi entre vecinos con coherencia > %.1f: %d de %d (%.2f %%)" % (nom, umbral, s, n, 100 * s / max(n, 1)))
    a_nd = (uA * fA - uB * fB) / (fA ** 2 - fB ** 2); iono = (uA * fA - a_nd * fA ** 2) / fA; iono = iono - np.median(iono[valido])
    iono_s = I.suavizar(np.where(valido, iono, 0.0), valido, 10)
    den = ndimage.gaussian_filter(valido.astype(float), 10)                    # peso de datos válidos alrededor de cada celda
    print("celdas válidas para la ionosfera: %d de %d (%.1f %%)" % (valido.sum(), valido.size, 100 * valido.mean()))
    # ionosfera cruda en celdas válidas: ¿saltos de ~1 ciclo de B?
    ic = iono[valido] * a_dh; print("ionosfera cruda en válidas (cm): p1 %.0f p5 %.0f p50 %.0f p95 %.0f p99 %.0f" % tuple(np.percentile(ic, [1, 5, 50, 95, 99])))
    # a 25 m: por clase, ionosfera suavizada y peso de datos
    io25 = np.full(u25.shape, np.nan); z = ndimage.zoom(iono_s, 8, order=1); dz = ndimage.zoom(den, 8, order=1); de25 = np.full(u25.shape, np.nan); off = D["k"] // 5
    hh, ww = min(z.shape[0], io25.shape[0]), min(z.shape[1], io25.shape[1] - off); io25[:hh, off:off + ww] = z[:hh, :ww]; de25[:hh, off:off + ww] = dz[:hh, :ww]
    import rasterio
    from rasterio.warp import reproject, Resampling
    xa, ya = D["xa"], D["ya"]; dx, dy = xa[1] - xa[0], ya[1] - ya[0]; tr = rasterio.transform.Affine(5 * dx, 0, xa[0] - dx / 2, 0, 5 * dy, ya[0] - dy / 2)
    clase = np.zeros(u25.shape, np.uint8)
    with rasterio.open(I.MAPA) as src: reproject(src.read(1), clase, src_transform=src.transform, src_crs=src.crs, dst_transform=tr, dst_crs="EPSG:32618", resampling=Resampling.mode)
    uso = (D["g25"] > I.UMBRAL) & S.principal(cc25)
    filas = []
    for cod, nom in S.CLASES_EVAL.items():
        e = (clase == cod) & uso & np.isfinite(io25)
        io = io25[e] * a_dh; un = u25[e] * a_dh; co = (u25[e] - io25[e]) * a_dh; w = de25[e]
        filas.append(dict(clase=nom, n=int(e.sum()), iono_p5=np.percentile(io, 5), iono_p95=np.percentile(io, 95), iono_rango=np.subtract(*np.percentile(io, [95, 5])),
                          sin_iono_rango=np.subtract(*np.percentile(un, [95, 5])), corregido_rango=np.subtract(*np.percentile(co, [95, 5])),
                          peso_iono_mediana=float(np.median(w)), frac_peso_bajo=float((w < 0.05).mean()), corr_iono_fase=float(np.corrcoef(io, un)[0, 1])))
    t = pd.DataFrame(filas); t.to_csv(AQUI / "diag_humedal.csv", index=False); print(t.round(3).to_string(index=False))
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 4, figsize=(19, 5), constrained_layout=True)
    im = ax[0].imshow(np.where(valido, iono * a_dh, np.nan), cmap="RdBu", vmin=-150, vmax=150); fig.colorbar(im, ax=ax[0], shrink=0.7); ax[0].set_title("Ionosfera cruda (celdas válidas, cm)", fontsize=9)
    im = ax[1].imshow(iono_s * a_dh, cmap="RdBu", vmin=-150, vmax=150); fig.colorbar(im, ax=ax[1], shrink=0.7); ax[1].set_title("Ionosfera suavizada 2 km (cm)", fontsize=9)
    im = ax[2].imshow(den, cmap="viridis", vmin=0, vmax=1); fig.colorbar(im, ax=ax[2], shrink=0.7); ax[2].set_title("Peso de datos válidos", fontsize=9)
    ax[3].imshow(np.where(clase == 2, 1, np.nan), cmap="Greens", vmin=0, vmax=1, extent=None); ax[3].set_title("Humedal herbáceo (mapa 2025, 25 m)", fontsize=9)
    for x in ax: x.set_xticks([]); x.set_yticks([])
    fig.savefig(AQUI / "fig_diag_humedal.png", dpi=150); print("escrito fig_diag_humedal.png")


if __name__ == "__main__":
    main()
