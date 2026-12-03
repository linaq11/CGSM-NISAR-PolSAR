# -*- coding: utf-8 -*-
"""P7 (preregistrado el 2026-11-23 en PLAN_polsar_nisar_cgsm.md, sección 4g): GSLC frente a GCOV de la misma adquisición.

GCOV (HHHH, HVHV, gamma cero con RTC) y sigma cero = gamma cero * rtcGammaToSigmaFactor se remuestrean por bilineal a la malla
del cubo (10 m, EPSG:9377) como en 02_procesar_polsar.py, se pasan a dB y se extraen en los 880 puntos en píxel y media 3 x 3
(media en dB, igual que 02). Se comparan con C11 y C22 del GSLC de polsar_puntos_<fecha>_P011.csv: rho de Spearman y sesgo
mediano GCOV - GSLC, en todos los puntos y por clase v1.1. Contraprueba: GCOV barajado entre puntos, rho cerca de 0.
USO: python 27_p7_gslc_gcov.py   ->  p7_gslc_gcov.csv, p7_gslc_gcov_clases.csv, p7_resultado.txt
     python 27_p7_gslc_gcov.py julio   ->  los mismos con sufijo _julio (sensibilidad posterior a la revisión, no preregistrada)
"""
import importlib.util
import os
import sys
from pathlib import Path

_pd = os.path.join(importlib.util.find_spec("rasterio").submodule_search_locations[0], "proj_data")   # PROJ de rasterio, no el de PostGIS
if os.path.exists(os.path.join(_pd, "proj.db")): os.environ["PROJ_DATA"] = _pd; os.environ["PROJ_LIB"] = _pd
import h5py
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject
from scipy.stats import mannwhitneyu, spearmanr

AQUI = Path(__file__).resolve().parent
GCOV = Path("D:/TESIS_DATACUBE/NISAR")
REF = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA/informe2/datos/s2_2025_seca_rgb.tif")
G = "science/LSAR/GCOV/grids/frequencyA/"
JULIO = len(sys.argv) > 1 and sys.argv[1] == "julio"
FECHAS = ("20260708", "20260704") if JULIO else ("20251216", "20251204")   # diciembre: principal y sensibilidad preregistradas
SUF = "_julio" if JULIO else ""
# GCOV y trayectoria del GSLC de cada fecha
ARCH = {"20251216": ("NISAR_AOI_20251216_083_4.h5", "P011"), "20251204": ("NISAR_AOI_20251204_083_4.h5", "P011"),
        "20260708": ("NISAR_AOI_20260708_D083.h5", "P011"), "20260704": ("NISAR_AOI_20260704_A007.h5", "P119")}


def extraer(fecha, pts, perfil, fil, col):
    f = GCOV / ARCH[fecha][0]
    with h5py.File(f, "r") as h:
        print("leído:", f.name, "| origen:", h.attrs["origen"])
        assert fecha in h.attrs["origen"], "el GCOV no es de la fecha pedida"
        x, y = h[G + "xCoordinates"][:], h[G + "yCoordinates"][:]
        epsg = int(h[G + "projection"].attrs["epsg_code"])
        dx, dy = x[1] - x[0], y[1] - y[0]
        assert dy < 0
        tr = from_origin(x[0] - dx / 2, y[0] - dy / 2, dx, -dy)
        fac = h[G + "rtcGammaToSigmaFactor"][:].astype("float32")
        capas = {}
        for pol, nom in (("HHHH", "HH"), ("HVHV", "HV")):
            g0 = h[G + pol][:].astype("float32"); g0[~(g0 > 0)] = np.nan
            capas[nom + "_gamma0"] = g0
            capas[nom + "_sigma0"] = g0 * fac
    out = {}
    for k, a in capas.items():
        dst = np.full((perfil["height"], perfil["width"]), np.nan, "float32")
        reproject(a, dst, src_transform=tr, src_crs="EPSG:%d" % epsg, dst_transform=perfil["transform"], dst_crs=perfil["crs"],
                  resampling=Resampling.bilinear, src_nodata=np.nan, dst_nodata=np.nan)
        dst = 10 * np.log10(np.where(dst > 0, dst, np.nan))
        out[k] = dst[fil, col]
        v3 = np.full(len(pts), np.nan, "float32")
        for i, (r_, c_) in enumerate(zip(fil, col)):
            w = dst[max(r_ - 1, 0):r_ + 2, max(c_ - 1, 0):c_ + 2]; v3[i] = np.nanmean(w) if np.isfinite(w).any() else np.nan
        out[k + "_3x3"] = v3
    return pd.DataFrame(out, index=pts.index)


def comparar(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    return spearmanr(a[m], b[m]).statistic, float(np.median(a[m] - b[m])), int(m.sum())


def main():
    with rasterio.open(REF) as r: perfil = dict(crs=r.crs, transform=r.transform, width=r.width, height=r.height)
    rng = np.random.default_rng(20261123)
    filas, clases = [], []
    for fecha in FECHAS:
        f = AQUI / ("polsar_puntos_%s_%s.csv" % (fecha, ARCH[fecha][1])); print("leído:", f.name)
        s = pd.read_csv(f).set_index("id")
        x, y = Transformer.from_crs(4326, 9377, always_xy=True).transform(s.lon.values, s.lat.values)
        fil, col = rasterio.transform.rowcol(perfil["transform"], x, y)
        fil = np.clip(fil, 0, perfil["height"] - 1); col = np.clip(col, 0, perfil["width"] - 1)
        g = extraer(fecha, s, perfil, np.asarray(fil), np.asarray(col))
        g.assign(clase_final_v11=s.clase_final_v11, C11=s.C11, C11_3x3=s.C11_3x3, C22=s.C22, C22_3x3=s.C22_3x3).to_csv(AQUI / ("p7_puntos_%s.csv" % fecha))
        for pol, gs in (("HH", "C11"), ("HV", "C22")):
            for suf, esc in (("_3x3", "3x3"), ("", "píxel")):
                for norm in ("sigma0", "gamma0"):
                    a, b = g["%s_%s%s" % (pol, norm, suf)].values, s[gs + suf].values
                    rho, ses, n = comparar(a, b)
                    rb = comparar(rng.permutation(a), b)[0]
                    filas.append(dict(fecha=fecha, pol=pol, escala=esc, norm=norm, n=n, rho=rho, sesgo_mediano_db=ses, rho_barajado=rb))
                    if suf == "_3x3":
                        # seis clases v1.1 (preregistrado) y cinco clases, con degradado y herbáceo unidos en abierto (leyenda del informe)
                        for ley, grupos in (("seis", s.clase_final_v11), ("cinco", s.clase_final_v11.replace({"manglar_degradado": "abierto", "humedal_herbaceo": "abierto"}))):
                            for c, idx in s.groupby(grupos).groups.items():
                                r2, s2, n2 = comparar(g.loc[idx, "%s_%s_3x3" % (pol, norm)].values, s.loc[idx, gs + "_3x3"].values)
                                clases.append(dict(fecha=fecha, pol=pol, norm=norm, leyenda=ley, clase=c, n=n2, rho=r2, sesgo_mediano_db=s2))
            # descriptivo: AUC de HV, manglar intacto frente a abierto (degradado + herbáceo), 3x3
        abierto = s.clase_final_v11.isin(["manglar_degradado", "humedal_herbaceo"]); intacto = s.clase_final_v11 == "manglar_intacto"
        for nombre, v in (("GSLC C22", s.C22_3x3), ("GCOV HV sigma0", g.HV_sigma0_3x3)):
            p, q = v[intacto].dropna(), v[abierto].dropna()
            filas.append(dict(fecha=fecha, pol="HV", escala="3x3", norm="AUC intacto>abierto " + nombre, n=len(p) + len(q),
                              rho=mannwhitneyu(p, q).statistic / (len(p) * len(q))))
    res, cl = pd.DataFrame(filas), pd.DataFrame(clases)
    res.to_csv(AQUI / ("p7_gslc_gcov%s.csv" % SUF), index=False); cl.to_csv(AQUI / ("p7_gslc_gcov_clases%s.csv" % SUF), index=False)
    txt = [res.to_string(index=False), "", cl.to_string(index=False), ""]
    for fecha in FECHAS:
        for pol in ("HH", "HV"):
            r = res[(res.fecha == fecha) & (res.pol == pol) & (res.escala == "3x3") & (res.norm == "sigma0")].rho.iloc[0]
            for ley in ("seis", "cinco"):
                c = cl[(cl.fecha == fecha) & (cl.pol == pol) & (cl.norm == "sigma0") & (cl.leyenda == ley)].sesgo_mediano_db
                rango = c.max() - c.min()
                regla = "intercambiables" if (r >= 0.85 and rango <= 1) else ("no intercambiables" if (r < 0.75 or rango > 1.5) else "intercambiables con reserva")
                txt.append("%s %s, 3x3, sigma0: rho %.3f, rango de sesgos entre %s clases %.2f dB -> %s" % (fecha, pol, r, ley, rango, regla))
    (AQUI / ("p7_resultado%s.txt" % SUF)).write_text("\n".join(txt), encoding="utf-8"); print("\n".join(txt))


if __name__ == "__main__":
    main()
