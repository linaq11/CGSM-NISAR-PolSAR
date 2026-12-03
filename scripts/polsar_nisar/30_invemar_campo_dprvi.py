# -*- coding: utf-8 -*-
"""Chequeo de campo independiente (preregistrado el 2026-11-23, PLAN_polsar_nisar_cgsm.md sección 4j; copia congelada en
preregistros/): DpRVI de NISAR en las 16 estaciones de INVEMAR, clasificado con el umbral de Otsu de P3b.

Descriptivo, sin regla de decisión. Por fecha (16-dic principal, 4-dic) y escala (3 x 3 principal, píxel): estaciones y sitios
del lado manglar (DpRVI >= umbral), frente al recall del manglar intacto de la muestra con el mismo umbral. Contexto: clase
del mapa de coberturas 2025 en cada estación.
USO: python -X utf8 30_invemar_campo_dprvi.py  ->  invemar_campo_dprvi.csv, invemar_campo_dprvi.txt
"""
import importlib.util
import os

os.environ["PROJ_DATA"] = os.path.join(importlib.util.find_spec("rasterio").submodule_search_locations[0], "proj_data"); os.environ["PROJ_LIB"] = os.environ["PROJ_DATA"]
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer

AQUI = Path(__file__).resolve().parent
MAPA = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA/informe2/datos/v11_mapas/mapa_pixel_2025.tif")
CLASES = {1: "agua", 2: "humedal herbáceo", 3: "manglar degradado", 4: "manglar intacto", 5: "otro", 6: "vegetación flotante"}


def valor(f, lon, lat, ventana):
    with rasterio.open(f) as r:
        x, y = Transformer.from_crs(4326, r.crs, always_xy=True).transform(lon, lat)
        fil, col = rasterio.transform.rowcol(r.transform, x, y); a = r.read(1).astype("float64")
        if r.nodata is not None: a[a == r.nodata] = np.nan
    out = []
    for f_, c_ in zip(np.atleast_1d(fil), np.atleast_1d(col)):
        w = a[max(f_ - ventana, 0):f_ + ventana + 1, max(c_ - ventana, 0):c_ + ventana + 1]
        out.append(np.nanmean(w) if np.isfinite(w).any() else np.nan)
    return np.array(out)


def main():
    t = pd.read_csv(AQUI / "invemar_arboles_cgsm.csv"); print("leído: invemar_arboles_cgsm.csv")
    e = t.groupby(["estacion", "lon", "lat"]).agg(anio=("anio", "max"), n=("estado", "size"), no_vivos=("estado", lambda s: int((s != "Vivo").sum()))).reset_index()
    e["vivos_frac"] = 1 - e.no_vivos / e.n                       # una fila por parcela (coordenada); CtaVerde-1 tiene dos
    e["sitio"] = e.estacion.str.replace("Estación ", "").str.replace(r"-\d+$", "", regex=True)
    um = pd.read_csv(AQUI / "p3_cinco_clases.csv"); print("leído: p3_cinco_clases.csv")
    filas = []
    for fecha in ("20251216", "20251204"):
        f = AQUI / "malla10m" / ("%s_P011" % fecha) / "dprvi_malla10m.tif"; print("leído:", f)
        pts = pd.read_csv(AQUI / ("polsar_puntos_%s_P011.csv" % fecha))
        for esc, v, col, col_pts in (("3x3", 1, "media 3x3", "dprvi_3x3"), ("píxel", 0, "píxel", "dprvi")):
            u = um[(um.fecha == fecha) & (um.variante == col)]
            if u.empty: continue
            thr = float(u.umbral.iloc[0])
            e["dprvi_%s_%s" % (fecha, esc)] = valor(f, e.lon.values, e.lat.values, v)
            lado = e["dprvi_%s_%s" % (fecha, esc)] >= thr
            intac = pts.loc[pts.clase_final_v11 == "manglar_intacto", col_pts].dropna()
            filas.append(dict(fecha=fecha, escala=esc, umbral=thr, estaciones_manglar=int(lado.sum()), estaciones=int(lado.notna().sum()),
                              sitios_mitad_o_mas=int(lado.groupby(e.sitio).mean().ge(0.5).sum()), sitios_mayoria_estricta=int(lado.groupby(e.sitio).mean().gt(0.5).sum()), sitios=e.sitio.nunique(),
                              parcelas_a_menos_de_002=int((e["dprvi_%s_%s" % (fecha, esc)] - thr).abs().lt(0.02).sum()),
                              recall_intacto_muestra=round(float((intac >= thr).mean()), 3), n_intacto=len(intac)))
    e["mapa_2025"] = pd.Series(valor(MAPA, e.lon.values, e.lat.values, 0)).map(lambda c: CLASES.get(int(c)) if np.isfinite(c) else "fuera del mapa")
    R = pd.DataFrame(filas); e.to_csv(AQUI / "invemar_campo_dprvi.csv", index=False)
    txt = [R.to_string(index=False), "", e.drop(columns=["lon", "lat"]).round(3).to_string(index=False),
           "", "Mapa 2025 en las estaciones: %s" % e.mapa_2025.value_counts().to_dict(), "Descriptivo: sin regla de decisión (ver preregistro 4j)."]
    (AQUI / "invemar_campo_dprvi.txt").write_text("\n".join(txt), encoding="utf-8"); print("\n".join(txt))


if __name__ == "__main__":
    main()
