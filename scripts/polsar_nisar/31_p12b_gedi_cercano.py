# -*- coding: utf-8 -*-
"""P12b (preregistrado el 2026-11-23, PLAN_polsar_nisar_cgsm.md sección 4k; copia congelada en preregistros/): P12 con los
disparos GEDI L2B v003 de julio de 2025 a enero de 2026, más cercanos al DpRVI de NISAR del 16-dic-2025.

Lectura, filtros, clase, DpRVI, bloques y remuestreo copiados de construir_lab2_cgsm.py (sección 9, P12) sin cambios.
Principal: todos los disparos v003; sensibilidad: a 60 días o menos del 16-dic-2025.
USO: python -X utf8 31_p12b_gedi_cercano.py  ->  p12b_disparos.csv, p12b_resultados.csv, p12b_resultado.txt
"""
import importlib.util
import os

os.environ["PROJ_DATA"] = os.path.join(importlib.util.find_spec("rasterio").submodule_search_locations[0], "proj_data"); os.environ["PROJ_LIB"] = os.environ["PROJ_DATA"]
from pathlib import Path

import geopandas as gpd
import h5py
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from scipy.stats import spearmanr
from shapely import contains_xy

AQUI = Path(__file__).resolve().parent
GRAN = Path("D:/GEDI_L2B_CGSM/granulos_v003")
U = Path("C:/LINA/UNAL 2626-1")
AOI_F = U / "AVANCE TESIS/AOI/AOI_tesis_CGSM_v1.geojson"
MAPA = U / "PERCEPCION REMOTA AVANZADA/informe2/datos/v11_mapas/mapa_pixel_2025.tif"
DPRVI = U / "RADAR/polsar_nisar/malla10m/20251216_P011/dprvi_malla10m.tif"
PUNTOS = U / "RADAR/polsar_nisar/polsar_puntos_20251216_P011.csv"
FILL = -9999
RADAR = pd.Timestamp("2025-12-16", tz="UTC")
# Versión 003 (declarado en el informe): lat, lon, elevaciones y DEM pasan a la raíz del haz; la bandera de calidad es
# l2b_quality_flag_rel3; rh100 ya no está en L2B y se usa elev_highestreturn - elev_lowestmode, que en v002 reproduce
# rh100 con diferencia mediana de 0,009 m (p5 0,001, p95 0,019; 41.097 disparos de un gránulo, comprobado el 2026-11-23).
L2B_VARS = {
    "shot_number": "shot_number", "lat": "lat_lowestmode", "lon": "lon_lowestmode",
    "elev_lowestmode": "elev_lowestmode", "elev_highestreturn": "elev_highestreturn", "dem": "digital_elevation_model",
    "degrade_flag": "geolocation/degrade_flag", "delta_time": "geolocation/delta_time",
    "l2b_quality_flag": "l2b_quality_flag_rel3", "l2b_quality_flag_rel2": "l2b_quality_flag_rel2", "sensitivity": "sensitivity",
    "cover": "cover", "pai": "pai", "fhd_normal": "fhd_normal",
}
AOI = gpd.read_file(AOI_F).to_crs(4326).union_all(); BBOX = AOI.bounds


def read_l2b_file(path):
    frames = []
    with h5py.File(path, "r") as h5:
        for beam in sorted(k for k in h5 if k.startswith("BEAM")):
            g = h5[beam]
            falta = [p for p in L2B_VARS.values() if p not in g]
            assert not falta, "%s %s: faltan %s" % (path.name, beam, falta)
            lat = g["lat_lowestmode"][:]; lon = g["lon_lowestmode"][:]
            inside = (lon >= BBOX[0]) & (lon <= BBOX[2]) & (lat >= BBOX[1]) & (lat <= BBOX[3]); idx = np.flatnonzero(inside)
            if idx.size == 0: continue
            i0, i1 = idx.min(), idx.max() + 1
            sel = inside[i0:i1] & contains_xy(AOI, lon[i0:i1], lat[i0:i1])
            if not sel.any(): continue
            df = pd.DataFrame({c: g[p][i0:i1][sel] for c, p in L2B_VARS.items()}); df["beam"] = beam
            frames.append(df)
    if not frames: return pd.DataFrame()
    df = pd.concat(frames, ignore_index=True); df["granule"] = path.name
    ok = (df.elev_highestreturn != FILL) & (df.elev_lowestmode != FILL)
    df["rh100_m"] = np.where(ok, df.elev_highestreturn - df.elev_lowestmode, np.nan); df["rh100_cm"] = np.where(ok, df.rh100_m * 100, FILL)
    df["datetime"] = pd.Timestamp("2018-01-01", tz="UTC") + pd.to_timedelta(df["delta_time"], unit="s")
    return df


def l2b_filter(df):
    m = (df["l2b_quality_flag"] == 1).values & (df["degrade_flag"] == 0).values & (df["sensitivity"] >= 0.95).values
    m &= ((df["cover"] != FILL) & (df["pai"] != FILL) & (df["fhd_normal"] != FILL) & (df["rh100_cm"] != FILL)).values
    m &= ((df["elev_lowestmode"] - df["dem"]).abs() < 50).values
    return m


A9377 = Transformer.from_crs(4326, 9377, always_xy=True)
with rasterio.open(DPRVI) as src:
    DP = src.read(1).astype("float32"); TR = src.transform


def leer_dprvi(lon, lat):
    xx, yy = A9377.transform(np.asarray(lon), np.asarray(lat)); r, c = rasterio.transform.rowcol(TR, xx, yy); r, c = np.asarray(r), np.asarray(c)
    ok = (r >= 1) & (c >= 1) & (r < DP.shape[0] - 1) & (c < DP.shape[1] - 1)
    px = np.full(len(r), np.nan); m3 = np.full(len(r), np.nan); px[ok] = DP[r[ok], c[ok]]
    with np.errstate(all="ignore"):
        m3[ok] = np.nanmean(np.stack([DP[r[ok] + i, c[ok] + j] for i in (-1, 0, 1) for j in (-1, 0, 1)], 1), 1)
    return px, m3


def rho_bloques(d, var, ref="dprvi", n=2000, semilla=42):
    rng = np.random.default_rng(semilla); bl = d.bloque12.values; ub = np.unique(bl)
    pos = {u: np.flatnonzero(bl == u) for u in ub}
    r0 = {v: spearmanr(d[ref], d[v])[0] for v in var}
    bs = {v: [] for v in var}
    for _ in range(n):
        idx = np.concatenate([pos[u] for u in rng.choice(ub, len(ub))])
        for v in var:
            bs[v].append(spearmanr(d[ref].values[idx], d[v].values[idx])[0])
    return r0, {v: np.asarray(b) for v, b in bs.items()}


def main():
    files = sorted(GRAN.glob("GEDI02_B_*.h5")); print("gránulos:", len(files), [f.name[9:16] for f in files])
    shots = pd.concat([read_l2b_file(f) for f in files], ignore_index=True)
    print("disparos en el AOI:", len(shots), "| fechas:", shots.datetime.min().date(), "a", shots.datetime.max().date())
    with rasterio.open(MAPA) as r:
        xs, ys = Transformer.from_crs(4326, r.crs, always_xy=True).transform(shots.lon.values, shots.lat.values)
        shots["clase"] = np.array([v[0] for v in r.sample(zip(xs, ys))])
    x, y = Transformer.from_crs(4326, 32618, always_xy=True).transform(shots.lon.values, shots.lat.values)
    shots["bloque12"] = (np.floor(x / 12000) * 10000 + np.floor(y / 12000)).astype(int)
    # embudo de filtros y sensibilidad posterior a la revisión con la otra bandera de la v003 (rel2) o sin bandera
    paso = np.ones(len(shots), bool); embudo = [("en el AOI", len(shots))]
    for nom, k in (("calidad rel3 == 1", shots.l2b_quality_flag == 1), ("degrade_flag == 0", shots.degrade_flag == 0), ("sensibilidad >= 0,95", shots.sensitivity >= 0.95)):
        paso &= k.values; embudo.append((nom, int(paso.sum())))
    alt = {}
    for nom, q in (("bandera rel2", "l2b_quality_flag_rel2"), ("sin bandera", None)):
        m_ = (shots.degrade_flag == 0).values & (shots.sensitivity >= 0.95).values & (shots.cover != FILL).values & (shots.pai != FILL).values & (shots.rh100_cm != FILL).values & ((shots.elev_lowestmode - shots.dem).abs() < 50).values
        if q: m_ &= (shots[q] == 1).values
        s_ = shots[m_ & shots.clase.isin([2, 3, 4]).values]; alt[nom] = (len(s_), s_.bloque12.nunique())
    good = shots[l2b_filter(shots)].reset_index(drop=True)
    print("tras filtros:", len(good), "| en herbácea, degradado e intacto:", int(good.clase.isin([2, 3, 4]).sum()))
    pts = pd.read_csv(PUNTOS); px, _ = leer_dprvi(pts.lon, pts.lat)
    dmax = np.nanmax(np.abs(px - pts.dprvi.values)); nan_dif = int((np.isnan(px) != np.isnan(pts.dprvi.values)).sum())
    print("contraprueba (a): diferencia máxima %.2e, NaN distintos %d" % (dmax, nan_dif)); assert dmax < 1e-4 and nan_dif == 0
    good["dprvi"], good["dprvi_3x3"] = leer_dprvi(good.lon, good.lat)
    good["dias_al_radar"] = (good.datetime - RADAR).dt.days
    good.drop(columns=["shot_number"]).to_csv(AQUI / "p12b_disparos.csv", index=False)
    ic = lambda a: (np.nanpercentile(a, 2.5), np.nanpercentile(a, 97.5))
    filas = []
    for var_nom, sub in (("principal: todos los v003", good), ("60 días o menos del radar", good[good.dias_al_radar.abs() <= 60])):
        for conj, clases in (("herbácea, degradado, intacto", [2, 3, 4]), ("solo manglar", [3, 4])):
            for ref in ("dprvi", "dprvi_3x3"):
                d = sub[sub.clase.isin(clases) & np.isfinite(sub[ref])].reset_index(drop=True)
                f = dict(variante=var_nom, conjunto=conj, dprvi=ref, n=len(d), bloques=d.bloque12.nunique())
                if len(d) < 300 or d.bloque12.nunique() < 8:
                    f["nota"] = "no evaluable (menos de 300 disparos o de 8 bloques)"; filas.append(f); continue
                r0, bs = rho_bloques(d, ["cover", "pai", "rh100_m"], ref)
                for v in ("cover", "pai", "rh100_m"):
                    f["rho_" + v] = round(r0[v], 3); f["ic_lo_" + v], f["ic_hi_" + v] = [round(z, 3) for z in ic(bs[v])]
                dd = bs["cover"] - bs["rh100_m"]; f["dif_cover_rh100"] = round(r0["cover"] - r0["rh100_m"], 3)
                f["ic_lo_dif"], f["ic_hi_dif"] = [round(z, 3) for z in ic(dd)]
                filas.append(f)
    T = pd.DataFrame(filas); T.to_csv(AQUI / "p12b_resultados.csv", index=False)
    d0 = good[good.clase.isin([2, 3, 4]) & np.isfinite(good.dprvi)]
    rb = spearmanr(d0.dprvi, np.random.default_rng(0).permutation(d0.cover.values))[0]
    por_clase = d0.groupby("clase").agg(n=("cover", "size"), cover=("cover", "median"), rh100=("rh100_m", "median"), dprvi=("dprvi", "median")).round(3)
    p = T.iloc[0]
    if "rho_cover" in T and pd.notna(p.get("rho_cover")):
        regla = "SIGUE la cobertura" if (p.rho_cover >= 0.30 and p.ic_lo_cover > 0) else "NO sigue la cobertura"
    else:
        regla = "no evaluable"
    txt = [T.to_string(index=False), "", por_clase.to_string(), "", "contraprueba (b): cover barajado, rho = %.3f" % rb,
           "desfase al radar (días), principal: mediana %d, rango %d a %d" % (good.dias_al_radar.median(), good.dias_al_radar.min(), good.dias_al_radar.max()),
           "Regla preregistrada, principal (píxel, herbácea + degradado + intacto): %s" % regla, "",
           "Embudo de filtros: " + "; ".join("%s %d" % e for e in embudo),
           "Sensibilidad posterior a la revisión (herbácea + degradado + intacto): " + "; ".join("%s: %d disparos en %d bloques" % (k, *v) for k, v in alt.items())]
    (AQUI / "p12b_resultado.txt").write_text("\n".join(txt), encoding="utf-8"); print("\n".join(txt))
    assert abs(rb) < 0.05, "cover barajado con |rho| >= 0,05"


if __name__ == "__main__":
    main()
