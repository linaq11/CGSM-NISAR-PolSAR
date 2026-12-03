# -*- coding: utf-8 -*-
"""Construye Lab2_GEDI_L2B_CGSM.ipynb: el Lab 2 (GEDI L2B, estructura de vegetación) aplicado a la Ciénaga Grande de Santa Marta,
con los gránulos 2024-2025 ya descargados en D:/GEDI_L2B_CGSM/granulos y la prueba preregistrada P12 (DpRVI frente a cover).
USO: python -X utf8 construir_lab2_cgsm.py  (luego: python -m nbconvert --to notebook --execute --inplace Lab2_GEDI_L2B_CGSM.ipynb)
Las celdas de respuesta se leen de respuestas_lab2_cgsm.json si existe (se escriben después de ver los resultados)."""
import json
from pathlib import Path

import nbformat as nbf

AQUI = Path(__file__).resolve().parent
R = json.loads((AQUI / "respuestas_lab2_cgsm.json").read_text(encoding="utf-8")) if (AQUI / "respuestas_lab2_cgsm.json").exists() else {}
pend = lambda k: R.get(k, "*(Respuesta pendiente: se escribe después de correr el notebook.)*")
C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s.strip()))
code = lambda s: C.append(nbf.v4.new_code_cell(s.strip()))

md("""
# Lab 2 · Estructura de la vegetación con GEDI L2B en la Ciénaga Grande de Santa Marta

*Versión CGSM del Lab 2 (Lizarazo, presentación 2 "From Ground to Canopy", noviembre de 2026), que sigue el tutorial de NASA EarthRISE sobre GEDI L2B.*

**Qué cambia frente al lab original**

| Lab original | Esta versión |
|---|---|
| Dos sitios del sureste de EE. UU. (Sewanee, Paint Rock) | Un sitio, la CGSM; las "zonas" a comparar son las clases del mapa de coberturas 2025 de la tesis (manglar intacto, manglar degradado, humedal herbáceo) |
| Búsqueda y descarga con `earthaccess` | Los 33 gránulos L2B de 2024 y 2025 que tocan el AOI ya están en `D:/GEDI_L2B_CGSM/granulos` (10,8 GB) |
| Filtro de meses con hoja (mayo a septiembre) | Se omite: el manglar es perennifolio |
| Filtros: calidad, degradación, sensibilidad 0,95 | Además, los de la presentación: diferencia con el modelo de elevación, y como sensibilidad 0,98 (trópico denso), disparos nocturnos y haces de potencia completa |
| Comparación opcional con lidar aerotransportado | No hay lidar aerotransportado en la CGSM; en su lugar, la prueba preregistrada P12: DpRVI de NISAR frente a `cover`, `pai` y `rh100` |
""")
md("## 0. Preparación")
code(r'''
import importlib.util, os, warnings
os.environ["PROJ_DATA"] = os.path.join(importlib.util.find_spec("rasterio").submodule_search_locations[0], "proj_data"); os.environ["PROJ_LIB"] = os.environ["PROJ_DATA"]
from pathlib import Path
import h5py, numpy as np, pandas as pd, geopandas as gpd, matplotlib.pyplot as plt, rasterio
from pyproj import Transformer
from scipy.stats import spearmanr
from shapely import contains_xy
warnings.filterwarnings("ignore")
plt.rcParams["figure.dpi"] = 110

GRAN = Path("D:/GEDI_L2B_CGSM/granulos"); SAL = Path("D:/GEDI_L2B_CGSM")
U = Path("C:/LINA/UNAL 2626-1")
AOI_F = U / "AVANCE TESIS/AOI/AOI_tesis_CGSM_v1.geojson"
MAPA = U / "PERCEPCION REMOTA AVANZADA/informe2/datos/v11_mapas/mapa_pixel_2025.tif"
DPRVI = U / "RADAR/polsar_nisar/malla10m/20251216_P011/dprvi_malla10m.tif"
PUNTOS = U / "RADAR/polsar_nisar/polsar_puntos_20251216_P011.csv"

FULL_POWER_BEAMS = {"BEAM0101", "BEAM0110", "BEAM1000", "BEAM1011"}
FILL = -9999
DZ = 5.0                     # tamaño del nivel vertical de pavd_z y cover_z (m)
CLASES = {1: "agua", 2: "humedal herbáceo", 3: "manglar degradado", 4: "manglar intacto", 5: "otro", 6: "vegetación flotante"}
ZONAS = [4, 3, 2]            # las tres clases que se comparan, como los "sitios" del lab

AOI = gpd.read_file(AOI_F).to_crs(4326).union_all(); BBOX = AOI.bounds
files = sorted(GRAN.glob("GEDI02_B_*.h5"))
print("gránulos:", len(files), "| %.1f GB" % (sum(f.stat().st_size for f in files) / 1e9), "| AOI (W, S, E, N):", tuple(round(b, 3) for b in BBOX))
''')
md("""
## 1. Lectura de las variables L2B

Igual que en el lab: las coordenadas están en `geolocation/` y los perfiles (`pavd_z`, `cover_z`) son matrices de una fila por disparo y una columna por nivel de 5 m desde el suelo. Se añade `digital_elevation_model` para el filtro de la presentación. Solo se leen los disparos dentro del AOI (primero la caja, después el polígono).
""")
code(r'''
L2B_VARS = {
    "shot_number": "shot_number", "lat": "geolocation/lat_lowestmode", "lon": "geolocation/lon_lowestmode",
    "elev_lowestmode": "geolocation/elev_lowestmode", "dem": "geolocation/digital_elevation_model",
    "degrade_flag": "geolocation/degrade_flag", "solar_elevation": "geolocation/solar_elevation", "delta_time": "geolocation/delta_time",
    "l2b_quality_flag": "l2b_quality_flag", "algorithmrun_flag": "algorithmrun_flag", "sensitivity": "sensitivity",
    "cover": "cover", "pai": "pai", "fhd_normal": "fhd_normal", "rh100_cm": "rh100",
    "landsat_treecover": "land_cover_data/landsat_treecover", "pft_class": "land_cover_data/pft_class",
}
PROFILES = ["pavd_z", "cover_z"]

def read_l2b_beam(h5, beam):
    g = h5[beam]
    lat = g["geolocation/lat_lowestmode"][:]; lon = g["geolocation/lon_lowestmode"][:]
    inside = (lon >= BBOX[0]) & (lon <= BBOX[2]) & (lat >= BBOX[1]) & (lat <= BBOX[3])
    idx = np.flatnonzero(inside)
    if idx.size == 0:
        return pd.DataFrame(), {}
    i0, i1 = idx.min(), idx.max() + 1
    sel = inside[i0:i1] & contains_xy(AOI, lon[i0:i1], lat[i0:i1])
    if not sel.any():
        return pd.DataFrame(), {}
    df = pd.DataFrame({c: g[p][i0:i1][sel] for c, p in L2B_VARS.items() if p in g})
    df["beam"] = beam; df["power"] = "full" if beam in FULL_POWER_BEAMS else "coverage"
    df["shot_number"] = df["shot_number"].astype("uint64")
    return df, {p: g[p][i0:i1][sel].astype("float32") for p in PROFILES}

def read_l2b_file(path):
    frames, profs = [], {p: [] for p in PROFILES}
    with h5py.File(path, "r") as h5:
        for beam in sorted(k for k in h5 if k.startswith("BEAM")):
            df, pr = read_l2b_beam(h5, beam)
            if len(df):
                frames.append(df); [profs[p].append(pr[p]) for p in PROFILES]
    if not frames:
        return pd.DataFrame(), {}
    df = pd.concat(frames, ignore_index=True); df["granule"] = path.name
    df["rh100_m"] = df["rh100_cm"] / 100.0                                   # centímetros a metros
    df["datetime"] = pd.Timestamp("2018-01-01", tz="UTC") + pd.to_timedelta(df["delta_time"], unit="s")
    return df, {p: np.vstack(v) for p, v in profs.items()}

tables, profiles = [], {p: [] for p in PROFILES}
for f in files:
    df, pr = read_l2b_file(f)
    if len(df):
        tables.append(df); [profiles[p].append(pr[p]) for p in PROFILES]
shots = pd.concat(tables, ignore_index=True); profiles = {p: np.vstack(v) for p, v in profiles.items()}
print("disparos en el AOI:", len(shots), "| gránulos con disparos:", shots.granule.nunique(), "| pavd_z:", profiles["pavd_z"].shape)
print("fechas:", shots.datetime.min().date(), "a", shots.datetime.max().date())
''')
md("""
## 2. Clase del mapa 2025 y bloques

Cada disparo toma la clase del mapa de coberturas 2025 (v1.1, seis clases) en su coordenada, y el bloque de 12 km (UTM 18N) que usa la validación de la tesis.
""")
code(r'''
with rasterio.open(MAPA) as r:
    xs, ys = Transformer.from_crs(4326, r.crs, always_xy=True).transform(shots.lon.values, shots.lat.values)
    shots["clase"] = np.array([v[0] for v in r.sample(zip(xs, ys))])
x, y = Transformer.from_crs(4326, 32618, always_xy=True).transform(shots.lon.values, shots.lat.values)
shots["bloque12"] = (np.floor(x / 12000) * 10000 + np.floor(y / 12000)).astype(int)
shots["zona"] = shots.clase.map(CLASES).fillna("fuera del mapa")
shots.zona.value_counts()
''')
md("""
## 3. Filtros de calidad y valores de relleno

L2B usa `-9999` como relleno. El filtro principal es el del lab más la diferencia con el modelo de elevación de la presentación (|`elev_lowestmode` − `digital_elevation_model`| < 50 m). La tabla muestra también, solo como recuento, lo que quedaría con sensibilidad 0,98, disparos nocturnos y haces de potencia completa.
""")
code(r'''
def l2b_filter(df, min_sensitivity=0.95, dem_max=50.0):
    steps = [("disparos en el AOI", np.ones(len(df), bool))]
    m = (df["l2b_quality_flag"] == 1).values;                                  steps.append(("l2b_quality_flag == 1", m))
    m = m & (df["degrade_flag"] == 0).values;                                  steps.append(("degrade_flag == 0", m))
    m = m & (df["sensitivity"] >= min_sensitivity).values;                     steps.append((f"sensitivity >= {min_sensitivity}", m))
    m = m & ((df["cover"] != FILL) & (df["pai"] != FILL) & (df["fhd_normal"] != FILL) & (df["rh100_cm"] != FILL)).values
    steps.append(("cover / PAI / FHD / rh100 válidos", m))
    m = m & ((df["elev_lowestmode"] - df["dem"]).abs() < dem_max).values;      steps.append((f"|elev_lowestmode - DEM| < {dem_max:.0f} m", m))
    return m, steps

mask, steps = l2b_filter(shots)
extra = [("  + sensitivity >= 0,98", mask & (shots.sensitivity >= 0.98).values),
         ("  + disparo nocturno (solar_elevation < 0)", mask & (shots.solar_elevation < 0).values),
         ("  + haz de potencia completa", mask & (shots.power == "full").values),
         ("  + los tres", mask & (shots.sensitivity >= 0.98).values & (shots.solar_elevation < 0).values & (shots.power == "full").values)]
tabla = pd.DataFrame([(s, int(k.sum()), int((k & shots.clase.isin(ZONAS).values).sum())) for s, k in steps + extra],
                     columns=["paso", "disparos", "en manglar o herbácea"])
dif = (shots.elev_lowestmode - shots.dem)[mask]
print("elev_lowestmode - DEM en los filtrados: mediana %.2f m, p5 %.2f, p95 %.2f" % (dif.median(), dif.quantile(.05), dif.quantile(.95)))
good = shots[mask].reset_index(drop=True); good_prof = {p: v[mask] for p, v in profiles.items()}
tabla
''')
md("## 4. Resumen por clase y mapas")
code(r'''
z = good[good.clase.isin(ZONAS)]
z.groupby("zona")[["rh100_m", "cover", "pai", "fhd_normal"]].describe().T.round(2)
''')
code(r'''
gdf = gpd.GeoDataFrame(good, geometry=gpd.points_from_xy(good.lon, good.lat), crs="EPSG:4326")
borde = gpd.GeoSeries([AOI], crs="EPSG:4326")
metricas = [("rh100_m", "Altura de dosel RH100 (m)", "viridis", (0, 25)), ("cover", "Cobertura de dosel (0-1)", "Greens", (0, 1)),
            ("pai", "PAI (m²/m²)", "YlGn", (0, 4)), ("fhd_normal", "FHD", "magma", (0, 3))]
fig, axes = plt.subplots(1, 4, figsize=(18, 5.2))
sub = gdf[gdf.clase.isin(ZONAS)]
for ax, (col, etiqueta, cmap, (lo, hi)) in zip(axes, metricas):
    borde.boundary.plot(ax=ax, color="0.6", lw=0.6)
    sc = ax.scatter(sub.lon, sub.lat, c=sub[col], s=2, cmap=cmap, vmin=lo, vmax=hi, linewidths=0)
    cb = fig.colorbar(sc, ax=ax, orientation="horizontal", pad=0.08, fraction=0.05); cb.set_label(etiqueta)
    ax.set_xlabel("Longitud"); ax.set_ylabel("Latitud" if col == "rh100_m" else ""); ax.set_aspect("equal")
plt.tight_layout()
''')
code(r'''
fig, axes = plt.subplots(1, 3, figsize=(16, 4.4))
for k in ZONAS:
    s = z[z.clase == k]
    axes[0].scatter(s.rh100_m, s.pai, s=4, alpha=0.35, label=CLASES[k])
    axes[1].scatter(s.cover, s.fhd_normal, s=4, alpha=0.35, label=CLASES[k])
    axes[2].hist(s.pai, bins=40, range=(0, 5), alpha=0.5, density=True, label=CLASES[k])
axes[0].set(xlabel="RH100 (m)", ylabel="PAI (m²/m²)"); axes[1].set(xlabel="Cobertura (0-1)", ylabel="FHD"); axes[2].set(xlabel="PAI (m²/m²)", ylabel="Densidad")
axes[2].legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
print("rho de Spearman RH100 frente a PAI por clase:", {CLASES[k]: round(spearmanr(z[z.clase == k].rh100_m, z[z.clase == k].pai)[0], 3) for k in ZONAS})
plt.tight_layout()
''')
md("**Pregunta 1.** ¿Qué clase tiene el dosel más alto y más denso? ¿La relación entre altura y PAI es lineal? ¿Qué pasa con FHD cuando la cobertura está cerca de 0 o de 1?\n\n" + pend("q1"))
md("""
## 5. Transecto lidar de PAVD

Como en el lab: la corrida más larga de disparos filtrados de un mismo haz de potencia completa, aquí sobre manglar (clases 3 y 4), con sus perfiles `pavd_z` apilados como imagen: distancia a lo largo de la traza en x, altura en y.
""")
code(r'''
def along_track_distance_km(lat, lon):
    lat, lon = np.radians(lat), np.radians(lon)
    a = np.sin(np.diff(lat) / 2) ** 2 + np.cos(lat[:-1]) * np.cos(lat[1:]) * np.sin(np.diff(lon) / 2) ** 2
    return np.concatenate([[0.0], np.cumsum(2 * 6371.0 * np.arcsin(np.sqrt(a)))])

sub = good[(good.power == "full") & good.clase.isin([3, 4])]
best = None                                                       # tramo continuo más largo: disparos separados 150 m o menos
for k, g in sub.groupby(["granule", "beam"]):
    g = g.sort_values("delta_time"); d = along_track_distance_km(g.lat.values, g.lon.values)
    t = max(np.split(np.arange(len(g)), np.flatnonzero(np.diff(d) > 0.15) + 1), key=len)
    if best is None or len(t) > len(best[1]):
        best = (k, g.index.values[t])
key, idx = best; tr = good.loc[idx]
pavd = good_prof["pavd_z"][idx]; pavd = np.where(pavd < 0, np.nan, pavd)
dist = along_track_distance_km(tr.lat.values, tr.lon.values)
max_bin = 8                                                       # 0 a 40 m
fig, ax = plt.subplots(figsize=(12, 4))
im = ax.pcolormesh(dist, (np.arange(max_bin) + 0.5) * DZ, pavd[:, :max_bin].T, shading="nearest", cmap="Greens", vmin=0, vmax=np.nanpercentile(pavd, 98))
ax.plot(dist, tr.rh100_m, "k.", ms=3, label="RH100")
ax.set(xlabel="Distancia a lo largo de la traza (km)", ylabel="Altura sobre el suelo (m)")
fig.colorbar(im, ax=ax, label="PAVD (m²/m³)"); ax.legend(loc="upper left", bbox_to_anchor=(1.12, 1), frameon=False)
print("transecto:", key, "| disparos:", len(tr), "| %.1f km" % dist[-1], "| fecha:", tr.datetime.iloc[0].date(), "| clases:", tr.zona.value_counts().to_dict())
''')
md("**Pregunta 2.** ¿Se ven claros, rodales de un solo estrato y rodales con varios estratos? ¿Los puntos de RH100 quedan sobre el perfil verde?\n\n" + pend("q2"))
md("""
## 6. FHD calculado a mano

$$\\mathrm{FHD} = -\\sum_i p_i \\ln p_i, \\qquad p_i = \\frac{\\mathrm{PAVD}_i}{\\sum_j \\mathrm{PAVD}_j}$$
""")
code(r'''
def fhd_from_pavd(pavd):
    pavd = np.clip(np.asarray(pavd, dtype="float64"), 0, None); total = pavd.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = np.where(total > 0, pavd / total, 0.0); terms = np.where(p > 0, p * np.log(p), 0.0)
    return -terms.sum(axis=1)

good["fhd_mine"] = fhd_from_pavd(good_prof["pavd_z"])
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(good.fhd_normal, good.fhd_mine, s=3, alpha=0.3, color="#18794E")
lim = [0, max(good.fhd_normal.max(), good.fhd_mine.max()) * 1.05]; ax.plot(lim, lim, "k--", lw=1); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set(xlabel="fhd_normal (producto)", ylabel="FHD desde pavd_z (este notebook)")
print("Pearson r =", round(good[["fhd_normal", "fhd_mine"]].corr().iloc[0, 1], 3), "| diferencia mediana:", round((good.fhd_mine - good.fhd_normal).median(), 3))
''')
md("**Pregunta 3.** ¿Qué tan cerca están las dos estimaciones? ¿Qué podría explicar las diferencias?\n\n" + pend("q3"))
md("## 7. Perfil vertical medio por clase")
code(r'''
fig, ax = plt.subplots(figsize=(5, 6))
heights = (np.arange(good_prof["pavd_z"].shape[1]) + 0.5) * DZ
for k in ZONAS:
    m = (good.clase == k).values
    prof = np.nanmean(np.where(good_prof["pavd_z"][m] < 0, np.nan, good_prof["pavd_z"][m]), axis=0)
    ax.plot(prof, heights, lw=2.5, label=f"{CLASES[k]} (n = {m.sum():,})")
ax.set_ylim(0, 40); ax.set(xlabel="PAVD medio (m²/m³)", ylabel="Altura sobre el suelo (m)")
ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
''')
md("## 8. Exportar para SIG")
code(r'''
out = SAL / "lab2_l2b_cgsm.gpkg"
gdf_out = gpd.GeoDataFrame(good.drop(columns=["datetime"]).assign(fecha=good.datetime.dt.strftime("%Y-%m-%d")),
                           geometry=gpd.points_from_xy(good.lon, good.lat), crs="EPSG:4326")
gdf_out.to_file(out, layer="gedi_l2b", driver="GPKG"); print("guardado", out, "|", len(gdf_out), "disparos")
''')
md("""
## 9. P12 (preregistrada): ¿el DpRVI de NISAR sigue la cobertura de GEDI donde no sigue la altura?

Preregistro: `polsar_nisar/PREREGISTRO_dprvi_gedi_cover.md`, fijado antes de leer el DpRVI en estas huellas. Conjunto principal: disparos filtrados en humedal herbáceo, manglar degradado e intacto. Regla: el DpRVI sigue la cobertura si rho(cover) ≥ 0,30 con IC que excluye cero, y la sigue más que a la altura si rho(cover) − rho(rh100) > 0,10 con IC que excluye cero (remuestreo pareado de bloques de 12 km, 2.000, semilla 42).
""")
code(r'''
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

pts = pd.read_csv(PUNTOS); px, _ = leer_dprvi(pts.lon, pts.lat)
dmax = np.nanmax(np.abs(px - pts.dprvi.values)); nan_dif = int((np.isnan(px) != np.isnan(pts.dprvi.values)).sum())
print("contraprueba (a): diferencia máxima con polsar_puntos %.2e, NaN distintos %d" % (dmax, nan_dif))
assert dmax < 1e-4 and nan_dif == 0, "el lector del DpRVI no reproduce la extracción de los 880 puntos"
good["dprvi"], good["dprvi_3x3"] = leer_dprvi(good.lon, good.lat)
''')
code(r'''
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

filas = []
for conj, clases in (("principal: herbácea, degradado, intacto", [2, 3, 4]), ("secundario: solo manglar", [3, 4])):
    for ref in ("dprvi", "dprvi_3x3"):
        d = good[good.clase.isin(clases) & np.isfinite(good[ref])].reset_index(drop=True)
        r0, bs = rho_bloques(d, ["cover", "pai", "rh100_m"], ref)
        ic = lambda a: (np.percentile(a, 2.5), np.percentile(a, 97.5))
        f = dict(conjunto=conj, dprvi=ref, n=len(d), bloques=d.bloque12.nunique())
        for v in ("cover", "pai", "rh100_m"):
            f["rho_" + v] = round(r0[v], 3); f["ic_" + v] = "%.3f a %.3f" % ic(bs[v])
        for v in ("cover", "pai"):
            dd = bs[v] - bs["rh100_m"]; f["dif_%s_rh100" % v] = round(r0[v] - r0["rh100_m"], 3); f["ic_dif_%s" % v] = "%.3f a %.3f" % ic(dd)
            f["_lo_" + v], f["_lo_dif_" + v] = ic(bs[v])[0], ic(dd)[0]
        filas.append(f)
T = pd.DataFrame(filas)
d0 = good[good.clase.isin([2, 3, 4]) & np.isfinite(good.dprvi)]
rb = spearmanr(d0.dprvi, np.random.default_rng(0).permutation(d0.cover.values))[0]
print("contraprueba (b): cover barajado, rho = %.3f" % rb); assert abs(rb) < 0.05, "cover barajado con |rho| >= 0,05"
p = T.iloc[0]
sigue = p.rho_cover >= 0.30 and p._lo_cover > 0
mas = sigue and p.dif_cover_rh100 > 0.10 and p._lo_dif_cover > 0
print("regla P12 (principal, píxel): el DpRVI %s la cobertura; %s" % ("SIGUE" if sigue else "NO sigue", "la sigue más que a la altura" if mas else "no se demuestra que la siga más que a la altura"))
T.drop(columns=[c for c in T.columns if c.startswith("_")]).to_csv(U / "RADAR/polsar_nisar/dprvi_gedi_cover.csv", index=False)
T.drop(columns=[c for c in T.columns if c.startswith("_")])
''')
md("**Resultado de P12.**\n\n" + pend("p12"))
md("## 10. ¿Qué se lleva al informe y a la tesis?\n\n" + pend("informe"))

nb = nbf.v4.new_notebook(); nb["cells"] = C
nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbf.write(nb, AQUI / "Lab2_GEDI_L2B_CGSM.ipynb"); print("escrito Lab2_GEDI_L2B_CGSM.ipynb,", len(C), "celdas")
