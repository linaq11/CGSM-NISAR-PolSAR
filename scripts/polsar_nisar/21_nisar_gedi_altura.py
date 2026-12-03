# -*- coding: utf-8 -*-
r"""P11, PREREGISTRO_nisar_gedi_altura.md (2026-11-19): ¿NISAR predice la altura de dosel GEDI (rh98) del manglar de la CGSM,
y mejor que Sentinel-1 y Sentinel-2? Mismas huellas, píxeles, modelo y validación que
PERCEPCION REMOTA AVANZADA/enmapbox_agb/06_gedi_regresion.py (Random Forest de 100 árboles, bloques de 12 km con búfer de
2,6 km, 5 repeticiones). Brazos: s2, nisar, s1, s2_nisar, s2_s1, con los mismos pliegues por repetición.
Contrapruebas: (a) lector NISAR contra polsar_puntos_20251216_P011.csv; (b) s2 reproduce R2 0,363; (c) rh98 barajado.
SALIDAS: nisar_gedi_metricas.csv, nisar_gedi_rho.csv, nisar_gedi_resultado.txt (caché S1: nisar_gedi_s1_px.csv)
USO: python -X utf8 21_nisar_gedi_altura.py
"""
import importlib.util
import os

os.environ["PROJ_DATA"] = os.path.join(importlib.util.find_spec("rasterio").submodule_search_locations[0], "proj_data"); os.environ["PROJ_LIB"] = os.environ["PROJ_DATA"]
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold

AQUI = Path(__file__).resolve().parent; PRA = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA"); AGB = PRA / "enmapbox_agb"
spec = importlib.util.spec_from_file_location("v25", PRA / "informe2" / "01_variables_2025.py"); V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
F_S2 = V.F_S2; REPS = [0, 1, 2, 3, 4]; BUFER = 2600
VARS_N = ["C11", "C22", "H", "alfa", "dprvi"]
RAIZ_S1 = "projects/basic-buttress-338101/assets/cgsm_datacube_v1/s1/"; MESES = ["2025%02d" % m for m in range(1, 13)]
MB = [m + "_" + b for m in MESES for b in ("VV", "VH")]
A9377 = Transformer.from_crs(4326, 9377, always_xy=True)


def preparar(d, anios):
    """Igual que preparar() de 06_gedi_regresion.py."""
    d = d[d.anio.astype(str).isin(anios)] if anios else d
    d = d.dropna(subset=F_S2)
    g = d.groupby(["lon", "lat"], as_index=False).agg(rh98=("rh98", "mean"), x=("x", "first"), y=("y", "first"), clase=("clase", "first"), **{c: (c, "first") for c in F_S2})
    g["bloque12"] = (np.floor(g.x / 12000) * 10000 + np.floor(g.y / 12000)).astype(int)
    return g.reset_index(drop=True)


def leer_nisar(lon, lat, fecha):
    """Valor en el píxel de 10 m que contiene el punto y media 3 x 3 (nan si falta), para las cinco capas de malla10m."""
    x, y = A9377.transform(np.asarray(lon), np.asarray(lat)); out = {}
    for v in VARS_N:
        with rasterio.open(AQUI / "malla10m" / ("%s_P011" % fecha) / ("%s_malla10m.tif" % v)) as src:
            a = src.read(1).astype(np.float64); r, c = rasterio.transform.rowcol(src.transform, x, y); r, c = np.asarray(r), np.asarray(c)
        ok = (r >= 1) & (c >= 1) & (r < a.shape[0] - 1) & (c < a.shape[1] - 1)
        px = np.full(len(r), np.nan); m3 = np.full(len(r), np.nan)
        px[ok] = a[r[ok], c[ok]]
        win = np.stack([a[r[ok] + dr, c[ok] + dc] for dr in (-1, 0, 1) for dc in (-1, 0, 1)], 1)
        with np.errstate(all="ignore"):
            m3[ok] = np.nanmean(win, 1)
        out[v] = px; out[v + "_3x3"] = m3
    t = pd.DataFrame(out)
    for s in ("", "_3x3"):
        t["hhhv" + s] = t["C11" + s] - t["C22" + s]
    return t


def s1_px(g):
    f = AQUI / "nisar_gedi_s1_px.csv"
    if f.exists():
        return pd.read_csv(f)
    import ee
    ee.Initialize(project="basic-buttress-338101"); ee.data.setDeadline(240000)
    ims = []
    for m in MESES:
        im = ee.Image(RAIZ_S1 + m).select(["VV", "VH"]); ims.append(im.updateMask(im.gt(-40)).rename([m + "_VV", m + "_VH"]))
    pila = ee.Image.cat(ims); filas = []
    for i in range(0, len(g), 1000):
        sub = g.iloc[i:i + 1000]
        fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"k": int(k)}) for k, r in sub.iterrows()])
        rr = pila.reduceRegions(fc, ee.Reducer.first(), 10).getInfo()["features"]
        filas += [dict(k=x["properties"]["k"], **{"px_" + b: x["properties"].get(b) for b in MB}) for x in rr]; print("S1: %d de %d" % (min(i + 1000, len(g)), len(g)), flush=True)
    t = pd.DataFrame(filas).sort_values("k"); t.to_csv(f, index=False); return t


def rasgos_s1(t):
    """Las 14 variables S1 de rasgos() de informe2_ampliada/24_s1_entrada.py."""
    gg = lambda m, b: t["px_" + m + "_" + b].astype(float); out = {}
    for est, ms in (("seca", ["202501", "202502", "202503"]), ("humeda", ["202509", "202510", "202511"])):
        vv = pd.concat([gg(m, "VV") for m in ms], axis=1).median(1); vh = pd.concat([gg(m, "VH") for m in ms], axis=1).median(1)
        out["s1_" + est + "_VV"], out["s1_" + est + "_VH"], out["s1_" + est + "_VHmVV"] = vv, vh, vh - vv
    for b in ("VV", "VH"):
        a = pd.concat([gg(m, b) for m in MESES], axis=1)
        out["s1_min_" + b], out["s1_max_" + b], out["s1_amp_" + b], out["s1_sd_" + b] = a.min(1), a.max(1), a.max(1) - a.min(1), a.std(1)
    return pd.DataFrame(out)


def oof(g, cols, k, yv=None):
    X, y = g[cols].to_numpy(float), (g.rh98.to_numpy(float) if yv is None else yv); p = np.full(len(g), np.nan); xy = g[["x", "y"]].to_numpy()
    for tr, te in GroupKFold(5, shuffle=True, random_state=k).split(X, y, groups=g.bloque12):
        dmin, _ = cKDTree(xy[te]).query(xy[tr]); tr = tr[dmin >= BUFER]
        p[te] = RandomForestRegressor(n_estimators=100, random_state=k, n_jobs=-1).fit(X[tr], y[tr]).predict(X[te])
    return p


def r2(y, p): return float(1 - np.sum((p - y) ** 2) / np.sum((y - y.mean()) ** 2))
def rmse(y, p): return float(np.sqrt(np.mean((p - y) ** 2)))
def lectura(r): return "predice la altura" if r >= 0.5 else "señal débil" if r >= 0.25 else "no predice"


def supera(a, b):
    dif = np.asarray(a) - np.asarray(b); return bool(np.median(dif) > 0.05 and (dif > 0).sum() >= 4), float(np.median(dif)), int((dif > 0).sum())


assert supera([0.4] * 5, [0.3] * 5)[0] and not supera([0.33] * 5, [0.3] * 5)[0] and not supera([0.4, 0.4, 0.4, 0.2, 0.2], [0.3] * 5)[0], "la regla de comparación no discrimina"


def main():
    lin = []
    # (a) lector NISAR contra la extracción de 02 en los 880 puntos
    pts = pd.read_csv(AQUI / "polsar_puntos_20251216_P011.csv"); t = leer_nisar(pts.lon, pts.lat, "20251216")
    da = max(np.nanmax(np.abs(t.C11.values - pts.C11.values)), np.nanmax(np.abs(t.dprvi.values - pts.dprvi.values)))
    nan_dif = int((np.isnan(t.C11.values) != np.isnan(pts.C11.values)).sum())
    lin.append("contraprueba (a): diferencia máxima C11/DpRVI con polsar_puntos %.2e, NaN distintos %d" % (da, nan_dif)); print(lin[-1], flush=True)
    assert da < 1e-4 and nan_dif == 0, "el lector de NISAR no reproduce la extracción de 02"
    # huellas y S2 de gedi_cgsm
    g = preparar(pd.read_csv(AGB / "salidas" / "gedi_cgsm_variables.csv"), ["2024", "2025"])
    lin.append("huellas 2024-2025: %d píxeles, %d bloques" % (len(g), g.bloque12.nunique()))
    # (b) s2 sobre el conjunto completo reproduce 0,363
    r2b = [r2(g.rh98.to_numpy(float), oof(g, F_S2, k)) for k in REPS]
    lin.append("contraprueba (b): s2 en el conjunto completo, R2 por bloques mediana %.3f (gedi_cgsm 0,363)" % np.median(r2b)); print(lin[-1], flush=True)
    assert abs(np.median(r2b) - 0.363) <= 0.005, "s2 no reproduce gedi_cgsm"
    # NISAR (16-dic y 4-dic) y S1
    for fecha, suf in (("20251216", "16"), ("20251204", "04")):
        t = leer_nisar(g.lon, g.lat, fecha); t.columns = [c + "_" + suf for c in t.columns]; g = pd.concat([g, t], axis=1)
    g = pd.concat([g, rasgos_s1(s1_px(g).set_index("k").loc[g.index].reset_index(drop=True))], axis=1)
    NIS = lambda suf, w="": ["%s%s_%s" % (v, w, suf) for v in ("C11", "C22", "hhhv", "H", "alfa", "dprvi")]
    S1 = [c for c in g.columns if c.startswith("s1_")]; assert len(S1) == 14
    variantes = {"principal": NIS("16"), "3x3": NIS("16", "_3x3"), "04dic": NIS("04")}
    filas, comps = [], []
    for nom, NI in variantes.items():
        c = g.dropna(subset=F_S2 + NI + S1).reset_index(drop=True); y = c.rh98.to_numpy(float)
        brazos = {"s2": F_S2, "nisar": NI, "s1": S1, "s2_nisar": F_S2 + NI, "s2_s1": F_S2 + S1}
        R = {b: [] for b in brazos}
        for k in REPS:
            for b, cols in brazos.items():
                p = oof(c, cols, k); R[b].append(r2(y, p)); filas.append(dict(variante=nom, brazo=b, rep=k, n=len(c), r2=R[b][-1], rmse=rmse(y, p)))
        lin.append("%s: %d píxeles completos, %d bloques | %s" % (nom, len(c), c.bloque12.nunique(), " | ".join("%s R2 %.3f (%s)" % (b, np.median(v), lectura(np.median(v))) for b, v in R.items())))
        for a, b in (("nisar", "s2"), ("nisar", "s1"), ("s1", "nisar"), ("s2_nisar", "s2"), ("s2_s1", "s2")):
            ok, dm, npos = supera(R[a], R[b]); comps.append(dict(variante=nom, a=a, b=b, dif_r2_mediana=round(dm, 3), reps_positivas=npos, supera=ok))
        print(lin[-1], flush=True)
        if nom == "principal":
            yb = np.random.default_rng(0).permutation(y); r2s = r2(yb, oof(c, NI, 0, yb))
            lin.append("contraprueba (c): nisar con rh98 barajado, R2 por bloques %.3f" % r2s); print(lin[-1], flush=True)
            assert r2s <= 0.05, "rh98 barajado con R2 > 0,05: posible fuga"
            rng = np.random.default_rng(42); bl = c.bloque12.to_numpy(); ub = np.unique(bl); rho = []
            for v in NI:
                r0 = spearmanr(c[v], y)[0]; bs = []
                for _ in range(2000):
                    idx = np.concatenate([np.flatnonzero(bl == u) for u in rng.choice(ub, len(ub))]); bs.append(spearmanr(c[v].values[idx], y[idx])[0])
                rho.append(dict(variable=v, rho=round(r0, 3), lo=round(np.percentile(bs, 2.5), 3), hi=round(np.percentile(bs, 97.5), 3)))
            pd.DataFrame(rho).to_csv(AQUI / "nisar_gedi_rho.csv", index=False); lin.append("Spearman con rh98 (principal): " + "; ".join("%s %.3f [%.3f; %.3f]" % (r["variable"], r["rho"], r["lo"], r["hi"]) for r in rho))
    C = pd.DataFrame(comps); lin.append(C.to_string(index=False))
    pd.DataFrame(filas).to_csv(AQUI / "nisar_gedi_metricas.csv", index=False); C.to_csv(AQUI / "nisar_gedi_comparaciones.csv", index=False)
    (AQUI / "nisar_gedi_resultado.txt").write_text("\n".join(lin), encoding="utf-8"); print("\n".join(lin[-3:]), flush=True)


if __name__ == "__main__":
    main()
