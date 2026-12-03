# -*- coding: utf-8 -*-
"""P6b (preregistrado el 2026-11-23, PLAN_polsar_nisar_cgsm.md sección 4i; copia congelada en preregistros/): log-cociente
de HV frente al cambio observado en Sentinel-2.

|ΔNDVI| entre el 6-dic (sensibilidad: 3-dic) y el 16-dic de 2025, NDVI de S2 SR en media 3 x 3 a 10 m, solo puntos con SCL
4 a 7 en las dos fechas; población: agua y vegetación flotante (v1.1). Radar: |LR| centrado de P6 (C22, píxel; sensibilidad
3 x 3). Principal: rho de Spearman con IC por bloques de 12 km (2.000, semilla 20261123). Secundaria: AUC de |LR| para
|ΔNDVI| > 0,20 frente a < 0,05. Contraprueba: |ΔNDVI| barajado.
USO: python -X utf8 29_p6b_cambio_observado.py  ->  p6b_ndvi_puntos.csv (caché), p6b_resultados.csv, p6b_resultado.txt
"""
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.stats import mannwhitneyu, spearmanr

AQUI = Path(__file__).resolve().parent
SEMILLA, NB = 20261123, 2000
FECHAS = ("2025-12-03", "2025-12-06", "2025-12-16")


def ndvi_puntos(d):
    cache = AQUI / "p6b_ndvi_puntos.csv"
    if cache.exists():
        print("leído:", cache.name); return pd.read_csv(cache)
    import ee
    ee.Initialize(project="basic-buttress-338101"); ee.data.setDeadline(240000)
    fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"id": int(r.id)}) for r in d.itertuples()])
    bandas = []
    for f in FECHAS:
        col = ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED").filterBounds(fc.geometry()).filterDate(f, ee.Date(f).advance(1, "day"))
        im = col.mosaic()
        nd = im.normalizedDifference(["B8", "B4"]).reproject(col.first().select("B4").projection())
        k = f.replace("-", "")
        bandas += [nd.focal_mean(1, "square", "pixels").rename("ndvi3_" + k),
                   im.select("SCL").remap([4, 5, 6, 7], [1, 1, 1, 1], 0).rename("clara_" + k)]
    r = ee.Image.cat(bandas).reduceRegions(fc, ee.Reducer.first(), 10).getInfo()["features"]
    t = pd.DataFrame([x["properties"] for x in r]); t.to_csv(cache, index=False); print("escrito:", cache.name, t.shape); return t


def rho_bloques(x, y, bl, rng):
    u = np.unique(bl); b = []
    for _ in range(NB):
        sel = np.concatenate([np.flatnonzero(bl == k) for k in rng.choice(u, len(u))])
        b.append(spearmanr(x[sel], y[sel]).statistic)
    return np.nanpercentile(b, [2.5, 97.5])


def main():
    a = pd.read_csv(AQUI / "polsar_puntos_20251204_P011.csv").set_index("id"); b = pd.read_csv(AQUI / "polsar_puntos_20251216_P011.csv").set_index("id")
    d = pd.DataFrame({"c": b.clase_final_v11, "lon": b.lon, "lat": b.lat})
    for suf in ("", "_3x3"):
        lr = b["C22" + suf] - a["C22" + suf]; d["abs_lr" + suf] = (lr - lr.median()).abs()   # centrado como P6, con los 880
    x, y = Transformer.from_crs(4326, 9377, always_xy=True).transform(d.lon.values, d.lat.values)
    d["bloque"] = (np.floor(x / 12000).astype(int)).astype(str) + "_" + (np.floor(y / 12000).astype(int)).astype(str)
    t = ndvi_puntos(d.reset_index()[["id", "lon", "lat"]]).set_index("id")
    d = d.join(t)
    rng = np.random.default_rng(SEMILLA); filas = []
    for nom, f1, clases, col in (("principal: 6-dic, agua + flotante, píxel", "20251206", ["agua", "vegetacion_flotante"], "abs_lr"),
                                 ("3-dic en lugar de 6-dic", "20251203", ["agua", "vegetacion_flotante"], "abs_lr"),
                                 ("C22 3x3", "20251206", ["agua", "vegetacion_flotante"], "abs_lr_3x3"),
                                 ("solo vegetación flotante", "20251206", ["vegetacion_flotante"], "abs_lr")):
        s = d[d.c.isin(clases) & (d["clara_" + f1] == 1) & (d.clara_20251216 == 1)].copy()
        s["dndvi"] = (s.ndvi3_20251216 - s["ndvi3_" + f1]).abs(); s = s.dropna(subset=["dndvi", col])
        r = spearmanr(s[col], s.dndvi).statistic; lo, hi = rho_bloques(s[col].values, s.dndvi.values, s.bloque.values, rng)
        ca, es = s.loc[s.dndvi > 0.20, col], s.loc[s.dndvi < 0.05, col]
        auc = mannwhitneyu(ca, es).statistic / (len(ca) * len(es)) if len(ca) and len(es) else np.nan
        bar = spearmanr(s[col], rng.permutation(s.dndvi.values)).statistic
        filas.append(dict(variante=nom, n=len(s), n_bloques=s.bloque.nunique(), rho=r, ic_lo=lo, ic_hi=hi, n_cambio=len(ca), n_estable=len(es),
                          auc_cambio_estable=auc, rho_barajado=bar, mediana_dndvi=s.dndvi.median()))
    R = pd.DataFrame(filas); R.to_csv(AQUI / "p6b_resultados.csv", index=False)
    p = R.iloc[0]
    regla = "sigue el cambio observado" if (p.rho >= 0.30 and p.ic_lo > 0) else ("no lo sigue" if (p.rho < 0.10 or p.ic_lo <= 0) else "señal débil")
    txt = [R.to_string(index=False), "", "Regla preregistrada, principal: %s" % regla]
    (AQUI / "p6b_resultado.txt").write_text("\n".join(txt), encoding="utf-8"); print("\n".join(txt))


if __name__ == "__main__":
    main()
