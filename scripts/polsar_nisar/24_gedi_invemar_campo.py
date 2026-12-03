"""Altura GEDI L2A frente a las parcelas de campo de INVEMAR en la CGSM (chequeo descriptivo).

Sigue PREREGISTRO_gedi_invemar_campo.md. Lee los árboles de INVEMAR desde la API de GBIF y los
disparos GEDI L2A de las tablas vectoriales de Earth Engine. Escribe gedi_invemar_campo.csv
(un renglón por disparo) y gedi_invemar_campo.txt (resumen).

USO: python 24_gedi_invemar_campo.py
"""
from pathlib import Path

import ee
import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
DATASET = "c1946c8c-830f-4cd9-999d-b05f5b1fc968"
BOX = {"decimalLatitude": "10.548,11.091", "decimalLongitude": "-74.86,-74.205"}   # CGSM, la misma caja de GEDI
MOF = "http://rs.tdwg.org/dwc/terms/"


def arboles() -> pd.DataFrame:
    cache = HERE / "invemar_arboles_cgsm.csv"
    if cache.exists():
        return pd.read_csv(cache)
    recs, off = [], 0
    while True:
        r = requests.get("https://api.gbif.org/v1/occurrence/search",
                         params={"datasetKey": DATASET, "limit": 300, "offset": off, **BOX}, timeout=60).json()
        recs += r["results"]
        off += 300
        if r["endOfRecords"]:
            break
    s = requests.Session()

    def medidas(key):
        v = s.get(f"https://api.gbif.org/v1/occurrence/{key}/verbatim", timeout=60).json()
        return {e.get(MOF + "measurementType"): e.get(MOF + "measurementValue")
                for e in next(iter(v.get("extensions", {}).values()), [])}

    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(12) as ex:
        ms = list(ex.map(medidas, [x["key"] for x in recs]))
    rows = [{"gbif_key": x["key"], "lon": x["decimalLongitude"], "lat": x["decimalLatitude"], "anio": x.get("year"),
             "estacion": (x.get("locality") or "").split(",")[-1].strip(),
             "especie": x.get("scientificName"), "estado": m.get("Estado"),
             "altura_m": float(m["Altura"]) if m.get("Altura") not in (None, "") else np.nan}
            for x, m in zip(recs, ms)]
    out = pd.DataFrame(rows)
    out.to_csv(cache, index=False, encoding="utf-8")
    return out


def disparos(est: pd.DataFrame) -> pd.DataFrame:
    ee.Initialize(project="basic-buttress-338101")
    pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat])) for r in est.itertuples()])
    area = pts.geometry().buffer(100)
    tablas = ee.FeatureCollection("LARSE/GEDI/GEDI02_A_002_INDEX").filterBounds(area).aggregate_array("table_id").getInfo()
    out = []
    for t in tablas:
        fc = (ee.FeatureCollection(t).filterBounds(area).filter(ee.Filter.eq("quality_flag", 1))
              .filter(ee.Filter.eq("degrade_flag", 0)).filter(ee.Filter.gte("sensitivity", 0.95)))
        for f in fc.getInfo()["features"]:
            lo, la = f["geometry"]["coordinates"]
            p = f["properties"]
            out.append({"g_lon": lo, "g_lat": la, "rh98": p["rh98"], "sensibilidad": p["sensitivity"],
                        "fecha": pd.Timestamp("2018-01-01") + pd.to_timedelta(p["delta_time"], unit="s")})
    return pd.DataFrame(out)


def main() -> None:
    a = arboles()
    vivos = a[(a.estado == "Vivo") & a.altura_m.notna()]
    est = (vivos.groupby(["lon", "lat", "estacion", "anio"]).altura_m
           .agg(n="size", p90=lambda s: s.quantile(0.9), minimo="min", maximo="max").reset_index())
    g = disparos(est)
    from pyproj import Transformer
    tr = Transformer.from_crs(4326, 32618, always_xy=True)
    ex, ey = tr.transform(est.lon.values, est.lat.values)
    gx, gy = tr.transform(g.g_lon.values, g.g_lat.values)
    d = np.hypot(np.subtract.outer(gx, ex), np.subtract.outer(gy, ey))
    j = d.argmin(axis=1)
    g["dist_m"] = d[np.arange(len(g)), j]
    for c in ("estacion", "anio", "n", "p90", "minimo", "maximo"):
        g[c] = est[c].values[j]
    g = g[g.dist_m <= 100].sort_values("dist_m").reset_index(drop=True)
    g["dif_m"] = g.rh98 - g.p90
    g["dentro_rango"] = (g.rh98 >= g.minimo) & (g.rh98 <= g.maximo)
    g.to_csv(HERE / "gedi_invemar_campo.csv", index=False)

    lines = [f"Árboles en la caja de la CGSM: {len(a)}; vivos con altura: {len(vivos)}; estaciones: {len(est)}",
             f"Altura de árboles vivos: mediana {vivos.altura_m.median():.1f} m, P90 {vivos.altura_m.quantile(.9):.1f} m, máximo {vivos.altura_m.max():.1f} m"]
    for lim in (100, 50):
        s = g[g.dist_m <= lim]
        if len(s) == 0:
            lines.append(f"<= {lim} m: sin disparos")
            continue
        lines.append(f"<= {lim} m: {len(s)} disparos en {s.estacion.nunique()} estaciones; sensibilidad >= 0,98: {int((s.sensibilidad >= 0.98).sum())}; "
                     f"RH98 - P90 de la estación: mediana {s.dif_m.median():+.1f} m, rango {s.dif_m.min():+.1f} a {s.dif_m.max():+.1f} m; "
                     f"RH98 dentro del rango de la estación: {int(s.dentro_rango.sum())} de {len(s)}")
    lines.append("Descriptivo: no compara 0,95 contra 0,98 (ver preregistro).")
    (HERE / "gedi_invemar_campo.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(g[["estacion", "anio", "dist_m", "rh98", "sensibilidad", "p90", "minimo", "maximo", "dif_m"]].round(2).to_string())


if __name__ == "__main__":
    main()
