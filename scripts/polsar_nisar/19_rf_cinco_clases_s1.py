# -*- coding: utf-8 -*-
r"""P5b del plan (preregistrado el 2026-11-19, PLAN_polsar_nisar_cgsm.md sección 4e): P5 en cinco clases y con Sentinel-1
como brazo. Mismo diseño que 06_rf_polsar.py (880 puntos v1.3, pliegues de 12 km, búfer de 2,6 km, Random Forest de
40_ablacion_entradas, permutación por bloques de 5.000 con semilla 20261026). Leyenda de cinco clases: humedal herbáceo y
manglar degradado unidos en "abierto".

Brazos: nisar (6), s1 (14, píxel, de informe2_ampliada/24_s1_entrada.py), union (94), union_nisar, union_s1,
union_nisar_s1. Contrastes con Holm sobre los tres en la variante principal: (a) nisar − s1, (b) union_nisar − union,
(c) union_s1 − union. Variante principal: NISAR 16-dic por píxel, etiquetas v1.3. Sensibilidades: 4-dic, dos fechas,
3 x 3 y etiquetas v1.1 de los mismos puntos.

Sentinel-1 de los 60 puntos de la tercera ronda: se extrae del mismo cubo y con el mismo reductor que 24_s1_entrada.py
(caché s1_px_ronda3.csv en esta carpeta).
SALIDAS: rf_5c_s1_resultados.csv, rf_5c_s1_contrastes.csv, rf_5c_s1_f1_clases.csv
USO: python -X utf8 19_rf_cinco_clases_s1.py
"""
import importlib.util
import os

os.environ["PROJ_DATA"] = os.path.join(importlib.util.find_spec("rasterio").submodule_search_locations[0], "proj_data"); os.environ["PROJ_LIB"] = os.environ["PROJ_DATA"]
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import f1_score

AQUI = Path(__file__).resolve().parent
PRA = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA"); R3 = PRA / "informe2_ronda3"; AMP = PRA / "informe2_ampliada"
MUESTRA = Path("C:/LINA/UNAL 2626-1/AVANCE TESIS/MUESTRA_2025")
UNE = {"humedal_herbaceo": "abierto", "manglar_degradado": "abierto"}
CLASES = ["abierto", "agua", "manglar_intacto", "otro", "vegetacion_flotante"]; BUFER = 2600
RAIZ_S1 = "projects/basic-buttress-338101/assets/cgsm_datacube_v1/s1/"; MESES = ["2025%02d" % m for m in range(1, 13)]
MB = [m + "_" + b for m in MESES for b in ("VV", "VH")]


def mod(n, f):
    s = importlib.util.spec_from_file_location(n, f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def holm(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); adj = np.empty(m); run = 0.0
    for k, i in enumerate(o):
        run = max(run, (m - k) * p[i]); adj[i] = min(1.0, run)
    return adj


def s1_pixel(d):
    """Las 24 bandas mensuales de S1 por píxel: las de 24_s1_entrada.py para 820 puntos y, para los que falten, la misma
    extracción en Earth Engine (pila mensual VV/VH, máscara > −40 dB, reductor first a 10 m)."""
    t = pd.read_csv(AMP / "s1_2025_puntos.csv")[["id"] + ["px_" + k for k in MB]]
    falta = d[~d.id.isin(t.id)][["id", "lon", "lat"]]
    cache = AQUI / "s1_px_ronda3.csv"
    if len(falta):
        if cache.exists():
            r3 = pd.read_csv(cache)
        else:
            import ee
            ee.Initialize(project="basic-buttress-338101"); ee.data.setDeadline(240000)
            ims = []
            for m in MESES:
                im = ee.Image(RAIZ_S1 + m).select(["VV", "VH"]); ims.append(im.updateMask(im.gt(-40)).rename([m + "_VV", m + "_VH"]))
            pila = ee.Image.cat(ims)
            fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.lon, r.lat]), {"id": int(r.id)}) for r in falta.itertuples()])
            rr = pila.reduceRegions(fc, ee.Reducer.first(), 10).getInfo()["features"]
            r3 = pd.DataFrame([dict(id=x["properties"]["id"], **{"px_" + k: x["properties"].get(k) for k in MB}) for x in rr])
            r3.to_csv(cache, index=False)
        print("S1 extraído en Earth Engine para %d puntos (caché %s)" % (len(r3), cache.name), flush=True)
        t = pd.concat([t, r3], ignore_index=True)
    assert set(d.id) <= set(t.id), "faltan puntos sin Sentinel-1"
    return t


def rasgos(t):
    """Las 14 variables S1 por píxel, con la misma definición que rasgos() de 24_s1_entrada.py."""
    g = lambda m, b: t["px_" + m + "_" + b].astype(float)
    out = {"id": t.id}
    for est, ms in (("seca", ["202501", "202502", "202503"]), ("humeda", ["202509", "202510", "202511"])):
        vv = pd.concat([g(m, "VV") for m in ms], axis=1).median(1); vh = pd.concat([g(m, "VH") for m in ms], axis=1).median(1)
        out["s1_" + est + "_VV"], out["s1_" + est + "_VH"], out["s1_" + est + "_VHmVV"] = vv, vh, vh - vv
    for b in ("VV", "VH"):
        a = pd.concat([g(m, b) for m in MESES], axis=1)
        out["s1_min_" + b], out["s1_max_" + b] = a.min(1), a.max(1)
        out["s1_amp_" + b], out["s1_sd_" + b] = a.max(1) - a.min(1), a.std(1)
    return pd.DataFrame(out)


def nisar(fecha, suf):
    r = pd.read_csv(AQUI / ("polsar_puntos_%s_P011.csv" % fecha)); t = "_3x3" if suf == "3x3" else ""
    return pd.DataFrame({"id": r.id, "hh_" + fecha: r["C11" + t], "hv_" + fecha: r["C22" + t], "hhhv_" + fecha: r["C11" + t] - r["C22" + t],
                         "H_" + fecha: r["H" + t], "alfa_" + fecha: r["alfa" + t], "dprvi_" + fecha: r["dprvi" + t]})


def main():
    v01 = mod("v01", R3 / "01_variables_2025.py"); abl = mod("abl", MUESTRA / "40_ablacion_entradas.py"); abl.N_REP = 5000
    OPT = v01.F_S2 + v01.F_AE; d0 = pd.read_csv(R3 / "variables_2025_puntos.csv")
    print("puntos", len(d0), "etiquetas v1.3", d0.clase_final.value_counts().to_dict(), flush=True)
    for c in OPT:
        if d0[c].isna().any(): d0[c] = d0[c].fillna(d0[c].median())
    s1 = rasgos(s1_pixel(d0)); S1 = [c for c in s1.columns if c != "id"]; assert len(S1) == 14
    d0 = d0.merge(s1, on="id", how="left")
    for c in S1: d0[c] = d0[c].fillna(d0[c].median())
    v11 = pd.read_csv(MUESTRA / "etiquetas_2025_ampliada3.csv")[["id", "clase_final_v11"]]
    d0 = d0.merge(v11, on="id", how="left"); assert d0.clase_final_v11.notna().all(), "puntos sin etiqueta v1.1"
    d0["y13"] = d0.clase_final.replace(UNE); d0["y11"] = d0.clase_final_v11.replace(UNE)
    assert sorted(d0.y13.unique()) == CLASES and sorted(d0.y11.unique()) == CLASES
    print("cinco clases v1.3", d0.y13.value_counts().to_dict(), "| v1.1", d0.y11.value_counts().to_dict(), flush=True)

    variantes = [("principal", "pixel", ["20251216"], "y13"), ("04dic", "pixel", ["20251204"], "y13"), ("2fechas", "pixel", ["20251204", "20251216"], "y13"),
                 ("3x3", "3x3", ["20251216"], "y13"), ("v1.1", "pixel", ["20251216"], "y11")]
    filas, cons, f1s = [], [], []
    for nom, suf, fechas, ycol in variantes:
        d = d0.copy(); RAD = []
        for f in fechas:
            r = nisar(f, suf); d = d.merge(r, on="id", how="left"); RAD += [c for c in r.columns if c != "id"]
        for c in RAD: d[c] = d[c].fillna(d[c].median())
        d["clase_final"] = d[ycol]                     # oof() de abl entrena con clase_final
        y, bl = d.clase_final.to_numpy(), d.bloque12.to_numpy(); rng = np.random.default_rng(20261026)
        brazos = {"nisar": RAD, "s1": S1, "union": OPT, "union_nisar": OPT + RAD, "union_s1": OPT + S1, "union_nisar_s1": OPT + RAD + S1}
        P = {k: abl.oof(d, cols, BUFER) for k, cols in brazos.items()}
        m = {k: abl.macro(y, p, CLASES) for k, p in P.items()}
        filas.append(dict(variante=nom, **{"macro_f1_" + k: round(v, 3) for k, v in m.items()}))
        for k, p in P.items():
            f1s.append(dict(variante=nom, brazo=k, **{c: round(x, 3) for c, x in zip(CLASES, f1_score(y, p, labels=CLASES, average=None, zero_division=0))}))
        for cid, a, b in (("a", "nisar", "s1"), ("b", "union_nisar", "union"), ("c", "union_s1", "union")):
            dif, pv = abl.permutacion_bloques(y, P[a], P[b], bl, CLASES, rng); nb, nc, pm = abl.mcnemar(y, P[a], P[b])
            cons.append(dict(variante=nom, contraste=cid, brazo_a=a, brazo_b=b, dif=round(float(dif), 4), p_perm=round(float(pv), 4), mcnemar_b=nb, mcnemar_c=nc, p_mcnemar=round(pm, 4)))
        print(nom, " | ".join("%s %.3f" % (k, v) for k, v in m.items()), flush=True)
    C = pd.DataFrame(cons); C["p_holm"] = np.nan
    pr = C.variante == "principal"; C.loc[pr, "p_holm"] = holm(C.loc[pr, "p_perm"].values).round(4)
    pd.DataFrame(filas).to_csv(AQUI / "rf_5c_s1_resultados.csv", index=False); C.to_csv(AQUI / "rf_5c_s1_contrastes.csv", index=False)
    pd.DataFrame(f1s).to_csv(AQUI / "rf_5c_s1_f1_clases.csv", index=False)
    print(C.to_string(index=False)); print("escrito rf_5c_s1_resultados.csv, rf_5c_s1_contrastes.csv, rf_5c_s1_f1_clases.csv", flush=True)


if __name__ == "__main__":
    main()
