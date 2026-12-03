# -*- coding: utf-8 -*-
"""Acuerdo de las etiquetas de la muestra con referencias oficiales (preregistrado el 2026-11-23,
PREREGISTRO_referencias_oficiales.md; copia congelada con huella en huellas.txt). Descriptivo; solo agregados.

Corine 2024 (principal) y 2022 de PNN, cinco clases; INVEMAR Manglar 2018, extensión y condición.
USO: python -X utf8 32_acuerdo_referencias_oficiales.py  ->  acuerdo_referencias_oficiales.txt, acuerdo_referencias_oficiales.csv
"""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from sklearn.metrics import cohen_kappa_score, confusion_matrix

AQUI = Path(__file__).resolve().parent
PUNTOS = Path("C:/LINA/UNAL 2626-1/RADAR/polsar_nisar/polsar_puntos_20251216_P011.csv")
UNE = {"humedal_herbaceo": "abierto", "manglar_degradado": "abierto"}
C5 = ["abierto", "agua", "manglar_intacto", "otro", "vegetacion_flotante"]
CLC = {"31112": "manglar_intacto", "31212": "abierto", "3133": "abierto", "321121": "abierto", "321122": "abierto", "411": "abierto",
       "421": "abierto", "333": "abierto", "511": "agua", "521": "agua", "522": "agua", "413": "vegetacion_flotante"}
PARCIALES = {"411", "421", "333"}
INV_INT = {"Bosque de manglar en buen estado", "Bosque de manglar con grado de perturbación bajo"}
INV_DEG = {"Bosque de manglar con grado de perturbación moderado", "Bosque de manglar con grado de perturbación alto",
           "Parches dispersos de manglar en buen estado", "Parches dispersos de manglar con grado de perturbación bajo",
           "Parches dispersos de manglar con grado de perturbación moderado", "Parches dispersos de manglar con grado de perturbación alto"}


def resumen(nombre, y, r, clases):
    y, r = np.asarray(y), np.asarray(r)
    cm = confusion_matrix(r, y, labels=clases)
    P = cm / cm.sum()                                   # proporciones de la muestra (no de área)
    fr, fe, dg = P.sum(1), P.sum(0), np.diag(P)
    q = 0.5 * float(np.abs(fr - fe).sum())              # desacuerdo de cantidad (Pontius y Millones, 2011)
    a_ = float(np.minimum(fr - dg, fe - dg).sum())      # desacuerdo de asignación
    assert abs((1 - dg.sum()) - (q + a_)) < 1e-9, "cantidad + asignación no suma el desacuerdo total"
    fila = dict(comparacion=nombre, n=len(y), acuerdo=round(float((y == r).mean()), 3), desacuerdo_cantidad=round(q, 3),
                desacuerdo_asignacion=round(a_, 3), kappa_no_reportado=round(float(cohen_kappa_score(r, y, labels=clases)), 3))
    for i, c in enumerate(clases):
        fila["n_ref_" + c] = int(cm[i].sum())
        fila["acuerdo_ref_" + c] = round(cm[i, i] / cm[i].sum(), 3) if cm[i].sum() else np.nan          # de lo que la referencia llama c
        fila["acuerdo_etq_" + c] = round(cm[i, i] / cm[:, i].sum(), 3) if cm[:, i].sum() else np.nan    # de lo que la etiqueta llama c
    tabla = pd.DataFrame(cm, index=["ref_" + c for c in clases], columns=["etq_" + c for c in clases])
    return fila, "%s\n%s" % (nombre, tabla.to_string())


def main():
    p = pd.read_csv(PUNTOS); print("leído:", PUNTOS.name, len(p))
    g = gpd.GeoDataFrame(p, geometry=gpd.points_from_xy(p.lon, p.lat), crs=4326)
    filas, textos = [], []
    for anio in ("2024", "2022"):
        f = AQUI / ("clc_%s_100k_pnn_cgsm.geojson" % anio); c = gpd.read_file(f); print("leído:", f.name, len(c))
        j = gpd.sjoin(g, c[["codigo_clc", "geometry"]], predicate="within", how="inner").drop_duplicates("id")
        j["codigo_clc"] = j.codigo_clc.astype(str); j["ref"] = j.codigo_clc.map(CLC).fillna("otro")
        variantes = [("v1.3", j, "clase_final")]
        if anio == "2024":
            variantes += [("v1.1", j, "clase_final_v11"), ("v1.3 sin borde", j[j.borde_final.astype(str).str.lower().isin(["no", "false", "0"])], "clase_final"),
                          ("v1.3 sin 411, 421 ni 333", j[~j.codigo_clc.isin(PARCIALES)], "clase_final")]
        for nom, s, col in variantes:
            fi, tx = resumen("Corine %s, %s" % (anio, nom), s[col].replace(UNE), s.ref, C5); filas.append(fi); textos.append(tx)
    inv = gpd.read_file(AQUI / "invemar_manglar_2018_cgsm.geojson"); print("leído: invemar_manglar_2018_cgsm.geojson", len(inv))
    j = gpd.sjoin(g, inv[["cob2018", "geometry"]], predicate="within", how="left").drop_duplicates("id")
    etq_m = j.clase_final.isin(["manglar_intacto", "manglar_degradado"]).map({True: "manglar", False: "no_manglar"})
    ref_m = j.cob2018.notna().map({True: "manglar", False: "no_manglar"})
    fi, tx = resumen("INVEMAR 2018, extensión (880 puntos, v1.3)", etq_m, ref_m, ["manglar", "no_manglar"]); filas.append(fi); textos.append(tx)
    for nom, intac in (("principal, perturbación baja = intacto", INV_INT), ("perturbación baja = degradado", {"Bosque de manglar en buen estado"})):
        degr = (INV_INT | INV_DEG) - intac
        s = j[j.cob2018.isin(intac | degr) & j.clase_final.isin(["manglar_intacto", "manglar_degradado"])]
        ref = s.cob2018.map(lambda v: "manglar_intacto" if v in intac else "manglar_degradado")
        fi, tx = resumen("INVEMAR 2018, condición, " + nom, s.clase_final, ref, ["manglar_intacto", "manglar_degradado"]); filas.append(fi); textos.append(tx)
    n_verif = int(j.cob2018.eq("Bosque de manglar por verificar").sum())
    # exploratorio, añadido después de ver los resultados y tras la revisión (2026-11-23); solo agregados
    exp = []
    c24 = gpd.read_file(AQUI / "clc_2024_100k_pnn_cgsm.geojson")
    k = gpd.sjoin(g, c24[["codigo_clc", "leyenda", "geometry"]], predicate="within").drop_duplicates("id")
    t = k[k.clase_final == "manglar_intacto"].groupby(["codigo_clc", "leyenda"]).size().sort_values(ascending=False)
    exp.append("Códigos Corine 2024 de los puntos etiquetados manglar intacto (v1.3):\n" + t.to_string())
    inv_m = inv.to_crs(9377).make_valid().union_all()
    m = g[g.clase_final.isin(["manglar_intacto", "manglar_degradado"])].to_crs(9377)
    fuera = m[~m.within(inv_m)]
    d = fuera.distance(inv_m)
    exp.append("Puntos etiquetados manglar fuera de INVEMAR 2018: %d; dentro de la envolvente convexa del mapa: %d; a 100 m o menos de un polígono: %d; a 500 m o menos: %d; a más de 1 km: %d"
               % (len(fuera), int(fuera.within(inv_m.convex_hull).sum()), int((d <= 100).sum()), int((d <= 500).sum()), int((d > 1000).sum())))
    s2 = j[j.cob2018.isin(INV_INT | INV_DEG) & j.clase_final.isin(["manglar_intacto", "manglar_degradado"])]
    exp.append("Condición INVEMAR frente a etiqueta (v1.3):\n" + pd.crosstab(s2.cob2018, s2.clase_final).to_string())
    R = pd.DataFrame(filas); R.to_csv(AQUI / "acuerdo_referencias_oficiales.csv", index=False)
    txt = [R[["comparacion", "n", "acuerdo", "desacuerdo_cantidad", "desacuerdo_asignacion"]].to_string(index=False), "", "\n\n".join(textos), "",
           "Puntos en 'por verificar' de INVEMAR (excluidos de la condición): %d" % n_verif, "Descriptivo: sin regla de decisión (ver preregistro).", "",
           "EXPLORATORIO (posterior a los resultados)", "\n\n".join(exp)]
    (AQUI / "acuerdo_referencias_oficiales.txt").write_text("\n".join(txt), encoding="utf-8"); print("\n".join(txt))


if __name__ == "__main__":
    main()
