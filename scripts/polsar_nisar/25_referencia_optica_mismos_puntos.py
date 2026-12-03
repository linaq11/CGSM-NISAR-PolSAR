# -*- coding: utf-8 -*-
r"""Corrección señalada por la auditoría del 2026-11-23: la referencia óptica de P3 y P3b se calculó solo sobre los puntos
cuya predicción óptica caía dentro de las clases evaluadas, lo que descarta sus errores hacia agua o vegetación flotante.
Aquí se recalcula sobre los mismos puntos que el radar (clase verdadera en el dominio y DpRVI válido), sin condicionar
a la predicción: una predicción óptica fuera del dominio cuenta como "no manglar". Mismos modelos y OOF, mismas etiquetas
v1.1, sin cambios de método en el radar.
SALIDA: referencia_optica_mismos_puntos.csv
USO: python -X utf8 25_referencia_optica_mismos_puntos.py
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import f1_score

AQUI = Path(__file__).resolve().parent


def mod(n, f):
    s = importlib.util.spec_from_file_location(n, f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


p3b = mod("p3b", AQUI / "20_p3_cinco_clases.py")      # reuses its paths, merges and the binary F1 with block quartiles


def main():
    res = []
    puntos = pd.read_csv(AQUI / "polsar_puntos_20251216_P011.csv")
    # P3, seis clases v1.1: manglar (intacto + degradado) frente a humedal + otro
    D6 = ["manglar_intacto", "manglar_degradado", "humedal_herbaceo", "otro"]
    s = puntos[puntos.clase_final_v11.isin(D6) & np.isfinite(puntos.dprvi)][["id", "clase_final_v11"]]
    o = pd.read_csv("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA/informe2_ampliada/pixel_2025_oof.csv")[["id", "oof_s2_mas_alphaearth", "bloque12"]]
    m = s.merge(o, on="id", how="left")
    falt = int(m.oof_s2_mas_alphaearth.isna().sum())
    m = m.dropna(subset=["oof_s2_mas_alphaearth"])
    y = m.clase_final_v11.isin(["manglar_intacto", "manglar_degradado"]).astype(int)
    pr = m.oof_s2_mas_alphaearth.isin(["manglar_intacto", "manglar_degradado"]).astype(int)
    fuera = int((~m.oof_s2_mas_alphaearth.isin(D6)).sum())
    # the radar P3 on the same common points, Otsu threshold as in 03_contrastes.py (fitted on all radar points)
    from skimage.filters import threshold_otsu
    for fecha in ("20251204", "20251216"):
        q = pd.read_csv(AQUI / ("polsar_puntos_%s_P011.csv" % fecha)); q = q[q.clase_final_v11.isin(D6) & np.isfinite(q.dprvi)]
        t = threshold_otsu(q.dprvi.to_numpy()); c = q[q.id.isin(m.id)]
        res.append(dict(prueba="P3-radar-%s" % fecha, puntos_radar=len(q), puntos_comunes=len(c), umbral=round(float(t), 3),
                        macro_f1=round(f1_score(c.clase_final_v11.isin(D6[:2]).astype(int), (c.dprvi > t).astype(int), average="macro"), 3)))
    res.append(dict(prueba="P3-ref", puntos_radar=len(s), puntos_comunes=len(m), sin_oof=falt, pred_fuera_dominio=fuera,
                    n_manglar=int(y.sum()), n_no_manglar=int((y == 0).sum()), macro_f1=round(f1_score(y, pr, average="macro"), 3)))
    # P3b, cinco clases v1.1: manglar intacto frente a abierta + otro
    d = pd.read_csv(p3b.R3 / "variables_2025_puntos.csv")
    v01 = p3b.mod("v01", p3b.R3 / "01_variables_2025.py"); abl = p3b.mod("abl", p3b.MU / "40_ablacion_entradas.py")
    OPT = v01.F_S2 + v01.F_AE
    for c in OPT:
        if d[c].isna().any(): d[c] = d[c].fillna(d[c].median())
    v11 = pd.read_csv(p3b.MU / "etiquetas_2025_ampliada3.csv")[["id", "clase_final_v11"]]; d = d.merge(v11, on="id")
    d["clase_final"] = d.clase_final_v11.replace(p3b.UNE); d["po"] = abl.oof(d, OPT, 2600)
    puntos["y5"] = puntos.clase_final_v11.replace(p3b.UNE)
    s5 = puntos[puntos.y5.isin(p3b.DOM) & np.isfinite(puntos.dprvi)][["id"]]
    m5 = s5.merge(d[["id", "clase_final", "po", "bloque12"]], on="id", how="left")
    falt5 = int(m5.po.isna().sum()); m5 = m5.dropna(subset=["po"])
    f, lo, hi, n1, n0 = p3b.binario(m5.clase_final.to_numpy(), (m5.po == "manglar_intacto").astype(int).to_numpy(), m5.bloque12.to_numpy())
    res.append(dict(prueba="P3b-ref", puntos_radar=len(s5), puntos_comunes=len(m5), sin_oof=falt5,
                    pred_fuera_dominio=int((~m5.po.isin(p3b.DOM)).sum()), n_manglar=n1, n_no_manglar=n0, macro_f1=round(f, 3),
                    q25_bloque=round(lo, 3), q75_bloque=round(hi, 3)))
    R = pd.DataFrame(res); R.to_csv(AQUI / "referencia_optica_mismos_puntos.csv", index=False)
    pd.set_option("display.width", 220); print(R.to_string(index=False))


if __name__ == "__main__":
    main()
