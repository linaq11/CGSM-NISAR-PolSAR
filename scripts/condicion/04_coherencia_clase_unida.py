# -*- coding: utf-8 -*-
r"""Exploratorio, no preregistrado (2026-10-30): la coherencia con degradado y humedal unidos en una clase.
1. AUC de gamma por pares: clase unida frente a intacto, agua, flotante y otro (v1.1).
2. Random Forest de cinco clases (720 puntos, bloques de 12 km, búfer 2,6 km): unión frente a unión + coherencia,
   y DpRVI + polarimetría frente a polarimetría + coherencia; permutación pareada por bloques.
USO: python -X utf8 04_coherencia_clase_unida.py
SALIDA: coherencia_clase_unida.csv
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import f1_score, roc_auc_score

AQUI = Path(__file__).resolve().parent; MU = Path("C:/LINA/UNAL 2626-1/AVANCE TESIS/MUESTRA_2025"); INF2 = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA/informe2")
RAD = Path("C:/LINA/UNAL 2626-1/RADAR/polsar_nisar")
spec = importlib.util.spec_from_file_location("abl", MU / "40_ablacion_entradas.py"); abl = importlib.util.module_from_spec(spec); spec.loader.exec_module(abl)
C5 = ["agua", "abierto", "manglar_intacto", "otro", "vegetacion_flotante"]; UNE = {"humedal_herbaceo": "abierto", "manglar_degradado": "abierto"}
G = ["gamma_HH_7", "gamma_HV_7", "gamma_HH_15", "gamma_HV_15"]; POL = ["H_3x3", "alfa_3x3", "dprvi_3x3", "C11_3x3", "C22_3x3"]
BANDAS = ["B2", "B3", "B4", "B8", "B11", "B12"]
F_S2 = ["%s_%s" % (e, b) for e in ("seca", "humeda") for b in BANDAS + ["NDVI", "NDWI", "MNDWI"]] + ["fen_%s_%s" % (c, s) for c in ("NDVI", "NDWI", "MNDWI") for s in ("min", "max", "amp", "sd")]
F_AE = ["A%02d" % i for i in range(64)]


def main():
    c = pd.read_csv(AQUI / "coherencia_puntos_20251204_20251216_P011.csv"); p = pd.read_csv(RAD / "polsar_puntos_20251216_P011.csv")[["id"] + POL]
    e = pd.read_csv(MU / "etiquetas_2025_ampliada3.csv")[["id", "clase_final_v11"]].merge(pd.read_csv(MU / "pliegues_cv_ampliada3.csv"), on="id").merge(c, on="id").merge(p, on="id")
    e["c5"] = e.clase_final_v11.replace(UNE); filas = []
    for otra in ("manglar_intacto", "agua", "vegetacion_flotante", "otro"):
        d = e[e.c5.isin(["abierto", otra])]; y = (d.c5 == "abierto").astype(int)
        for v in ("gamma_HH_7", "gamma_HV_7", "gamma_HH_15", "dprvi_3x3"):
            m = d[v].notna(); a = roc_auc_score(y[m], d[v][m]); filas.append(dict(tipo="AUC", contraste="abierto-" + otra, variable=v, valor=round(max(a, 1 - a), 3), mayor_en_abierto=a >= 0.5, n=int(m.sum())))
    V = pd.read_csv(INF2 / "variables_2025_puntos.csv").drop(columns=["clase_final"]); lab = pd.read_csv(INF2 / "v11_respaldo/pixel_2025_oof.csv")[["id", "clase_final"]]
    d = V.merge(lab, on="id", validate="1:1").merge(e[["id"] + G + POL], on="id", how="left"); d = d.dropna(subset=G + POL).reset_index(drop=True)
    print("puntos RF", len(d), flush=True); d["clase_final"] = d.clase_final.replace(UNE); rng = np.random.default_rng(abl.SEMILLA); abl.N_REP = 2000
    y = d.clase_final.to_numpy(); bl = d.bloque12.to_numpy(); o = {}
    for nom, cols in (("union", F_S2 + F_AE), ("union+gamma", F_S2 + F_AE + G), ("polsar", POL), ("polsar+gamma", POL + G), ("gamma", G)):
        o[nom] = abl.oof(d, cols, 2600); m = abl.macro(y, o[nom], C5)
        filas.append(dict(tipo="RF 5 clases", contraste=nom, variable="macro-F1", valor=round(m, 3), n=len(d)))
        f = dict(zip(C5, f1_score(y, o[nom], labels=C5, average=None, zero_division=0).round(3))); print(nom, round(m, 3), f, flush=True)
    for a, b in (("union+gamma", "union"), ("polsar+gamma", "polsar")):
        obs, pv = abl.permutacion_bloques(y, o[a], o[b], bl, C5, rng); filas.append(dict(tipo="dif", contraste=a + " - " + b, variable="macro-F1", valor=round(float(obs), 3), p=round(float(pv), 4), n=len(d)))
    t = pd.DataFrame(filas); t.to_csv(AQUI / "coherencia_clase_unida.csv", index=False); print(t.to_string(index=False))


if __name__ == "__main__":
    main()
