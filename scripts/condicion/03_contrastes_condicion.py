# -*- coding: utf-8 -*-
r"""Contrastes del preregistro (PREREGISTRO_coherencia_trayectoria.md, punto 5): AUC orientado con IC bootstrap por bloques
(2.000) en G1 (muerto frente a herbácea, regla de P1), G2 (degradado frente a humedal v1.1) y G3 (intacto frente a clase unida
v1.1); diferencia pareada frente a DpRVI 3 x 3 del 16-dic-2025 y reglas.
SALIDAS: condicion_contrastes.csv, condicion_resumen.json
USO: python -X utf8 03_contrastes_condicion.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

AQUI = Path(__file__).resolve().parent; MU = Path("C:/LINA/UNAL 2626-1/AVANCE TESIS/MUESTRA_2025"); RAD = Path("C:/LINA/UNAL 2626-1/RADAR/polsar_nisar")
SEM = 20261030; B = 2000


def grupos(d):
    baja = d.fraccion_copa_20261022.isin(["0", "1-20"]); t = d.troncos_muertos_20261022
    g1 = pd.Series(np.nan, index=d.index); g1[baja & (t == "si")] = 1; g1[baja & (t == "no")] = 0
    c = d.clase_final_v11; g2 = pd.Series(np.nan, index=d.index); g2[c == "manglar_degradado"] = 1; g2[c == "humedal_herbaceo"] = 0
    g3 = pd.Series(np.nan, index=d.index); g3[c == "manglar_intacto"] = 1; g3[c.isin(["manglar_degradado", "humedal_herbaceo"])] = 0
    return {"G1 muerto-herbácea": g1, "G2 degradado-humedal": g2, "G3 intacto-unida": g3}


def auc_or(y, s):
    a = roc_auc_score(y, s); return (a, 1) if a >= 0.5 else (1 - a, -1)


def boot(y, s, bl, ref=None, rng=None):
    ids = np.unique(bl); por = {b: np.where(bl == b)[0] for b in ids}; out, dif = [], []
    a0, sg = auc_or(y, s); ar = auc_or(y, ref) if ref is not None else None
    for _ in range(B):
        i = np.concatenate([por[b] for b in rng.choice(ids, len(ids))])
        if len(np.unique(y[i])) < 2:
            continue
        a = roc_auc_score(y[i], s[i]); a = a if sg == 1 else 1 - a; out.append(a)
        if ref is not None:
            r = roc_auc_score(y[i], ref[i]); r = r if ar[1] == 1 else 1 - r; dif.append(a - r)
    return a0, sg, np.percentile(out, [2.5, 97.5]), (ar[0], np.percentile(dif, [2.5, 97.5])) if ref is not None else None


def main():
    rng = np.random.default_rng(SEM)
    e = pd.read_csv(MU / "etiquetas_2025_ampliada3.csv")[["id", "clase_final_v11", "fraccion_copa_20261022", "troncos_muertos_20261022"]].merge(pd.read_csv(MU / "pliegues_cv_ampliada3.csv"), on="id")
    p = pd.read_csv(RAD / "polsar_puntos_20251216_P011.csv")[["id", "dprvi_3x3", "H_3x3", "alfa_3x3", "C11_3x3", "C22_3x3"]]; d = e.merge(p, on="id", how="left")
    variables = []
    for f in sorted(AQUI.glob("coherencia_puntos_*.csv")):
        c = pd.read_csv(f); et = "_".join(f.stem.split("_")[2:4])
        c = c.rename(columns={k: k + "__" + et for k in c.columns if k != "id"}); d = d.merge(c, on="id", how="left"); variables += [k for k in c.columns if k != "id"]
    h = AQUI / "landsat_historia_puntos.csv"
    if h.exists():
        l = pd.read_csv(h); d = d.merge(l[["id", "ndvi_1984_1990", "ndvi_2021_2025", "n_1984_1990"]], on="id", how="left"); d["caida_ndvi"] = d.ndvi_1984_1990 - d.ndvi_2021_2025; variables += ["ndvi_1984_1990", "caida_ndvi", "ndvi_2021_2025"]
    filas = []
    for nom, g in grupos(d).items():
        for v in variables + ["dprvi_3x3", "H_3x3", "alfa_3x3"]:
            m = g.notna() & d[v].notna() & d.dprvi_3x3.notna()
            y = g[m].to_numpy().astype(int); s = d[v][m].to_numpy(); ref = None if v == "dprvi_3x3" else d.dprvi_3x3[m].to_numpy()
            a, sg, ic, rf = boot(y, s, d.bloque12[m].to_numpy(), ref, rng)
            fila = dict(grupo=nom, variable=v, n1=int(y.sum()), n0=int((y == 0).sum()), auc=round(a, 3), lo=round(ic[0], 3), hi=round(ic[1], 3), direccion="mayor en grupo 1" if sg == 1 else "menor en grupo 1")
            if rf:
                fila.update(auc_dprvi=round(rf[0], 3), dif=round(a - rf[0], 3), dif_lo=round(rf[1][0], 3), dif_hi=round(rf[1][1], 3))
            filas.append(fila); print(fila, flush=True)
    t = pd.DataFrame(filas); t.to_csv(AQUI / "condicion_contrastes.csv", index=False)
    g1 = t[t.grupo.str.startswith("G1")]; princ = g1[g1.variable.str.contains("_7__20251204")]
    mejor = princ.sort_values("auc", ascending=False).iloc[0] if len(princ) else None
    jul = g1[g1.variable.str.contains("_7__20260708")]
    r = {"mejor_gamma_dic": None if mejor is None else mejor.to_dict()}
    if mejor is not None:
        misma = jul[jul.variable.str.startswith(mejor.variable.split("__")[0])]
        r["pasa_C"] = bool(mejor.auc >= 0.75 and (mejor.dif_lo > 0) and (len(misma) == 0 or misma.iloc[0].direccion == mejor.direccion)); r["jul_disponible"] = bool(len(misma))
    tt = t[(t.variable == "ndvi_1984_1990") & t.grupo.str.match("G[12]")]
    r["pasa_T"] = bool(((tt.auc >= 0.75) & (tt.lo >= 0.65)).any()) if len(tt) else None
    json.dump(r, open(AQUI / "condicion_resumen.json", "w"), indent=1, ensure_ascii=False, default=str); print(r)


if __name__ == "__main__":
    main()
