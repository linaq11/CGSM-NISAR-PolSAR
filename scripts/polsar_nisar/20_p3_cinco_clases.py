# -*- coding: utf-8 -*-
r"""P3b del plan (preregistrado el 2026-11-19, PLAN_polsar_nisar_cgsm.md sección 4e): P3 con la leyenda de cinco clases.
Umbral de Otsu sobre DpRVI, sin cambios de método respecto a 03_contrastes.py: manglar = solo intacto; no manglar =
abierto (humedal + degradado) + otro; agua y vegetación flotante fuera; etiquetas v1.1. Referencia óptica: el mismo
contraste binario con la OOF del Random Forest de la unión (S2 + AlphaEarth) en cinco clases, v1.1, los mismos puntos.
SALIDA: p3_cinco_clases.csv
USO: python -X utf8 20_p3_cinco_clases.py
"""
import importlib.util
import os

os.environ["PROJ_DATA"] = os.path.join(importlib.util.find_spec("rasterio").submodule_search_locations[0], "proj_data"); os.environ["PROJ_LIB"] = os.environ["PROJ_DATA"]
from pathlib import Path

import numpy as np
import pandas as pd
from skimage.filters import threshold_otsu
from sklearn.metrics import f1_score

AQUI = Path(__file__).resolve().parent; MU = Path("C:/LINA/UNAL 2626-1/AVANCE TESIS/MUESTRA_2025"); R3 = Path("C:/LINA/UNAL 2626-1/PERCEPCION REMOTA AVANZADA/informe2_ronda3")
UNE = {"humedal_herbaceo": "abierto", "manglar_degradado": "abierto"}
DOM = ["manglar_intacto", "abierto", "otro"]


def mod(n, f):
    s = importlib.util.spec_from_file_location(n, f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def binario(y5, pred_manglar, bloques):
    y = (y5 == "manglar_intacto").astype(int)
    f = f1_score(y, pred_manglar, average="macro")
    fb = [f1_score(y[bloques == b], pred_manglar[bloques == b], average="macro", zero_division=0) for b in np.unique(bloques) if (bloques == b).sum() >= 15]
    return f, (np.percentile(fb, 25) if fb else np.nan), (np.percentile(fb, 75) if fb else np.nan), int(y.sum()), int((y == 0).sum())


def main():
    pl = pd.read_csv(MU / "pliegues_cv_ampliada3.csv"); res = []
    # referencia óptica: OOF de la unión en cinco clases con v1.1 sobre los 880 puntos
    v01 = mod("v01", R3 / "01_variables_2025.py"); abl = mod("abl", MU / "40_ablacion_entradas.py")
    OPT = v01.F_S2 + v01.F_AE; d = pd.read_csv(R3 / "variables_2025_puntos.csv")
    for c in OPT:
        if d[c].isna().any(): d[c] = d[c].fillna(d[c].median())
    v11 = pd.read_csv(MU / "etiquetas_2025_ampliada3.csv")[["id", "clase_final_v11"]]; d = d.merge(v11, on="id")
    d["clase_final"] = d.clase_final_v11.replace(UNE); po = abl.oof(d, OPT, 2600)
    m = d.clase_final.isin(DOM).to_numpy() & pd.Series(po).isin(DOM).to_numpy()
    f, lo, hi, n1, n0 = binario(d.clase_final.to_numpy()[m], (po[m] == "manglar_intacto").astype(int), d.bloque12.to_numpy()[m])
    res.append(dict(fecha="óptica", variante="RF unión 94 variables, cinco clases v1.1", umbral=np.nan, n_manglar=n1, n_no_manglar=n0, macro_f1=round(f, 3), q25_bloque=round(lo, 3), q75_bloque=round(hi, 3)))
    for fecha in ("20251216", "20251204"):
        p = pd.read_csv(AQUI / ("polsar_puntos_%s_P011.csv" % fecha))
        if "bloque12" not in p.columns: p = p.merge(pl, on="id")
        p["y5"] = p.clase_final_v11.replace(UNE)
        for suf, nom in (("", "píxel"), ("_3x3", "media 3x3")):
            s = p[p.y5.isin(DOM) & np.isfinite(p["dprvi" + suf])]
            t = threshold_otsu(s["dprvi" + suf].to_numpy()); pred = (s["dprvi" + suf].to_numpy() > t).astype(int)
            f, lo, hi, n1, n0 = binario(s.y5.to_numpy(), pred, s.bloque12.to_numpy())
            res.append(dict(fecha=fecha, variante=nom, umbral=round(float(t), 3), n_manglar=n1, n_no_manglar=n0, macro_f1=round(f, 3), q25_bloque=round(lo, 3), q75_bloque=round(hi, 3)))
    R = pd.DataFrame(res); R.to_csv(AQUI / "p3_cinco_clases.csv", index=False); pd.set_option("display.width", 200); print(R.to_string(index=False))


if __name__ == "__main__":
    main()
