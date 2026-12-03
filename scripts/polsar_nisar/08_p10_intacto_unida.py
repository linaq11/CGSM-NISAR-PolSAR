# -*- coding: utf-8 -*-
r"""P10 (PLAN_polsar_nisar_cgsm.md, sección 4e): manglar intacto frente a la clase unida (degradado + humedal, v1.1), con los
descriptores polarimétricos de P1 en las cuatro fechas (media 3 x 3). AUC orientado, IC bootstrap por bloques de 12 km (2.000).
SALIDA: p10_intacto_unida.csv
USO: python -X utf8 08_p10_intacto_unida.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

AQUI = Path(__file__).resolve().parent; MU = Path("C:/LINA/UNAL 2626-1/AVANCE TESIS/MUESTRA_2025")
FECHAS = [("20251204", 11), ("20251216", 11), ("20260704", 119), ("20260708", 11)]; rng = np.random.default_rng(20261030)


def main():
    pl = pd.read_csv(MU / "pliegues_cv_ampliada3.csv"); filas = []
    for f, p in FECHAS:
        d = pd.read_csv(AQUI / ("polsar_puntos_%s_P%03d.csv" % (f, p))).merge(pl, on="id"); c = d.clase_final_v11
        s = d[c.isin(["manglar_intacto", "manglar_degradado", "humedal_herbaceo"])]; y0 = (s.clase_final_v11 == "manglar_intacto").astype(int).to_numpy(); bl = s.bloque12.to_numpy()
        for v in ("dprvi_3x3", "H_3x3", "alfa_3x3", "C11_3x3", "C22_3x3"):
            x = s[v].to_numpy(); ok = np.isfinite(x); y, xx, b = y0[ok], x[ok], bl[ok]; a = roc_auc_score(y, xx); sg = 1 if a >= 0.5 else -1
            ids = np.unique(b); por = {k: np.where(b == k)[0] for k in ids}; bs = []
            for _ in range(2000):
                i = np.concatenate([por[k] for k in rng.choice(ids, len(ids))])
                if len(np.unique(y[i])) == 2:
                    q = roc_auc_score(y[i], xx[i]); bs.append(q if sg == 1 else 1 - q)
            lo, hi = np.percentile(bs, [2.5, 97.5]); filas.append(dict(fecha=f, path=p, variable=v, n_intacto=int(y.sum()), n_unida=int((y == 0).sum()), auc=round(max(a, 1 - a), 3), lo=round(lo, 3), hi=round(hi, 3), mayor_en_intacto=sg == 1))
    t = pd.DataFrame(filas); t.to_csv(AQUI / "p10_intacto_unida.csv", index=False); print(t.to_string(index=False))


if __name__ == "__main__":
    main()
