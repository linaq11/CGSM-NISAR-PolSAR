# -*- coding: utf-8 -*-
"""P6 (preregistrado el 2026-11-23 en PLAN_polsar_nisar_cgsm.md, sección 4g): log-cociente de HV entre fechas de la
trayectoria 11 en los 880 puntos.

Principal: |LR| centrado (16-dic menos 4-dic de 2025), AUC vegetación flotante frente a manglar intacto (v1.1), IC bootstrap
de 2.000 remuestreos de puntos. Sensibilidades sin regla y el par estacional 8-jul-2026 menos 16-dic-2025, descriptivo.
Contraprueba: el AUC con las etiquetas barajadas debe quedar cerca de 0,5.
USO: python 26_p6_log_cociente_hv.py   ->  p6_log_cociente_hv.csv, p6_log_cociente_hv_clases.csv, p6_resultado.txt
"""
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.stats import mannwhitneyu

AQUI = Path(__file__).resolve().parent
SEMILLA, NB = 20261123, 2000
FLOT, INT = "vegetacion_flotante", "manglar_intacto"


def leer(fecha):
    f = AQUI / ("polsar_puntos_%s_P011.csv" % fecha)
    print("leído:", f.name)
    return pd.read_csv(f).set_index("id")


def auc(pos, neg):
    pos, neg = np.asarray(pos), np.asarray(neg)
    pos, neg = pos[np.isfinite(pos)], neg[np.isfinite(neg)]
    return mannwhitneyu(pos, neg).statistic / (len(pos) * len(neg))


def ic_puntos(pos, neg, rng):
    pos, neg = np.asarray(pos), np.asarray(neg)
    b = [auc(rng.choice(pos, len(pos)), rng.choice(neg, len(neg))) for _ in range(NB)]
    return np.percentile(b, [2.5, 97.5])


def ic_bloques(d, col, rng):
    bloques = d.bloque.unique(); b = []
    for _ in range(NB):
        m = pd.concat([d[d.bloque == k] for k in rng.choice(bloques, len(bloques))])
        p, n = m.loc[m.c == FLOT, col], m.loc[m.c == INT, col]
        if len(p) and len(n): b.append(auc(p, n))
    return np.percentile(b, [2.5, 97.5])


def main():
    a, b = leer("20251204"), leer("20251216")
    assert (a.index == b.index).all() and (a.clase_final_v11 == b.clase_final_v11).all()
    d = pd.DataFrame({"c": b.clase_final_v11, "lon": b.lon, "lat": b.lat})
    for suf in ("", "_3x3"):
        lr = b["C22" + suf] - a["C22" + suf]
        d["lr" + suf] = lr
        d["abs_c" + suf] = (lr - lr.median()).abs()          # centrado con la mediana de los 880 puntos
        d["abs_sc" + suf] = lr.abs()                          # sin centrar
    x, y = Transformer.from_crs(4326, 9377, always_xy=True).transform(d.lon.values, d.lat.values)
    d["bloque"] = (np.floor(x / 12000).astype(int)).astype(str) + "_" + (np.floor(y / 12000).astype(int)).astype(str)
    j, dic = leer("20260708"), b
    d["lr_estacional"] = j["C22"] - dic["C22"]

    rng = np.random.default_rng(SEMILLA)
    filas = []
    p, n = d.loc[d.c == FLOT, "abs_c"].dropna(), d.loc[d.c == INT, "abs_c"].dropna()
    v = auc(p, n); lo, hi = ic_puntos(p.values, n.values, rng)
    filas.append(dict(variante="principal: |LR| centrado, píxel", n_flot=len(p), n_int=len(n), auc=v, ic_lo=lo, ic_hi=hi))
    for col, nombre in (("abs_sc", "sin centrar, píxel"), ("abs_c_3x3", "centrado, 3x3")):
        p2, n2 = d.loc[d.c == FLOT, col].dropna(), d.loc[d.c == INT, col].dropna()
        lo2, hi2 = ic_puntos(p2.values, n2.values, rng)
        filas.append(dict(variante=nombre, n_flot=len(p2), n_int=len(n2), auc=auc(p2, n2), ic_lo=lo2, ic_hi=hi2))
    lo3, hi3 = ic_bloques(d.dropna(subset=["abs_c"]), "abs_c", rng)
    filas.append(dict(variante="principal, IC por bloques de 12 km (%d bloques)" % d.bloque.nunique(), n_flot=len(p), n_int=len(n), auc=v, ic_lo=lo3, ic_hi=hi3))
    pa = d.loc[d.c == "agua", "abs_c"].dropna(); lo4, hi4 = ic_puntos(p.values, pa.values, rng)
    filas.append(dict(variante="flotante frente a agua, centrado, píxel", n_flot=len(p), n_int=len(pa), auc=auc(p, pa), ic_lo=lo4, ic_hi=hi4))
    # contraprueba: etiquetas barajadas entre flotante e intacto
    sub = d[d.c.isin([FLOT, INT])].dropna(subset=["abs_c"]).copy()
    bar = [auc(*(lambda c: (sub.abs_c[c == FLOT], sub.abs_c[c == INT]))(rng.permutation(sub.c.values))) for _ in range(200)]
    filas.append(dict(variante="contraprueba: etiquetas barajadas (media de 200)", n_flot=len(p), n_int=len(n), auc=float(np.mean(bar)),
                      ic_lo=float(np.percentile(bar, 2.5)), ic_hi=float(np.percentile(bar, 97.5))))
    res = pd.DataFrame(filas); res.to_csv(AQUI / "p6_log_cociente_hv.csv", index=False)

    p95 = d.loc[d.c == INT, "abs_c"].quantile(0.95)
    cl = d.groupby("c").agg(n=("abs_c", "count"), mediana_abs_lr=("abs_c", "median"),
                            frac_sobre_p95_intacto=("abs_c", lambda s: float((s > p95).mean())),
                            mediana_lr_estacional=("lr_estacional", "median")).reset_index()
    # exploratorio, añadido tras ver el resultado y la revisión (2026-11-23): AUC de cada clase frente al intacto y HV medio
    d["hv_medio"] = (a["C22"] + b["C22"]) / 2
    ni = d.loc[d.c == INT, "abs_c"].dropna()
    cl["auc_vs_intacto_exploratorio"] = [auc(d.loc[d.c == c, "abs_c"].dropna(), ni) for c in cl.c]
    cl["hv_medio_mediana_db_exploratorio"] = [d.loc[d.c == c, "hv_medio"].median() for c in cl.c]
    cl.to_csv(AQUI / "p6_log_cociente_hv_clases.csv", index=False)

    regla = "señala la cobertura móvil" if (v >= 0.65 and lo > 0.5) else ("no la separa del ruido" if (v < 0.55 or lo <= 0.5) else "señal débil")
    txt = [res.to_string(index=False), "", "percentil 95 de |LR| en manglar intacto: %.3f dB" % p95, cl.to_string(index=False), "",
           "Mediana de LR sin centrar (desfase entre fechas): %.3f dB" % d.lr.median(), "Regla preregistrada, principal: %s" % regla]
    (AQUI / "p6_resultado.txt").write_text("\n".join(txt), encoding="utf-8"); print("\n".join(txt))


if __name__ == "__main__":
    main()
