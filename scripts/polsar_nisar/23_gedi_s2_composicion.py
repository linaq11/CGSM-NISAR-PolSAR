# -*- coding: utf-8 -*-
r"""P11c, PREREGISTRO_gedi_s2_composicion.md (2026-11-19): ¿la caída de Sentinel-2 de F0 a F1 es composición, tamaño o calidad?
A = F0 solo intacto; B = 5 sorteos de 581 píxeles de F0; C = 5 sorteos de 581 con 550 intacto y 31 degradado.
SALIDAS: gedi_s2_composicion_metricas.csv, gedi_s2_composicion_resultado.txt
USO: python -X utf8 23_gedi_s2_composicion.py
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

AQUI = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("p11", AQUI / "21_nisar_gedi_altura.py"); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
F_S2, REPS = M.F_S2, M.REPS
NIS = ["%s_16" % v for v in ("C11", "C22", "hhhv", "H", "alfa", "dprvi")]


def med(c, cols):
    y = c.rh98.to_numpy(float); return float(np.median([M.r2(y, M.oof(c, cols, k)) for k in REPS]))


def sorteos(g, comp, filas, nom):
    out, semilla = [], 1
    while len(out) < 5:
        rng = np.random.default_rng(semilla)
        if comp is None:
            idx = rng.choice(len(g), 581, replace=False)
        else:
            idx = np.concatenate([rng.choice(np.flatnonzero(g.clase.values == k), n, replace=False) for k, n in comp.items()])
        c = g.iloc[idx].reset_index(drop=True); assert len(c) == 581
        if comp is not None:
            assert (c.clase == 4).sum() == 550 and (c.clase == 3).sum() == 31
        if c.bloque12.nunique() < 8:
            semilla += 1; continue
        s2, ni = med(c, F_S2), med(c, NIS); out.append(s2)
        filas.append(dict(subconjunto=nom, semilla=semilla, n=len(c), bloques=c.bloque12.nunique(), s2=round(s2, 3), nisar=round(ni, 3))); print(filas[-1], flush=True)
        semilla += 1
    return float(np.median(out))


def main():
    lin, filas = [], []
    d = pd.read_csv(M.AGB / "salidas" / "gedi_cgsm_variables.csv"); g = M.preparar(d, ["2024", "2025"])
    t = M.leer_nisar(g.lon, g.lat, "20251216"); t.columns = [c + "_16" for c in t.columns]; g = pd.concat([g, t], axis=1)
    g = g.dropna(subset=F_S2 + NIS).reset_index(drop=True)
    lin.append("F0: %d píxeles, clases %s" % (len(g), g.clase.value_counts().to_dict()))
    f0 = med(g, F_S2); lin.append("contraprueba: F0 s2 %.3f (P11 0,363)" % f0); print(lin[-1], flush=True)
    assert abs(f0 - 0.363) <= 0.005, "F0 no reproduce 0,363"
    a = g[g.clase == 4].reset_index(drop=True); A, An = med(a, F_S2), med(a, NIS)
    filas.append(dict(subconjunto="A", semilla=None, n=len(a), bloques=a.bloque12.nunique(), s2=round(A, 3), nisar=round(An, 3)))
    lin.append("A, solo intacto: %d píxeles, %d bloques, s2 %.3f, nisar %.3f" % (len(a), a.bloque12.nunique(), A, An)); print(lin[-1], flush=True)
    B = sorteos(g, None, filas, "B"); C = sorteos(g, {4: 550, 3: 31}, filas, "C")
    lin.append("B, 581 al azar: s2 mediana de sorteos %.3f" % B); lin.append("C, 581 con composición de F1: s2 mediana de sorteos %.3f" % C)
    if B < 0.25:
        v = "tamaño de muestra: B < 0,25, composición y tamaño no se separan"
    elif A < 0.25 and C < 0.25:
        v = "composición: A y C < 0,25 con B >= 0,25"
    elif C >= 0.25:
        v = "calidad de las huellas: B y C >= 0,25"
    else:
        v = "no concluyente"
    lin.append("regla P11c: " + v)
    pd.DataFrame(filas).to_csv(AQUI / "gedi_s2_composicion_metricas.csv", index=False)
    (AQUI / "gedi_s2_composicion_resultado.txt").write_text("\n".join(lin), encoding="utf-8"); print("\n".join(lin), flush=True)


if __name__ == "__main__":
    main()
