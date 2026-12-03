# -*- coding: utf-8 -*-
r"""PREREGISTRO_insar_serie.md, apartado 10. No toca los resultados del apartado 9.
Corrida 1 (v2): rehace los 13 pares desde el interferograma, SNAPHU incluido, con 14_insar_serie.py tal como está,
  en insar_serie_v2/ y C:/LINA/NISAR_GSLC/insar_v2, y compara cada par con insar_serie_resultados.csv.
Corrida 2 (sinciclos): mismos desenrollados de la corrida 1, ionosfera sin corregir_ciclos, en insar_serie_v2_sinciclos/.
Reanudable: los pares con CSV ya escrito se saltan.
USO: C:/LINA/TOOLS/polsar_env/Scripts/python -X utf8 18_rehacer_y_diagnostico.py
SALIDAS: insar_serie_v2_resultados.csv, insar_serie_v2_sinciclos_resultados.csv, diag_escalones.csv
"""
import hashlib
import importlib.util
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

AQUI = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("serie", AQUI / "14_insar_serie.py"); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
HASH = {"14_insar_serie.py": "190719CD7E4DD6D5", "11_insar_degradado.py": "F30F839FFD797A81"}
for f, h in HASH.items():
    real = hashlib.sha256((AQUI / f).read_bytes()).hexdigest().upper()[:16]
    assert real == h, "%s cambió después del preregistro: %s frente a %s" % (f, real, h)
TMP2 = Path("C:/LINA/NISAR_GSLC/insar_v2"); TMP2.mkdir(parents=True, exist_ok=True)
MEDIO_ESCALON = 95.0


def pares_y_theta():
    s = pd.read_csv(AQUI / "serie_gslc_cgsm.csv", dtype={"fecha": str}); s = s[s.path == 11].sort_values("fecha")
    pares = [(a, b) for crid, g in s.groupby("crid") for a, b in zip(g.itertuples(), list(g.itertuples())[1:])]
    h = S.I.abrir_a("20251204"); xa, ya = h[S.GA + "/xCoordinates"][()], h[S.GA + "/yCoordinates"][()]
    for intento in range(6):                                   # la ASF devolvió 502 el 7-nov: reintentar con espera
        try: inc, xi, yi, zi = S.I.angulo_incidencia(h.attrs["recorte"].split("del producto ")[-1]); break
        except Exception as e:
            print("ángulo de incidencia, intento %d falló: %s" % (intento + 1, str(e)[:120]), flush=True); time.sleep(60 * (intento + 1))
    else: raise RuntimeError("no se pudo leer el ángulo de incidencia de la ASF")
    iz = int(np.argmin(np.abs(zi)))
    jx = (xi >= xa.min()) & (xi <= xa.max()); jy = (yi >= ya.min()) & (yi <= ya.max())
    return pares, float(np.nanmean(inc[iz][np.ix_(jy, jx)]))


def corrida(nombre, pares, theta, nivel):
    S.SAL = AQUI / nombre; S.SAL.mkdir(exist_ok=True); cache = {}; res = []
    for a, b in pares:
        print("[%s]" % nombre, end=" ", flush=True)
        res.append(S.procesar(a.fecha, b.fecha, a.nombre, b.nombre, theta, cache, nivel))
    t = pd.concat(res); t.to_csv(AQUI / (nombre + "_resultados.csv"), index=False); return t


def p1_a_p3(t, etiqueta):
    piv = t.pivot_table(index=["f1", "f2"], columns="clase", values=["rango_cm", "mediana_cm"]); n = len(piv)
    p1 = int((piv["rango_cm"]["otro"] <= 6).sum()); p2 = int((piv["rango_cm"]["manglar_degradado"] > piv["rango_cm"]["otro"]).sum())
    niv = t[t.clase == "otro"].set_index(["f1", "f2"]); dn = niv.nivel2_m - niv.nivel1_m
    rel = piv["mediana_cm"]["manglar_degradado"] - piv["mediana_cm"]["otro"]
    d3 = pd.concat([rel.rename("rel"), dn.rename("dn")], axis=1).dropna()
    rho, pv = stats.spearmanr(d3.rel, d3.dn)
    print("%s: P1 %d de %d (%s) | P2 %d de %d (%s) | P3 rho %.2f, p %.3f, n %d (%s)" % (etiqueta, p1, n, "cumple" if p1 >= n / 2 else "NO cumple",
          p2, n, "cumple" if p2 >= 2 * n / 3 else "NO cumple", rho, pv, len(d3), "cumple" if abs(rho) >= 0.5 else "NO cumple"), flush=True)


def main():
    pares, theta = pares_y_theta(); nivel = S.nivel_remolino(); print("incidencia media: %.2f" % theta, flush=True)
    # corrida 1: todo desde cero, SNAPHU en carpeta nueva
    S.TMP = TMP2
    v2 = corrida("insar_serie_v2", pares, theta, nivel)
    # control del límite del código
    v1 = pd.read_csv(AQUI / "insar_serie_resultados.csv", dtype={"f1": str, "f2": str})
    v2 = v2.astype({"f1": str, "f2": str})
    c = v1.merge(v2, on=["f1", "f2", "clase"], suffixes=("_v1", "_v2"), validate="1:1")
    c = c[c.clase.isin(["otro", "manglar_degradado"])]
    c["dif_rango_cm"] = (c.rango_cm_v2 - c.rango_cm_v1).abs(); c["zonas_iguales"] = c.zonas_corregidas_v1 == c.zonas_corregidas_v2
    c["coincide"] = (c.dif_rango_cm <= 0.5) & c.zonas_iguales
    print("\nLÍMITE DEL CÓDIGO: pares-clase que coinciden %d de %d" % (c.coincide.sum(), len(c)), flush=True)
    print(c[["f1", "f2", "clase", "rango_cm_v1", "rango_cm_v2", "zonas_corregidas_v1", "zonas_corregidas_v2", "coincide"]].round(2).to_string(index=False), flush=True)
    c.to_csv(AQUI / "control_v1_v2.csv", index=False)
    p1_a_p3(v2, "corrida v2 (con corregir_ciclos)")
    # corrida 2: mismos desenrollados, sin corregir_ciclos
    def snaphu_guardado(nombre, igram, corr, nlooks):
        d = np.load(TMP2 / (nombre + "_out.npz")); return d["unw"], d["conncomp"]
    S.snaphu = snaphu_guardado; S.corregir_ciclos = lambda iono, valido, T, sigma=10: (iono, 0)
    sc = corrida("insar_serie_v2_sinciclos", pares, theta, nivel).astype({"f1": str, "f2": str})
    p1_a_p3(sc, "sin corregir_ciclos (descriptivo)")
    # escalones
    o = v2[v2.clase == "otro"][["f1", "f2", "zonas_corregidas", "rango_cm", "iono_rango_cm"]].merge(
        sc[sc.clase == "otro"][["f1", "f2", "rango_cm", "iono_rango_cm"]], on=["f1", "f2"], suffixes=("_con", "_sin"))
    ocho = v1[(v1.clase == "otro") & (v1.rango_cm >= 180)][["f1", "f2"]].assign(grupo="con escalón")   # los 8 del apartado 9
    o = o.merge(ocho, on=["f1", "f2"], how="left"); o["grupo"] = o.grupo.fillna("sin escalón")
    o["lectura"] = np.where(o.grupo == "con escalón", np.where(o.rango_cm_sin < MEDIO_ESCALON, "introducido por la corrección", "ya estaba"), "contraste")
    o.to_csv(AQUI / "diag_escalones.csv", index=False)
    print("\nESCALONES"); print(o.round(2).to_string(index=False))
    e = o[o.grupo == "con escalón"]; k_int = int((e.lectura == "introducido por la corrección").sum()); k_ya = int((e.lectura == "ya estaba").sum())
    glob = "la corrección es la causa" if k_int >= 6 else "la corrección no los quita" if k_ya >= 6 else "mixto"
    print("pares con escalón: %d (regla escrita para 8) | introducido %d, ya estaba %d -> %s" % (len(e), k_int, k_ya, glob), flush=True)


if __name__ == "__main__":
    main()
