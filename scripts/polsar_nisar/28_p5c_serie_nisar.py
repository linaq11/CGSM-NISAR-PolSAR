# -*- coding: utf-8 -*-
r"""P5c (preregistrado el 2026-11-23 en PLAN_polsar_nisar_cgsm.md, sección 4h; copia congelada en preregistros/):
serie de NISAR (14 GCOV de la trayectoria 11) frente a la serie de Sentinel-1, en cinco clases, con el diseño de P5b.

1. Extrae HH y HV (gamma cero, dB) de los 14 GCOV en los 880 puntos, píxel y 3 x 3, con extraer() de 27_p7_gslc_gcov.py
   (caché p5c_gcov_puntos.csv).
2. Las 14 variables de la serie con la definición de Sentinel-1: medianas seca (16-dic, 28-dic, 9-ene) y húmeda (6, 18 y
   30-sep, 29-oct, 22-nov) de HH, HV y HV − HH; mínimo, máximo, amplitud y desviación de HH y HV.
3. Random Forest con oof() de 40_ablacion_entradas; brazos nisar_serie, s1, nisar_1fecha, union, union_nisar_serie.
   Contrastes con Holm en la principal: (a) nisar_serie − s1, (d) nisar_serie − nisar_1fecha, (b) union_nisar_serie − union.
   Sensibilidades: 3 x 3 y etiquetas v1.1. Contraprueba: etiquetas barajadas dentro de los bloques.
SALIDAS: p5c_resultados.csv, p5c_contrastes.csv, p5c_f1_clases.csv, p5c_resultado.txt
USO: python -X utf8 28_p5c_serie_nisar.py
"""
import importlib.util
import os
from pathlib import Path

AQUI = Path(__file__).resolve().parent


def mod(n, f):
    s = importlib.util.spec_from_file_location(n, f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m19 = mod("m19", AQUI / "19_rf_cinco_clases_s1.py")          # fija PROJ_DATA de rasterio
m27 = mod("m27", AQUI / "27_p7_gslc_gcov.py")
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from sklearn.metrics import f1_score

FECHAS = {"20251029": "NISAR_AOI_20251029_083_4.h5", "20251122": "NISAR_AOI_20251122_083_4.h5", "20251204": "NISAR_AOI_20251204_083_4.h5",
          "20251216": "NISAR_AOI_20251216_083_4.h5", "20251228": "NISAR_AOI_20251228_083_4.h5", "20260109": "NISAR_AOI_20260109_083_4.h5"}
for f in ("20260626", "20260708", "20260720", "20260813", "20260825", "20260906", "20260918", "20260930"):
    FECHAS[f] = "NISAR_AOI_%s_D083.h5" % f
SECA, HUMEDA = ["20251216", "20251228", "20260109"], ["20260906", "20260918", "20260930", "20251029", "20251122"]
CLASES = m19.CLASES; BUFER = m19.BUFER


def extraer_serie():
    cache = AQUI / "p5c_gcov_puntos.csv"
    if cache.exists():
        print("leído:", cache.name); return pd.read_csv(cache)
    s = pd.read_csv(AQUI / "polsar_puntos_20251216_P011.csv").set_index("id")
    with rasterio.open(m27.REF) as r: perfil = dict(crs=r.crs, transform=r.transform, width=r.width, height=r.height)
    x, y = Transformer.from_crs(4326, 9377, always_xy=True).transform(s.lon.values, s.lat.values)
    fil, col = rasterio.transform.rowcol(perfil["transform"], x, y)
    fil = np.clip(np.asarray(fil), 0, perfil["height"] - 1); col = np.clip(np.asarray(col), 0, perfil["width"] - 1)
    m27.ARCH.update({f: (a, "P011") for f, a in FECHAS.items()})
    partes = []
    for f in FECHAS:
        g = m27.extraer(f, s, perfil, fil, col)[["HH_gamma0", "HH_gamma0_3x3", "HV_gamma0", "HV_gamma0_3x3"]]
        partes.append(g.rename(columns=lambda c: c.replace("_gamma0", "") + "_" + f))
    t = pd.concat(partes, axis=1).reset_index(); t.to_csv(cache, index=False); print("escrito:", cache.name, t.shape); return t


def rasgos_serie(t, suf):
    sx = "_3x3" if suf == "3x3" else ""
    g = lambda pol, f: t["%s%s_%s" % (pol, sx, f)].astype(float)
    out = {"id": t.id}
    for est, fs in (("seca", SECA), ("humeda", HUMEDA)):
        hh = pd.concat([g("HH", f) for f in fs], axis=1).median(1); hv = pd.concat([g("HV", f) for f in fs], axis=1).median(1)
        out["ns_" + est + "_HH"], out["ns_" + est + "_HV"], out["ns_" + est + "_HVmHH"] = hh, hv, hv - hh
    for pol in ("HH", "HV"):
        a = pd.concat([g(pol, f) for f in FECHAS], axis=1)
        out["ns_min_" + pol], out["ns_max_" + pol] = a.min(1), a.max(1)
        out["ns_amp_" + pol], out["ns_sd_" + pol] = a.max(1) - a.min(1), a.std(1)
    return pd.DataFrame(out)


def main():
    v01 = m19.mod("v01", m19.R3 / "01_variables_2025.py"); abl = m19.mod("abl", m19.MUESTRA / "40_ablacion_entradas.py"); abl.N_REP = 5000
    OPT = v01.F_S2 + v01.F_AE; d0 = pd.read_csv(m19.R3 / "variables_2025_puntos.csv")
    for c in OPT:
        if d0[c].isna().any(): d0[c] = d0[c].fillna(d0[c].median())
    s1 = m19.rasgos(m19.s1_pixel(d0)); S1 = [c for c in s1.columns if c != "id"]; assert len(S1) == 14
    d0 = d0.merge(s1, on="id", how="left")
    for c in S1: d0[c] = d0[c].fillna(d0[c].median())
    v11 = pd.read_csv(m19.MUESTRA / "etiquetas_2025_ampliada3.csv")[["id", "clase_final_v11"]]
    d0 = d0.merge(v11, on="id", how="left"); d0["y13"] = d0.clase_final.replace(m19.UNE); d0["y11"] = d0.clase_final_v11.replace(m19.UNE)
    assert sorted(d0.y13.unique()) == CLASES
    t = extraer_serie()
    print("NaN por fecha (píxel):", {f: int(t["HH_" + f].isna().sum()) for f in FECHAS}, flush=True)

    filas, cons, f1s = [], [], []
    for nom, suf, ycol in (("principal", "pixel", "y13"), ("3x3", "3x3", "y13"), ("v1.1", "pixel", "y11")):
        d = d0.copy()
        ns = rasgos_serie(t, suf); NS = [c for c in ns.columns if c != "id"]; assert len(NS) == 14
        n1 = m19.nisar("20251216", suf); N1 = [c for c in n1.columns if c != "id"]
        d = d.merge(ns, on="id", how="left").merge(n1, on="id", how="left")
        for c in NS + N1: d[c] = d[c].fillna(d[c].median())
        d["clase_final"] = d[ycol]
        y, bl = d.clase_final.to_numpy(), d.bloque12.to_numpy(); rng = np.random.default_rng(20261026)
        brazos = {"nisar_serie": NS, "s1": S1, "nisar_1fecha": N1, "union": OPT, "union_nisar_serie": OPT + NS}
        P = {k: abl.oof(d, cols, BUFER) for k, cols in brazos.items()}
        m = {k: abl.macro(y, p, CLASES) for k, p in P.items()}
        if nom == "principal":                      # contraprueba: etiquetas barajadas dentro de cada bloque
            db = d.copy(); rb = np.random.default_rng(20261123)
            db["clase_final"] = db.groupby("bloque12").clase_final.transform(lambda s_: rb.permutation(s_.values))
            m["contraprueba_nisar_serie_barajado"] = abl.macro(db.clase_final.to_numpy(), abl.oof(db, NS, BUFER), CLASES)
        filas.append(dict(variante=nom, **{"macro_f1_" + k: round(v, 3) for k, v in m.items()}))
        for k, p in P.items():
            f1s.append(dict(variante=nom, brazo=k, **{c: round(x, 3) for c, x in zip(CLASES, f1_score(y, p, labels=CLASES, average=None, zero_division=0))}))
        for cid, a, b in (("a", "nisar_serie", "s1"), ("d", "nisar_serie", "nisar_1fecha"), ("b", "union_nisar_serie", "union")):
            dif, pv = abl.permutacion_bloques(y, P[a], P[b], bl, CLASES, rng); nb, nc, pm = abl.mcnemar(y, P[a], P[b])
            cons.append(dict(variante=nom, contraste=cid, brazo_a=a, brazo_b=b, dif=round(float(dif), 4), p_perm=round(float(pv), 4), mcnemar_b=nb, mcnemar_c=nc, p_mcnemar=round(pm, 4)))
        print(nom, " | ".join("%s %.3f" % (k, v) for k, v in m.items()), flush=True)
    C = pd.DataFrame(cons); C["p_holm"] = np.nan
    pr = C.variante == "principal"; C.loc[pr, "p_holm"] = m19.holm(C.loc[pr, "p_perm"].values).round(4)
    R = pd.DataFrame(filas)
    R.to_csv(AQUI / "p5c_resultados.csv", index=False); C.to_csv(AQUI / "p5c_contrastes.csv", index=False); pd.DataFrame(f1s).to_csv(AQUI / "p5c_f1_clases.csv", index=False)
    txt = [R.to_string(index=False), "", C.to_string(index=False), ""]
    for r in C[pr].itertuples():
        v = "mejora" if (r.dif > 0.02 and r.p_holm < 0.05) else ("empeora" if (r.dif < -0.02 and r.p_holm < 0.05) else "sin diferencia por la regla")
        txt.append("(%s) %s − %s: %+.3f, p de Holm %.3f -> %s" % (r.contraste, r.brazo_a, r.brazo_b, r.dif, r.p_holm, v))
    (AQUI / "p5c_resultado.txt").write_text("\n".join(txt), encoding="utf-8"); print("\n".join(txt))


if __name__ == "__main__":
    main()
