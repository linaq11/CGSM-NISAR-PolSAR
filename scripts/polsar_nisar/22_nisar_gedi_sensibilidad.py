# -*- coding: utf-8 -*-
r"""P11s, PREREGISTRO_nisar_gedi_sensibilidad.md (2026-11-19): ¿cambia P11 con los filtros GEDI adicionales de la clase?
F0 = huellas de P11 (control); F1 = F0 + sensitivity >= 0,98 + |elev_lowestmode - digital_elevation_model| < 50 m;
F2 = F1 + solar_elevation < 0 + haz de potencia completa (5, 6, 8, 11). Modelo, brazos y validación de 21_nisar_gedi_altura.py.
SALIDAS: nisar_gedi_sens_metricas.csv, nisar_gedi_sens_comparaciones.csv, nisar_gedi_sens_resultado.txt (caché: nisar_gedi_sens_extra.csv)
USO: python -X utf8 22_nisar_gedi_sensibilidad.py
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

AQUI = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("p11", AQUI / "21_nisar_gedi_altura.py"); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
F_S2, REPS, ANIOS = M.F_S2, M.REPS, ["2024", "2025"]
FULL = [5, 6, 8, 11]; EXTRA = ["elev_lowestmode", "digital_elevation_model", "solar_elevation"]


def extra_gee():
    f = AQUI / "nisar_gedi_sens_extra.csv"
    if f.exists():
        return pd.read_csv(f)
    import ee
    ee.Initialize(project="basic-buttress-338101"); ee.data.setDeadline(240000)
    aoi = ee.FeatureCollection("projects/basic-buttress-338101/assets/AOI_tesis_CGSM_v1").geometry()
    col = ee.ImageCollection("LARSE/GEDI/GEDI02_A_002_MONTHLY").filterBounds(aoi).filterDate("2024-01-01", "2026-01-01")

    def una(im, smin):
        q = im.select("quality_flag").eq(1).And(im.select("degrade_flag").eq(0)).And(im.select("sensitivity").gte(smin))
        return im.select(EXTRA).updateMask(q).sample(region=aoi, scale=25, geometries=True, dropNulls=True).map(lambda x: x.set("mes", im.date().format("YYYY-MM")))
    n_imp = col.map(lambda im: una(im, 1.01)).flatten().size().getInfo()
    assert n_imp == 0, "contraprueba (c): el filtro imposible no dio 0"
    fc = col.map(lambda im: una(im, 0.95)).flatten(); n = fc.size().getInfo(); filas = []
    for i in range(0, n, 4000):
        for x in fc.toList(4000, i).getInfo():
            lon, lat = x["geometry"]["coordinates"]; filas.append(dict(lon=lon, lat=lat, **{k: x["properties"].get(k) for k in ["mes"] + EXTRA}))
    t = pd.DataFrame(filas); assert len(t) == n; t["control_imposible"] = n_imp; t.to_csv(f, index=False); return t


def evaluar(nom, c, lin, filas, comps):
    y = c.rh98.to_numpy(float)
    brazos = {"s2": F_S2, "nisar": NIS("16"), "s1": S1, "s2_nisar": F_S2 + NIS("16"), "s2_s1": F_S2 + S1}
    R = {b: [] for b in brazos}
    for k in REPS:
        for b, cols in brazos.items():
            p = M.oof(c, cols, k); R[b].append(M.r2(y, p)); filas.append(dict(conjunto=nom, brazo=b, rep=k, n=len(c), r2=R[b][-1], rmse=M.rmse(y, p)))
    lin.append("%s: %d píxeles, %d bloques, rh98 mediana %.1f m | %s" % (nom, len(c), c.bloque12.nunique(), np.median(y),
               " | ".join("%s R2 %.3f (%s)" % (b, np.median(v), M.lectura(np.median(v))) for b, v in R.items()))); print(lin[-1], flush=True)
    for a, b in (("nisar", "s2"), ("nisar", "s1"), ("s1", "nisar"), ("s2_nisar", "s2"), ("s2_s1", "s2")):
        ok, dm, npos = M.supera(R[a], R[b]); comps.append(dict(conjunto=nom, a=a, b=b, dif_r2_mediana=round(dm, 3), reps_positivas=npos, supera=ok))
    return R


NIS = lambda suf, w="": ["%s%s_%s" % (v, w, suf) for v in ("C11", "C22", "hhhv", "H", "alfa", "dprvi")]
S1 = None


def main():
    global S1
    lin, filas, comps = [], [], []
    d = pd.read_csv(M.AGB / "salidas" / "gedi_cgsm_variables.csv"); d = d[d.anio.astype(str).isin(ANIOS)].reset_index(drop=True)
    ex = extra_gee(); n_imp = int(ex.control_imposible.iloc[0])
    for t in (d, ex):
        t["klon"], t["klat"] = t.lon.round(7), t.lat.round(7)
    ex = ex.drop_duplicates(["klon", "klat", "mes"]).drop(columns=["lon", "lat", "control_imposible"])
    dj = d.merge(ex, on=["klon", "klat", "mes"], how="left"); assert len(dj) == len(d)
    rec = dj[EXTRA].notna().all(1).mean()
    lin.append("contraprueba (a): unión recupera %d de %d huellas (%.1f %%)" % (dj[EXTRA].notna().all(1).sum(), len(dj), 100 * rec)); print(lin[-1], flush=True)
    assert rec >= 0.99, "la unión no recupera el 99 % de las huellas"
    lin.append("contraprueba (c): filtro imposible, %d huellas" % n_imp)
    dif = dj.elev_lowestmode - dj.digital_elevation_model
    lin.append("elev_lowestmode - digital_elevation_model: mediana %.2f m, p5 %.2f, p95 %.2f; |dif| >= 50 m: %d huellas"
               % (dif.median(), dif.quantile(.05), dif.quantile(.95), (dif.abs() >= 50).sum()))
    if abs(dif.median()) > 30:
        lin.append("AVISO: mediana absoluta > 30 m, posible diferencia de referencia vertical")
    # base completa de P11 con NISAR y S1 (misma caché de S1 que 21)
    g = M.preparar(d, ANIOS)
    for fecha, suf in (("20251216", "16"), ("20251204", "04")):
        t = M.leer_nisar(g.lon, g.lat, fecha); t.columns = [c + "_" + suf for c in t.columns]; g = pd.concat([g, t], axis=1)
    g = pd.concat([g, M.rasgos_s1(M.s1_px(g).set_index("k").loc[g.index].reset_index(drop=True))], axis=1)
    S1 = [c for c in g.columns if c.startswith("s1_")]; assert len(S1) == 14
    m1 = (dj.sensitivity >= 0.98) & (dif.abs() < 50); m2 = m1 & (dj.solar_elevation < 0) & dj.beam.isin(FULL)
    for nom, m in (("F0", pd.Series(True, index=dj.index)), ("F1", m1), ("F2", m2)):
        gs = M.preparar(dj[m.values], ANIOS)[["lon", "lat", "rh98"]]
        c = gs.merge(g.drop(columns="rh98"), on=["lon", "lat"], how="inner").dropna(subset=F_S2 + NIS("16") + S1).reset_index(drop=True)
        lin.append("%s: %d huellas antes de agrupar por píxel" % (nom, int(m.sum())))
        if len(c) < 300 or c.bloque12.nunique() < 8:
            lin.append("%s: %d píxeles, %d bloques: no evaluable por la regla" % (nom, len(c), c.bloque12.nunique())); print(lin[-1]); continue
        R = evaluar(nom, c, lin, filas, comps)
        if nom == "F0":
            assert len(c) == 3623 and abs(np.median(R["s2"]) - 0.363) <= 0.005, "contraprueba (b): F0 no reproduce P11"
            lin.append("contraprueba (b): F0 reproduce 3.623 píxeles y s2 %.3f" % np.median(R["s2"]))
        else:
            yb = np.random.default_rng(0).permutation(c.rh98.to_numpy(float)); r2s = M.r2(yb, M.oof(c, NIS("16"), 0, yb))
            lin.append("contraprueba (d), %s: nisar con rh98 barajado R2 %.3f" % (nom, r2s)); print(lin[-1], flush=True)
            assert r2s <= 0.05, "rh98 barajado con R2 > 0,05"
            lin.append("%s: regla P11s, NISAR %s" % (nom, "CAMBIA la conclusión (R2 >= 0,25)" if np.median(R["nisar"]) >= 0.25 else "sigue en no predice"))
    C = pd.DataFrame(comps); lin.append(C.to_string(index=False))
    pd.DataFrame(filas).to_csv(AQUI / "nisar_gedi_sens_metricas.csv", index=False); C.to_csv(AQUI / "nisar_gedi_sens_comparaciones.csv", index=False)
    (AQUI / "nisar_gedi_sens_resultado.txt").write_text("\n".join(lin), encoding="utf-8"); print("\n".join(lin), flush=True)


if __name__ == "__main__":
    main()
