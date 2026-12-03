# -*- coding: utf-8 -*-
r"""Serie de pares NISAR (trayectoria 11, HH) según PREREGISTRO_insar_serie.md.
Por par consecutivo dentro de una misma versión (CRID): interferograma A a 25 m y A, B a 200 m; desenrollado con SNAPHU
en WSL (15_unwrap_wsl.py); ionosfera por división del espectro sobre toda el área; cambio vertical equivalente;
estadísticas por clase (mapa_pixel_2025) en píxeles con coherencia > 0,5 dentro de la mayor componente de SNAPHU.
Reusa funciones de 11_insar_degradado.py. Reanudable: un par ya procesado (insar_par_<f1>_<f2>.csv) se salta.
USO: polsar_env/Scripts/python 14_insar_serie.py            (procesa los pares con recortes listos y evalúa P1 a P3)
SALIDAS: insar_serie/insar_par_<f1>_<f2>.csv, insar_serie/dh_<f1>_<f2>_25m.tif, insar_serie_resultados.csv,
         fig_insar_serie.png
"""
import importlib.util
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage, stats

AQUI = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ins", AQUI / "11_insar_degradado.py"); I = importlib.util.module_from_spec(spec); spec.loader.exec_module(I)
GA, GBF, UMBRAL = I.GA, I.GBF, I.UMBRAL
SAL = AQUI / "insar_serie"; SAL.mkdir(exist_ok=True)
TMP = Path("C:/LINA/NISAR_GSLC/insar"); TMP.mkdir(parents=True, exist_ok=True)
WSL_PY = "/home/linaq/snaphu_env/bin/python"
CLASES_EVAL = {3: "manglar_degradado", 4: "manglar_intacto", 2: "humedal_herbaceo", 5: "otro"}


def wsl(p): s = str(p).replace("\\", "/"); return "/mnt/" + s[0].lower() + s[2:]


def snaphu(nombre, igram, corr, nlooks):
    ent, sal = TMP / (nombre + "_in.npz"), TMP / (nombre + "_out.npz")
    np.savez(ent, igram=igram.astype(np.complex64), corr=np.nan_to_num(corr).astype(np.float32), nlooks=nlooks)
    r = subprocess.run(["wsl", "-d", "Ubuntu", "--", WSL_PY, wsl(AQUI / "15_unwrap_wsl.py"), wsl(ent), wsl(sal)], capture_output=True, text=True)
    if r.returncode != 0: raise RuntimeError("SNAPHU falló en %s: %s" % (nombre, r.stderr[-800:]))
    print("   ", nombre, r.stdout.strip(), flush=True)
    d = np.load(sal); ent.unlink(); return d["unw"], d["conncomp"]


def principal(cc):
    v = cc[cc > 0]
    return cc == (np.bincount(v).argmax() if v.size else -1)


def corregir_ciclos(iono, valido, T, sigma=10):
    """Desviación declarada (PREREGISTRO_insar_serie.md): un ciclo de error al enlazar zonas aisladas en el desenrollado
    de A o B se vuelve un escalón de T = 2 pi fA fB / |fB^2 - fA^2| en la ionosfera. Cada zona aislada de celdas válidas,
    de la mayor a la menor, se compara con la ionosfera suavizada de las zonas ya aceptadas y se le quita el número entero
    de escalones que la separa."""
    lab, n = ndimage.label(valido)
    if n <= 1: return iono, 0
    orden = np.argsort(ndimage.sum(valido, lab, range(1, n + 1)))[::-1] + 1
    base = lab == orden[0]; cambiadas = 0
    for r in orden[1:]:
        m = lab == r; ref = I.suavizar(np.where(base, iono, 0.0), base, sigma)
        k = int(np.round(np.median(iono[m] - ref[m]) / T))
        if k: iono[m] -= k * T; cambiadas += 1
        base |= m
    return iono, cambiadas


def interferogramas(f1, f2):
    a1, a2, b1, b2 = I.abrir_a(f1), I.abrir_a(f2), I.abrir_b(f1), I.abrir_b(f2)
    xa, ya, xb = a1[GA + "/xCoordinates"][()], a1[GA + "/yCoordinates"][()], b1[GBF + "/xCoordinates"][()]
    assert np.array_equal(xa, a2[GA + "/xCoordinates"][()]) and np.array_equal(ya, a2[GA + "/yCoordinates"][()]), "mallas A distintas"
    assert np.array_equal(xb, b2[GBF + "/xCoordinates"][()]), "mallas B distintas"
    k = int(round((xb[0] - xa[0]) / (xa[1] - xa[0]))); assert k >= 0, "B empieza antes que A"
    fA = float(a1[GA + "/centerFrequency"][()]); fB = float(b1[GBF + "/centerFrequency"][()])
    nf = len(ya) // 40 * 40; nc25 = len(xa) // 5 * 5; nc200 = min(len(xb) // 5 * 40, len(xa) - k) // 40 * 40
    n25 = np.zeros((nf // 5, nc25 // 5), complex); q1 = np.zeros(n25.shape); q2 = np.zeros(n25.shape)
    nA = np.zeros((nf // 40, nc200 // 40), complex); r1 = np.zeros(nA.shape); r2 = np.zeros(nA.shape)
    for r in range(0, nf, 400):
        s1 = a1[GA + "/HH"][r:r + 400, :].astype(np.complex64); s2 = a2[GA + "/HH"][r:r + 400, :].astype(np.complex64)
        ok = np.isfinite(s1) & np.isfinite(s2) & (s1 != 0) & (s2 != 0); s1[~ok] = 0; s2[~ok] = 0
        p = s1 * np.conj(s2); i1, i2 = np.abs(s1) ** 2, np.abs(s2) ** 2; a, b = r // 5, (r + 400) // 5; c, d = r // 40, (r + 400) // 40
        n25[a:b] = I.bloques(p[:, :nc25], 5, 5); q1[a:b] = I.bloques(i1[:, :nc25], 5, 5); q2[a:b] = I.bloques(i2[:, :nc25], 5, 5)
        sl = slice(k, k + nc200); nA[c:d] = I.bloques(p[:, sl], 40, 40); r1[c:d] = I.bloques(i1[:, sl], 40, 40); r2[c:d] = I.bloques(i2[:, sl], 40, 40)
    t1 = b1[GBF + "/HH"][:nf, :].astype(np.complex64); t2 = b2[GBF + "/HH"][:nf, :].astype(np.complex64)
    ok = np.isfinite(t1) & np.isfinite(t2) & (t1 != 0) & (t2 != 0); t1[~ok] = 0; t2[~ok] = 0
    w = nA.shape[1]; nB = I.bloques(t1 * np.conj(t2), 40, 5)[:, :w]; u1 = I.bloques(np.abs(t1) ** 2, 40, 5)[:, :w]; u2 = I.bloques(np.abs(t2) ** 2, 40, 5)[:, :w]
    n25s = ndimage.uniform_filter(n25.real, 3) + 1j * ndimage.uniform_filter(n25.imag, 3)
    g25 = np.abs(n25s) / np.sqrt(ndimage.uniform_filter(q1, 3) * ndimage.uniform_filter(q2, 3) + 1e-30)
    gA = np.abs(nA) / np.sqrt(r1 * r2 + 1e-30); gB = np.abs(nB) / np.sqrt(u1 * u2 + 1e-30)
    return dict(n25s=n25s, g25=g25, nA=nA, gA=gA, nB=nB, gB=gB, fA=fA, fB=fB, k=k, xa=xa, ya=ya, nombre=a1.attrs["recorte"].split("del producto ")[-1])


def nivel_remolino():
    d = pd.read_csv(Path("C:/LINA/UNAL 2626-1/RADAR/nivel_ideam_instantaneo.csv"), dtype={"codigoestacion": str}, low_memory=False)
    d = d[d.codigoestacion == "2904700095"]; d["t"] = pd.to_datetime(d.fechaobservacion)
    return d.groupby("t").valorobservado.mean().sort_index()


def nivel_en(serie, nombre_producto):
    """Nivel a la hora local (UTC-5) más cercana a la toma; NaN si no hay dato en 3 h."""
    t = pd.Timestamp(nombre_producto.split("_")[11]) - pd.Timedelta(hours=5)
    i = serie.index.get_indexer([t], method="nearest")[0]
    return float(serie.iloc[i]) if abs(serie.index[i] - t) <= pd.Timedelta(hours=3) else np.nan


def procesar(f1, f2, n1, n2, theta, clase_cache, nivel):
    out = SAL / ("insar_par_%s_%s.csv" % (f1, f2))
    if out.exists(): return pd.read_csv(out)
    print("par", f1, f2, flush=True)
    D = interferogramas(f1, f2); par = "%s_%s" % (f1, f2)
    uA, ccA = snaphu(par + "_A200", D["nA"], D["gA"], 1600); uB, ccB = snaphu(par + "_B200", D["nB"], D["gB"], 200); u25, cc25 = snaphu(par + "_A25", D["n25s"], D["g25"], 225)
    fA, fB = D["fA"], D["fB"]
    valido = principal(ccA) & principal(ccB) & (D["gA"] > 0.3) & (D["gB"] > 0.3)
    a_nd = (uA * fA - uB * fB) / (fA ** 2 - fB ** 2); iono = (uA * fA - a_nd * fA ** 2) / fA     # phi = a f + b/f; ionosfera en A = b/fA
    T = 2 * np.pi * fA * fB / abs(fB ** 2 - fA ** 2); iono, n_ciclos = corregir_ciclos(iono, valido, T)
    print("    zonas aisladas corregidas por ciclos: %d" % n_ciclos, flush=True)
    iono = iono - np.median(iono[valido]); iono_s = I.suavizar(np.where(valido, iono, 0.0), valido, 2000 / 200)
    io25 = np.full(u25.shape, np.nan); z = ndimage.zoom(iono_s, 8, order=1); off = D["k"] // 5
    hh, ww = min(z.shape[0], io25.shape[0]), min(z.shape[1], io25.shape[1] - off); io25[:hh, off:off + ww] = z[:hh, :ww]
    a_dh = I.C / fA / (4 * np.pi * np.cos(np.radians(theta)))
    dh = (u25 - io25) * a_dh * 100; dh_sin = u25 * a_dh * 100                       # cm; dh_sin: sin corregir ionosfera
    uso = (D["g25"] > UMBRAL) & principal(cc25) & np.isfinite(dh)
    xa, ya = D["xa"], D["ya"]; dx, dy = xa[1] - xa[0], ya[1] - ya[0]
    import rasterio
    tr = rasterio.transform.Affine(5 * dx, 0, xa[0] - dx / 2, 0, 5 * dy, ya[0] - dy / 2)
    if "clase" not in clase_cache:
        from rasterio.warp import reproject, Resampling
        c = np.zeros(u25.shape, np.uint8)
        with rasterio.open(I.MAPA) as src: reproject(src.read(1), c, src_transform=src.transform, src_crs=src.crs, dst_transform=tr, dst_crs="EPSG:32618", resampling=Resampling.mode)
        clase_cache["clase"] = c
    clase = clase_cache["clase"]
    with rasterio.open(SAL / ("dh_%s_25m.tif" % par), "w", driver="GTiff", width=dh.shape[1], height=dh.shape[0], count=1, dtype="float32", crs="EPSG:32618", transform=tr, nodata=np.nan, compress="deflate") as o:
        o.write(np.where(uso, dh, np.nan).astype(np.float32), 1)
    filas = []
    for cod, nom in CLASES_EVAL.items():
        sel = clase == cod; e = sel & uso; v = dh[e]; vs = dh_sin[e]
        p5, p95 = np.percentile(v, [5, 95]) if v.size else (np.nan, np.nan); s5, s95 = np.percentile(vs, [5, 95]) if vs.size else (np.nan, np.nan)
        filas.append(dict(f1=f1, f2=f2, dias=(pd.Timestamp(f2) - pd.Timestamp(f1)).days, clase=nom, pixeles=int(sel.sum()), usados=int(e.sum()), frac_usada=e.sum() / max(sel.sum(), 1),
                          mediana_cm=float(np.median(v)) if v.size else np.nan, p5_cm=p5, p95_cm=p95, rango_cm=p95 - p5, rango_sin_iono_cm=s95 - s5,
                          frac_coherente=float((D["g25"][sel] > UMBRAL).mean()) if sel.any() else np.nan, frac_comp_principal_25=float(principal(cc25).mean()),
                          celdas_iono=int(valido.sum()), zonas_corregidas=n_ciclos, iono_rango_cm=float(np.subtract(*np.percentile(iono_s[valido] * a_dh * 100, [95, 5]))) if valido.any() else np.nan,
                          nivel1_m=nivel_en(nivel, n1), nivel2_m=nivel_en(nivel, n2)))
    t = pd.DataFrame(filas); t.to_csv(out, index=False); print(t[["clase", "usados", "mediana_cm", "rango_cm", "rango_sin_iono_cm", "iono_rango_cm"]].round(2).to_string(index=False), flush=True)
    return t


def exploratoria(pares_hechos, clase, tile=200):
    """Análisis EXPLORATORIO, añadido después de ver el primer par (PREREGISTRO_insar_serie.md, punto 7): dentro de celdas
    de 5 km (200 px de 25 m) que tengan al menos 200 píxeles de degradado y 200 de "otro", rango 5-95 % de dh de cada
    clase. No tiene umbral ni entra en P1 a P3. Si clase es None, la reproyecta sobre la malla del primer GeoTIFF."""
    import rasterio
    filas = []
    for f1, f2 in pares_hechos:
        with rasterio.open(SAL / ("dh_%s_%s_25m.tif" % (f1, f2))) as r:
            dh = r.read(1)
            if clase is None:
                from rasterio.warp import reproject, Resampling
                clase = np.zeros(dh.shape, np.uint8)
                with rasterio.open(I.MAPA) as src: reproject(src.read(1), clase, src_transform=src.transform, src_crs=src.crs, dst_transform=r.transform, dst_crs=r.crs, resampling=Resampling.mode)
        for i0 in range(0, dh.shape[0], tile):
            for j0 in range(0, dh.shape[1], tile):
                sl = (slice(i0, i0 + tile), slice(j0, j0 + tile)); d = dh[sl]; c = clase[sl]; m = np.isfinite(d)
                a, b = d[m & (c == 3)], d[m & (c == 5)]
                if a.size >= 200 and b.size >= 200:
                    filas.append(dict(f1=f1, f2=f2, i0=i0, j0=j0, rango_degradado_cm=np.subtract(*np.percentile(a, [95, 5])), rango_otro_cm=np.subtract(*np.percentile(b, [95, 5]))))
    t = pd.DataFrame(filas)
    if t.empty: return t
    t.to_csv(AQUI / "insar_serie_exploratoria_celdas5km.csv", index=False)
    r = t.groupby(["f1", "f2"]).agg(celdas=("i0", "size"), mediana_degradado_cm=("rango_degradado_cm", "median"), mediana_otro_cm=("rango_otro_cm", "median"),
                                    frac_degradado_mayor=("rango_degradado_cm", lambda s: float((s > t.loc[s.index, "rango_otro_cm"]).mean())))
    print("\nEXPLORATORIO (no preregistrado): rango dentro de celdas de 5 km con degradado y otro a la vez")
    print(r.round(2).to_string()); print("pares con degradado más variable que otro en la mediana de celdas: %d de %d" % ((r.mediana_degradado_cm > r.mediana_otro_cm).sum(), len(r)))
    return r


def main():
    s = pd.read_csv(AQUI / "serie_gslc_cgsm.csv", dtype={"fecha": str}); s = s[s.path == 11].sort_values("fecha")
    pares = [(a, b) for crid, g in s.groupby("crid") for a, b in zip(g.itertuples(), list(g.itertuples())[1:])]
    theta = None; cache = {}; nivel = nivel_remolino(); res = []
    for a, b in pares:
        listo = all(Path(p).exists() for p in [I.Path("C:/LINA/NISAR_GSLC") / ("NISAR_GSLC_%s_P011_cgsm_freqB.h5" % f) for f in (a.fecha, b.fecha)])
        try: I.abrir_a(a.fecha).close(); I.abrir_a(b.fecha).close()
        except FileNotFoundError: listo = False
        if not listo: print("sin recortes todavía:", a.fecha, b.fecha, flush=True); continue
        if theta is None:
            h = I.abrir_a("20251204"); xa, ya = h[GA + "/xCoordinates"][()], h[GA + "/yCoordinates"][()]
            inc, xi, yi, zi = I.angulo_incidencia(h.attrs["recorte"].split("del producto ")[-1]); iz = int(np.argmin(np.abs(zi)))
            jx = (xi >= xa.min()) & (xi <= xa.max()); jy = (yi >= ya.min()) & (yi <= ya.max())
            theta = float(np.nanmean(inc[iz][np.ix_(jy, jx)])); print("incidencia media sobre el recorte: %.2f" % theta, flush=True)
        res.append(procesar(a.fecha, b.fecha, a.nombre, b.nombre, theta, cache, nivel))
    if not res: return
    t = pd.concat(res); t.to_csv(AQUI / "insar_serie_resultados.csv", index=False)
    piv = t.pivot_table(index=["f1", "f2"], columns="clase", values=["rango_cm", "mediana_cm"]); n = len(piv)
    p1 = (piv["rango_cm"]["otro"] <= 6).sum(); p2 = (piv["rango_cm"]["manglar_degradado"] > piv["rango_cm"]["otro"]).sum()
    niv = t[t.clase == "otro"].set_index(["f1", "f2"]); dn = niv.nivel2_m - niv.nivel1_m
    rel = piv["mediana_cm"]["manglar_degradado"] - piv["mediana_cm"]["otro"]
    d3 = pd.concat([rel.rename("rel"), dn.rename("dn")], axis=1).dropna(); ok = pd.Series(True, index=d3.index)   # alinear por (f1, f2): rel va por fecha y dn por orden de proceso
    rho, pv = stats.spearmanr(d3.rel, d3.dn) if len(d3) >= 4 else (np.nan, np.nan)
    print("\nPares procesados: %d de %d" % (n, len(pares)))
    print("P1: rango de 'otro' <= 6 cm en %d de %d pares -> %s" % (p1, n, "cumple" if p1 >= n / 2 else "NO cumple"))
    print("P2: rango de degradado > 'otro' en %d de %d pares -> %s" % (p2, n, "cumple" if p2 >= 2 * n / 3 else "NO cumple"))
    print("P3: Spearman (degradado - otro) frente a cambio de Remolino: rho %.2f, p %.3f, n %d -> %s" % (rho, pv, ok.sum(), "cumple" if abs(rho) >= 0.5 else "NO cumple"))
    exploratoria([(a, b) for a, b in piv.index], cache.get("clase"))


if __name__ == "__main__":
    main()
