# -*- coding: utf-8 -*-
r"""Coherencia interferométrica NISAR GSLC en los puntos de la muestra (PREREGISTRO_coherencia_trayectoria.md, punto 3).
Lee por ventanas de los recortes HDF5 de dos fechas del mismo track y calcula, por punto, la coherencia compleja
|sum(s1 conj(s2))| / sqrt(sum|s1|^2 sum|s2|^2) en ventanas de 7 x 7 y 15 x 15 píxeles (5 m) para HH y HV.
USO: polsar_env/Scripts/python 01_coherencia_puntos.py 20251204 20251216 11 D:/TESIS_DATACUBE/NISAR_GSLC
SALIDA: coherencia_puntos_<f1>_<f2>_P<path>.csv
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from pyproj import Transformer

F1, F2, PATH, BASE = sys.argv[1], sys.argv[2], int(sys.argv[3]), Path(sys.argv[4]); BASE2 = Path(sys.argv[5]) if len(sys.argv) > 5 else BASE
AQUI = Path(__file__).resolve().parent; MU = Path("C:/LINA/UNAL 2626-1/AVANCE TESIS/MUESTRA_2025")
G = "science/LSAR/GSLC/grids/frequencyA"; VENTANAS = (7, 15)


def main():
    a = h5py.File(BASE / ("NISAR_GSLC_%s_P%03d_cgsm.h5" % (F1, PATH)), "r"); b = h5py.File(BASE2 / ("NISAR_GSLC_%s_P%03d_cgsm.h5" % (F2, PATH)), "r")
    xa, ya, xb, yb = a[G + "/xCoordinates"][()], a[G + "/yCoordinates"][()], b[G + "/xCoordinates"][()], b[G + "/yCoordinates"][()]
    print("mallas", xa.shape, ya.shape, xb.shape, yb.shape, "dx", xa[1] - xa[0], "dy", ya[1] - ya[0], "iguales", np.array_equal(xa, xb) and np.array_equal(ya, yb), flush=True)
    dc, df = int(round((xa[0] - xb[0]) / (xa[1] - xa[0]))), int(round((ya[0] - yb[0]) / (ya[1] - ya[0])))   # desplazamiento de la malla b respecto a la a
    print("desplazamiento b-a (col, fil):", dc, df, flush=True)
    e = pd.read_csv(MU / "etiquetas_2025_ampliada3.csv")[["id", "lon", "lat"]]
    x, y = Transformer.from_crs("EPSG:4326", "EPSG:32618", always_xy=True).transform(e.lon.to_numpy(), e.lat.to_numpy())
    col = np.round((x - xa[0]) / (xa[1] - xa[0])).astype(int); fil = np.round((y - ya[0]) / (ya[1] - ya[0])).astype(int)
    filas = []; H, W = len(ya), len(xa)
    for i, (pid, c, f) in enumerate(zip(e.id, col, fil)):
        r = dict(id=int(pid))
        for w in VENTANAS:
            m = w // 2
            for pol in ("HH", "HV"):
                v = np.nan
                if m <= f < H - m and m <= c < W - m and m <= f + df < len(yb) - m and m <= c + dc < len(xb) - m:
                    s1 = a[G + "/" + pol][f - m:f + m + 1, c - m:c + m + 1]; s2 = b[G + "/" + pol][f + df - m:f + df + m + 1, c + dc - m:c + dc + m + 1]
                    ok = np.isfinite(s1) & np.isfinite(s2) & (np.abs(s1) > 0) & (np.abs(s2) > 0)
                    if ok.sum() >= 0.8 * w * w:
                        s1, s2 = s1[ok], s2[ok]; v = float(np.abs((s1 * np.conj(s2)).sum()) / np.sqrt((np.abs(s1) ** 2).sum() * (np.abs(s2) ** 2).sum()))
                r["gamma_%s_%d" % (pol, w)] = v
        filas.append(r)
        if (i + 1) % 200 == 0:
            print(i + 1, "puntos", flush=True)
    t = pd.DataFrame(filas); s = AQUI / ("coherencia_puntos_%s_%s_P%03d.csv" % (F1, F2, PATH)); t.to_csv(s, index=False)
    print(t.drop(columns="id").describe().round(3).to_string()); print("escrito", s)


if __name__ == "__main__":
    main()
