# -*- coding: utf-8 -*-
"""Lista los GSLC NISAR sobre la CGSM por trayectoria y fecha, con la versión (CRID) de cada uno, para armar la serie
de pares interferométricos. Si una fecha tiene varias versiones se queda la de nombre mayor (CRID más alto).
USO: polsar_env/Scripts/python 12_serie_fechas.py
SALIDA: serie_gslc_cgsm.csv
"""
from pathlib import Path

import asf_search as asf
import pandas as pd

AQUI = Path(__file__).resolve().parent
r = asf.search(platform="NISAR", processingLevel="GSLC", intersectsWith="POINT(-74.42 10.85)", start="2025-07-01")
filas = []
for x in r:
    n = x.properties["fileName"]
    if "QA_STATS" in n or not n.endswith(".h5"): continue
    p = n.split("_")    # NISAR_L2_PR_GSLC_<ciclo>_<path>_<dir>_<frame>_..._<inicio>_<fin>_<CRID>_...
    filas.append(dict(nombre=n, ciclo=int(p[4]), path=int(p[5]), dir=p[6], frame=int(p[7]), pol=p[9], fecha=p[11][:8], crid=p[13], url=x.properties["url"]))
t = pd.DataFrame(filas).sort_values(["path", "frame", "fecha", "nombre"]).drop_duplicates(["path", "frame", "fecha"], keep="last")
t.to_csv(AQUI / "serie_gslc_cgsm.csv", index=False)
print(t.groupby(["path", "dir", "frame"]).agg(n=("fecha", "size"), primera=("fecha", "min"), ultima=("fecha", "max"), crids=("crid", lambda s: ",".join(sorted(set(s))))).to_string())
