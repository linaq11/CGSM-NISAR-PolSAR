# -*- coding: utf-8 -*-
r"""Recorte remoto de la frecuencia B de un GSLC NISAR ya recortado en la frecuencia A por 01_recorte_gslc.py.
La frecuencia B (banda angosta, otra frecuencia central) es la que permite separar la fase ionosférica por división del
espectro, como mostró el profesor en la clase del 29-oct-2026. Lee del MISMO producto (nombre tomado del atributo
'recorte' del archivo de la frecuencia A), con la misma ventana del AOI calculada sobre la grilla propia de la B.
Reusa Remoto, ventana y leer_por_franjas de 01_recorte_gslc.py. Reanudable por canal, igual que 01.
USO: polsar_env/Scripts/python 09_recorte_freqB.py 20251204 [path]
SALIDA: C:/LINA/NISAR_GSLC/NISAR_GSLC_<fecha>_P<path>_cgsm_freqB.h5
"""
import importlib.util
import sys
import threading
from pathlib import Path

import h5py

AQUI = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("recorte", AQUI / "01_recorte_gslc.py"); R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
GB = "science/LSAR/GSLC/grids/frequencyB"; R.G = GB
FECHA, PATH = R.FECHA, R.PATH
BASES = [Path("D:/TESIS_DATACUBE/NISAR_GSLC"), Path("C:/LINA/NISAR_GSLC")]
SALIDA = Path("C:/LINA/NISAR_GSLC")


def producto_de_la_A():
    for b in BASES:
        f = b / ("NISAR_GSLC_%s_P%03d_cgsm.h5" % (FECHA, PATH))
        if f.exists():
            with h5py.File(f, "r") as h: return h.attrs["recorte"].split("del producto ")[-1]
    raise FileNotFoundError("no hay recorte de la frecuencia A para %s" % FECHA)


def url_de(nombre):
    import asf_search as asf
    from datetime import datetime, timedelta
    d0 = datetime.strptime(FECHA, "%Y%m%d")
    r = asf.search(platform="NISAR", processingLevel="GSLC", start=(d0 - timedelta(days=1)).isoformat(), end=(d0 + timedelta(days=1)).isoformat(), intersectsWith="POINT(-74.42 10.85)")
    cand = [x for x in r if x.properties["fileName"] == nombre]
    assert cand, "el producto %s ya no aparece en ASF" % nombre
    return cand[0].properties["url"]


def main():
    import earthaccess
    earthaccess.login(strategy="netrc"); nombre = producto_de_la_A(); url = url_de(nombre); print("producto:", nombre, flush=True)
    fs = earthaccess.get_fsspec_https_session(); destino = SALIDA / ("NISAR_GSLC_%s_P%03d_cgsm_freqB.h5" % (FECHA, PATH)); parcial = Path(str(destino) + ".parcial")
    threading.Thread(target=R.vigilante, daemon=True).start()
    rem = R.Remoto(fs, url); g = rem.g
    pols = [p.decode() if isinstance(p, bytes) else p for p in g["listOfPolarizations"][()]]
    x = g["xCoordinates"][:]; y = g["yCoordinates"][:]; i0, i1, j0, j1 = R.ventana(x, y)
    print("polarizaciones B:", pols, "| espaciado x:", float(g["xCoordinateSpacing"][()]), "| ventana: filas %d-%d, columnas %d-%d" % (i0, i1, j0, j1), flush=True)
    with h5py.File(str(parcial), "a") as ho:
        go = ho.require_group(GB)
        for k in pols + ["mask"]:
            if k not in g: continue
            if k in go and go[k].shape == (i1 - i0, j1 - j0): print("   %s ya estaba en el parcial, se salta" % k, flush=True); continue
            if k in go: del go[k]
            arr = R.leer_por_franjas(rem, k, i0, i1, j0, j1); d = go.create_dataset(k, data=arr, chunks=(512, 512), compression="gzip", compression_opts=1)
            for ak, av in g[k].attrs.items(): d.attrs[ak] = av
            ho.flush(); del arr
        g = rem.g; h = rem.h
        for k in ("xCoordinates", "yCoordinates"):
            if k in go: del go[k]
        go.create_dataset("xCoordinates", data=x[j0:j1]); go.create_dataset("yCoordinates", data=y[i0:i1])
        for k in ("xCoordinateSpacing", "yCoordinateSpacing", "projection", "listOfPolarizations", "centerFrequency", "numberOfSubSwaths", "azimuthBandwidth", "rangeBandwidth", "slantRangeSpacing"):
            if k in g:
                if k in go: del go[k]
                d = go.create_dataset(k, data=g[k][()])
                for ak, av in g[k].attrs.items(): d.attrs[ak] = av
        for ak, av in g.attrs.items(): go.attrs[ak] = av
        if "science/LSAR/identification" in ho: del ho["science/LSAR/identification"]
        h.copy("science/LSAR/identification", ho.require_group("science/LSAR"), name="identification")
        for ak, av in h.attrs.items(): ho.attrs[ak] = av
        ho.attrs["recorte"] = "frecuencia B; AOI_tesis_CGSM_v1 + 500 m; filas %d-%d, columnas %d-%d del producto %s" % (i0, i1, j0, j1, nombre)
    rem.cerrar(); parcial.replace(destino); print("escrito:", destino, "%.2f GB" % (destino.stat().st_size / 1e9), flush=True)


if __name__ == "__main__":
    main()
