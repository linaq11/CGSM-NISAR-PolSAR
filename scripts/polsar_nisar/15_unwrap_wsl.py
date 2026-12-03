# -*- coding: utf-8 -*-
"""Desenrollado con SNAPHU (snaphu-py), para correr dentro de WSL Ubuntu (~/snaphu_env), porque SNAPHU no tiene versión
para Windows. Lee un .npz con igram (complejo), corr y nlooks; escribe <salida>.npz con unw y conncomp.
USO (desde WSL): ~/snaphu_env/bin/python 15_unwrap_wsl.py entrada.npz salida.npz
"""
import sys

import numpy as np
import snaphu

d = np.load(sys.argv[1])
ig = d["igram"].astype(np.complex64); co = np.clip(np.nan_to_num(d["corr"]), 0, 1).astype(np.float32)
ntiles = (2, 2) if ig.size > 4e6 else (1, 1)
unw, cc = snaphu.unwrap(ig, co, nlooks=float(d["nlooks"]), cost="smooth", init="mcf", ntiles=ntiles, tile_overlap=64 if ntiles != (1, 1) else 0, nproc=4)
np.savez_compressed(sys.argv[2], unw=unw.astype(np.float32), conncomp=cc.astype(np.int32))
print("unw", ig.shape, "componentes", int(cc.max()), "fraccion en componente", float((cc > 0).mean()), flush=True)
