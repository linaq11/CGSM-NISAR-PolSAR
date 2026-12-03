"""Coherencia a 12 días por clase (v1.1): mediana y fracción de puntos sobre 0,5,
umbral que el profesor usó en Córdoba (clase de radar del 29-oct-2026)."""
from pathlib import Path
import pandas as pd

AQUI = Path(__file__).resolve().parent
MU = Path("C:/LINA/UNAL 2626-1/AVANCE TESIS/MUESTRA_2025")
e = pd.read_csv(MU / "etiquetas_2025_ampliada3.csv")[["id", "clase_final_v11"]]
filas = []
for f in sorted(AQUI.glob("coherencia_puntos_*_P011.csv")):
    par = "dic" if "2025" in f.stem else "jul"
    d = e.merge(pd.read_csv(f), on="id")
    for v in ["gamma_HH_7", "gamma_HH_15", "gamma_HV_15"]:
        g = d.groupby("clase_final_v11")[v]
        t = pd.DataFrame({"n": g.count(), "mediana": g.median(), "p_sobre_05": g.apply(lambda s: (s > 0.5).mean())})
        t["par"], t["variable"] = par, v
        filas.append(t.reset_index())
r = pd.concat(filas)
r.to_csv(AQUI / "coherencia_por_clase.csv", index=False)
print(r.round(3).to_string(index=False))
