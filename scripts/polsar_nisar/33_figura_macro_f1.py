"""Figura de la comparación de entradas en cinco clases (P5b y P5c), variante principal (píxel, v1.3).

Lee solo resultados ya calculados: p5c_resultados.csv (macro-F1), p5c_f1_clases.csv (F1 por clase) y
p5c_contrastes.csv (diferencias y p de Holm). No recalcula nada ni añade intervalos: el análisis
preregistrado usó permutación pareada por bloques y no guardó predicciones fuera de pliegue.
Estilo artículo: sin título dentro de la figura.
Salida: ../fig_polsar_6_macro_f1.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

AQUI = Path(__file__).resolve().parent
OUT = AQUI.parent / "fig_polsar_6_macro_f1.png"

R = pd.read_csv(AQUI / "p5c_resultados.csv").set_index("variante").loc["principal"]
F = pd.read_csv(AQUI / "p5c_f1_clases.csv").query("variante == 'principal'").set_index("brazo")
C = pd.read_csv(AQUI / "p5c_contrastes.csv").query("variante == 'principal'").set_index("contraste")
print("leído:", AQUI / "p5c_resultados.csv", dict(R))

brazos = [  # (columna en p5c_resultados, fila en p5c_f1_clases, etiqueta, color)
    ("macro_f1_nisar_1fecha", "nisar_1fecha", "NISAR, 1 fecha (16 dic 2025)", "#9bb7d4"),
    ("macro_f1_nisar_serie", "nisar_serie", "NISAR, serie de 14 fechas", "#2f6fa8"),
    ("macro_f1_s1", "s1", "Sentinel-1", "#d98c3a"),
    ("macro_f1_union", "union", "Sentinel-2 + AlphaEarth", "#3f8f5b"),
    ("macro_f1_union_nisar_serie", "union_nisar_serie", "Sentinel-2 + AlphaEarth + serie NISAR", "#7aa985"),
]
clases = [("agua", "Agua"), ("manglar_intacto", "Manglar intacto"), ("abierto", "Clase abierta"),
          ("vegetacion_flotante", "Vegetación flotante"), ("otro", "Otras coberturas")]

plt.rcParams["font.family"] = "DejaVu Sans"
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 5.0), dpi=200, gridspec_kw={"width_ratios": [1.1, 1]})

y = np.arange(len(brazos))[::-1]
vals = [R[c] for c, *_ in brazos]
a1.barh(y, vals, color=[b[3] for b in brazos], height=0.62)
for yi, v in zip(y, vals):
    a1.text(v + 0.008, yi, f"{v:.3f}".replace(".", ","), va="center", fontsize=11)
a1.set_yticks(y, [b[2] for b in brazos], fontsize=11)
a1.set_xlim(0, 0.8)
a1.set_xlabel("Macro-F1 fuera de pliegue\n(880 puntos, bloques espaciales de 12 km)", fontsize=11)
a1.grid(axis="x", color="#ddd", lw=0.6); a1.set_axisbelow(True)
for s in ["top", "right"]:
    a1.spines[s].set_visible(False)
a1.text(-0.02, 1.04, "(a)", transform=a1.transAxes, fontsize=12, fontweight="bold")

def nota(c, txt):
    r = C.loc[c]
    d = f"{r['dif']:+.3f}".replace("-", "−").replace(".", ",")
    return f"{txt}: {d} (p de Holm = {r['p_holm']:.3f})".replace("0.", "0,")

a1.text(-0.45, -0.32, "\n".join([nota("a", "Serie NISAR − Sentinel-1"),
                                 nota("d", "Serie NISAR − NISAR 1 fecha"),
                                 nota("b", "Unión + serie NISAR − unión")]),
        transform=a1.transAxes, fontsize=10.5, va="top", color="#333")

M = np.array([[F.loc[b[1], c] for c, _ in clases] for b in brazos])
im = a2.imshow(M, cmap="YlGnBu", vmin=0, vmax=1, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        a2.text(j, i, f"{M[i, j]:.2f}".replace(".", ","), ha="center", va="center", fontsize=10.5,
                color="white" if M[i, j] > 0.6 else "black")
a2.set_xticks(range(len(clases)), [c[1] for c in clases], rotation=30, ha="right", fontsize=10.5)
a2.set_yticks([])  # mismas filas que (a); letra agrandada 2026-12-05
cb = fig.colorbar(im, ax=a2, fraction=0.04, pad=0.02)
cb.set_label("F1 por clase", fontsize=10.5); cb.ax.tick_params(labelsize=10)
a2.text(-0.02, 1.04, "(b)", transform=a2.transAxes, fontsize=12, fontweight="bold")

fig.subplots_adjust(left=0.33, right=0.92, bottom=0.34, top=0.92, wspace=0.32)
from matplotlib.ticker import FuncFormatter
for eje in (a1.xaxis, cb.ax.yaxis):
    eje.set_major_formatter(FuncFormatter(lambda v, p: ("%g" % v).replace(".", ",")))
fig.savefig(OUT, dpi=200, facecolor="white")
print("escrito:", OUT)
