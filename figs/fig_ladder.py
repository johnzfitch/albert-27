#!/usr/bin/env python3
"""fig_ladder.py -- the conformal weight of the affine 26.

Delta_26(k) = C_2(26) / (2(k + 9)) = 6/(k + 9), with C_2(26) = 12 in the
normalisation in which long roots have squared length 2 (verified in reps.py).
At k = 6r - 9 the weight is exactly 1/r; the three levels r = 1, 2, 3 are the
three chiral carriers discussed in the text.

Run from the paper directory:  python3 figs/fig_ladder.py
"""
import sys, os
sys.path.insert(0, os.environ.get("ES_PY", "../kit/etch-and-sketch/python"))
import numpy as np
from es_figure import es_style, es_save, ES_PALETTE

es_style(backend="pgf")
import matplotlib.pyplot as plt

BLUE, AMBER, FOREST, WINE, GREY, INK = ES_PALETTE

fig, ax = plt.subplots(figsize=(5.9, 3.5))

k = np.linspace(-8.2, 15, 800)
ax.plot(k, 6.0 / (k + 9.0), color=BLUE, lw=1.4, zorder=3)
ax.axvline(-9, color=GREY, lw=0.5, ls=(0, (1, 3)))

marks = [
    (-3, 1.0, 1, WINE,
     r"$\mathbf{26}$ is a weight-one current:" "\n" r"$\mathfrak{e}_6=\mathfrak{f}_4\oplus\mathbf{26}$;" "\n" r"symmetric pair survives, cubic null", (10, 34)),
    (3, 0.5, 2, FOREST,
     r"$\mathbf{26}$ is fermionic;" "\n" r"bilinears are currents", (-2, 30)),
    (9, 1.0 / 3, 3, AMBER,
     r"unique cubic intertwiner;" "\n" r"twist $e^{2\pi i/3}$, no local extension", (-8, 17)),
]
for kk, dd, r, col, lab, off in marks:
    ax.plot([kk], [dd], marker="o", ms=5.2, color=col, mec="white", mew=0.8, zorder=6)
    ax.plot([kk, kk], [0, dd], color=col, lw=0.55, ls=(0, (2, 2)), zorder=2)
    ax.plot([-8.2, kk], [dd, dd], color=col, lw=0.55, ls=(0, (2, 2)), zorder=2)
    ax.annotate(lab, xy=(kk, dd), xytext=off, textcoords="offset points",
                fontsize=7.6, color=INK, linespacing=1.35)

ax.set_xlim(-8.2, 15)
ax.set_ylim(0, 3.4)
ax.set_xlabel(r"level $k$")
ax.set_ylabel(r"$\Delta_{\mathbf{26}}(k)$")
ax.set_xticks([-6, -3, 0, 3, 6, 9, 12, 15])
ax.set_yticks([0, 1.0 / 3, 0.5, 1, 2, 3])
ax.set_yticklabels([r"$0$", r"$1/3$", r"$1/2$", r"$1$", r"$2$", r"$3$"])

es_save(fig, "figs/ladder.pdf")
print("wrote figs/ladder.pdf")
