#!/usr/bin/env python3
"""fig_fold.py -- the Sugawara fold.

c_g(k) = D k / (k + h) for g = f4 (D=52, h=9) and g = e6 (D=78, h=12), with the
four levels that matter marked.  The involution sigma_h(k) = -hk/(2k+h) sends
c to -c and is an involution; sigma_9(9) = sigma_12(6) = -3, so both positive
c = 26 levels fold onto the common negative level -3.

Run from the paper directory:  python3 figs/fig_fold.py
"""
import sys, os
sys.path.insert(0, os.environ.get("ES_PY", "../kit/etch-and-sketch/python"))
import numpy as np
from es_figure import es_style, es_save, ES_PALETTE

es_style(backend="pgf")
import matplotlib.pyplot as plt

BLUE, AMBER, FOREST, WINE, GREY, INK = ES_PALETTE


def c(k, D, h):
    return D * k / (k + h)


fig, ax = plt.subplots(figsize=(5.9, 3.7))

# --- the two hyperbolas, each split at its pole -----------------------------
curves = [
    ("f4", 52, 9, BLUE, r"$\mathfrak{f}_4$"),
    ("e6", 78, 12, AMBER, r"$\mathfrak{e}_6$"),
]
for _, D, h, col, lab in curves:
    left = np.linspace(-16, -h - 0.45, 500)
    right = np.linspace(-h + 0.45, 14, 500)
    ax.plot(left, c(left, D, h), color=col, lw=1.4)
    ax.plot(right, c(right, D, h), color=col, lw=1.4, label=lab)
    ax.axvline(-h, color=col, lw=0.5, ls=(0, (1, 3)), alpha=0.75)

# --- the c = +-26 lines -----------------------------------------------------
for y in (26, -26):
    ax.axhline(y, color=GREY, lw=0.5, ls=(0, (4, 3)), zorder=1)
ax.axhline(0, color=GREY, lw=0.5, zorder=1)

# --- the four marked levels -------------------------------------------------
pts = [
    (9, 26, BLUE, r"$(\mathfrak{f}_4,9)$", (4, -15)),
    (6, 26, AMBER, r"$(\mathfrak{e}_6,6)$: $\widehat W_d\neq0$", (-74, 10)),
    (-3, -26, INK, r"$(\mathfrak{f}_4,-3)\subset(\mathfrak{e}_6,-3)$" "\n"
     r"symmetric pair survives; $\widehat W_d\mapsto 0$", (7, -22)),
]
for k, y, col, lab, off in pts:
    ax.plot([k], [y], marker="o", ms=5.0, color=col, mec="white", mew=0.8, zorder=5)
    ax.annotate(lab, xy=(k, y), xytext=off, textcoords="offset points",
                fontsize=8, color=INK)

# the fold arrows: (f4,9) -> (f4,-3) and (e6,6) -> (e6,-3)
for k0, col in ((9, BLUE), (6, AMBER)):
    ax.annotate("", xy=(-3, -25.0), xytext=(k0, 25.0),
                arrowprops=dict(arrowstyle="-|>", color=col, lw=0.8,
                                connectionstyle="arc3,rad=0.22",
                                shrinkA=5, shrinkB=5, alpha=0.85))
ax.annotate(r"$\sigma_h$", xy=(-0.6, 3.0), fontsize=9.5, color=GREY)
ax.annotate(r"$c=26$", xy=(-15.5, 28.5), fontsize=8, color=GREY, ha="left")
ax.annotate(r"$c=-26$", xy=(13.6, -33.5), fontsize=8, color=GREY, ha="right")

ax.set_xlim(-16, 14)
ax.set_ylim(-72, 72)
ax.set_xlabel(r"level $k$")
ax.set_ylabel(r"Sugawara central charge $c_{\mathfrak{g}}(k)$")
ax.set_xticks([-12, -9, -3, 0, 6, 9, 12])
ax.set_yticks([-52, -26, 0, 26, 52])
ax.legend(loc="lower right", handlelength=1.6)

es_save(fig, "figs/fold.pdf")
print("wrote figs/fold.pdf")
