#!/usr/bin/env python3
"""fig_cartan.py -- the Cartan-Albert cubic as the orbit coordinate.

Phi = 3 sqrt6 N restricted to the unit sphere S(V) = S^25 takes every value in
[-1,1]; on the trace-free diagonal circle of a fixed Jordan frame it is exactly
cos 3theta.  The two singular levels Phi = +-1 are the two centred Cayley
planes F4/Spin(9); every regular level is a copy of F4/Spin(8).

Run from the paper directory:  python3 figs/fig_cartan.py
"""
import sys, os
sys.path.insert(0, os.environ.get("ES_PY", "../kit/etch-and-sketch/python"))
import numpy as np
from es_figure import es_style, es_save, ES_PALETTE

es_style(backend="pgf")
import matplotlib.pyplot as plt

BLUE, AMBER, FOREST, WINE, GREY, INK = ES_PALETTE

fig, ax = plt.subplots(figsize=(5.9, 3.35))

t = np.linspace(0, 2 * np.pi, 900)
ax.plot(t, np.cos(3 * t), color=BLUE, lw=1.5, zorder=4)

# the two singular levels
for y, col in ((1.0, AMBER), (-1.0, FOREST)):
    ax.axhline(y, color=col, lw=0.7, ls=(0, (4, 3)), zorder=2)

# focal points: Phi = +1 at theta = 0, 2pi/3, 4pi/3 ; Phi = -1 at pi/3, pi, 5pi/3
for k in range(3):
    ax.plot([2 * np.pi * k / 3], [1.0], marker="o", ms=5.4, color=AMBER,
            mec="white", mew=0.8, zorder=6)
    ax.plot([np.pi / 3 + 2 * np.pi * k / 3], [-1.0], marker="o", ms=5.4,
            color=FOREST, mec="white", mew=0.8, zorder=6)

# a regular leaf
ax.axhline(0.42, color=GREY, lw=0.55, ls=(0, (1, 3)), zorder=2)
for r in np.arccos(0.42) / 3 + np.array([0, 2 * np.pi / 3, 4 * np.pi / 3]):
    ax.plot([r], [0.42], marker="o", ms=3.6, color=GREY, mec="white",
            mew=0.6, zorder=6)

ax.annotate(r"$\Phi=+1$:\ \ $+\mathbb{O}P^2=F_4/\mathrm{Spin}(9)$, $\dim 16$",
            xy=(0.20, 1.0), xytext=(4, 7), textcoords="offset points",
            fontsize=7.8, color=INK)
ax.annotate(r"$\Phi=-1$:\ \ $-\mathbb{O}P^2$",
            xy=(np.pi, -1.0), xytext=(6, -17), textcoords="offset points",
            fontsize=7.8, color=INK)
ax.annotate(r"regular leaf $F_4/\mathrm{Spin}(8)$, $\dim 24$",
            xy=(np.arccos(0.42) / 3, 0.42), xytext=(10, 8),
            textcoords="offset points", fontsize=7.8, color=INK, zorder=8,
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))

# the S_3 window
ax.annotate("", xy=(2 * np.pi / 3, -1.62), xytext=(0, -1.62),
            arrowprops=dict(arrowstyle="<|-|>", color=WINE, lw=0.8,
                            shrinkA=1, shrinkB=1))
ax.annotate(r"one $W(A_2)\cong S_3$ window", xy=(np.pi / 3, -1.62),
            xytext=(0, -13), textcoords="offset points", fontsize=7.6,
            color=WINE, ha="center")

ax.set_xlim(-0.12, 2 * np.pi + 0.12)
ax.set_ylim(-1.95, 1.5)
ax.set_xlabel(r"$\theta$ on the trace-free diagonal circle of a Jordan frame")
ax.set_ylabel(r"$\Phi=3\sqrt6\,N$")
ax.set_xticks([0, np.pi / 3, 2 * np.pi / 3, np.pi,
               4 * np.pi / 3, 5 * np.pi / 3, 2 * np.pi])
ax.set_xticklabels([r"$0$", r"$\pi/3$", r"$2\pi/3$", r"$\pi$",
                    r"$4\pi/3$", r"$5\pi/3$", r"$2\pi$"])
ax.set_yticks([-1, 0, 1])

es_save(fig, "figs/cartan.pdf")
print("wrote figs/cartan.pdf")
