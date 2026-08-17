#!/usr/bin/env python3
"""Snapshot spin configurations below, near, and above T_c.

Renders three saved L x L configurations, illustrating long-range order
(T<T_c), critical fluctuations on all scales (T~T_c), and disorder (T>T_c).
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "spin_configurations.png"
files = [("config_T1.80.txt", r"$T=1.80 < T_c$  (ordered)"),
         ("config_T2.27.txt", r"$T\approx T_c=2.269$  (critical)"),
         ("config_T3.20.txt", r"$T=3.20 > T_c$  (disordered)")]

fig, axes = plt.subplots(1, 3, figsize=(11, 3.9))
for ax, (f, title) in zip(axes, files):
    s = np.loadtxt(f)
    ax.imshow(s, cmap="bone", interpolation="nearest")
    ax.set_title(title, fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("2D Ising spin configurations across the phase transition ($L=128$)", fontsize=13)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
