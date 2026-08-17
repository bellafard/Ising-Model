#!/usr/bin/env python3
"""Binder-cumulant crossing locating the 2D Ising critical temperature.

Reads binder_L*.dat (columns: T L |m| m2 m4 e C chi binder) and plots the
fourth-order Binder cumulant U_4 = 1 - <m^4>/(3<m^2>^2) vs T for each L.  The
curves cross at the exact Onsager T_c, independent of L.
"""

import sys
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from onsager import Tc

OUT = sys.argv[1] if len(sys.argv) > 1 else "binder_crossing.png"

fig, ax = plt.subplots(figsize=(7, 4.8))
cmap = plt.get_cmap("viridis")
files = sorted(glob.glob("binder_L*.dat"), key=lambda f: int(f.split("_L")[1].split(".")[0]))
for k, f in enumerate(files):
    d = np.loadtxt(f)
    d = d[np.argsort(d[:, 0])]
    L = int(d[0, 1])
    ax.plot(d[:, 0], d[:, 8], "o-", ms=4, color=cmap(k / max(len(files) - 1, 1)), label=r"$L=%d$" % L)

ax.axvline(Tc, ls="--", color="#c0392b", lw=1.2)
ax.text(Tc + 0.01, 0.15, r"$T_c=2/\ln(1+\sqrt{2})=%.4f$" % Tc, color="#c0392b", fontsize=9,
        transform=ax.get_xaxis_transform())
ax.set_xlabel(r"temperature $T$")
ax.set_ylabel(r"Binder cumulant  $U_4 = 1 - \langle m^4\rangle/(3\langle m^2\rangle^2)$")
ax.set_title("Finite-size Binder crossing pins the critical temperature")
ax.legend()
ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
