#!/usr/bin/env python3
"""Monte Carlo observables vs temperature, overlaid on the exact Onsager solution.

Reads observables.dat (columns: T L |m| m2 m4 e C chi binder) and produces a
four-panel figure: magnetization, susceptibility, specific heat, and internal
energy, with the exact Onsager curves and T_c marked.
"""

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from onsager import Tc, magnetization, internal_energy, specific_heat

DATA = sys.argv[1] if len(sys.argv) > 1 else "observables.dat"
OUT = sys.argv[2] if len(sys.argv) > 2 else "observables_vs_temperature.png"

d = np.loadtxt(DATA)
T, L = d[:, 0], int(d[0, 1])
am, C, chi, e = d[:, 2], d[:, 6], d[:, 7], d[:, 5]
Tex = np.linspace(T.min(), T.max(), 400)

fig, ax = plt.subplots(2, 2, figsize=(10, 7))
blue, red = "#2b6cb0", "#c0392b"

ax[0, 0].plot(Tex, magnetization(Tex), "-", color=red, lw=2, label="Onsager (exact)")
ax[0, 0].plot(T, am, "o", ms=4, color=blue, label="MC, $L=%d$" % L)
ax[0, 0].set_ylabel(r"$\langle|m|\rangle$"); ax[0, 0].set_title("Magnetization")

ax[0, 1].plot(T, chi, "o-", ms=4, color=blue)
ax[0, 1].set_ylabel(r"$\chi$"); ax[0, 1].set_title("Susceptibility")

ax[1, 0].plot(Tex, specific_heat(Tex), "-", color=red, lw=2, label="Onsager (exact)")
ax[1, 0].plot(T, C, "o", ms=4, color=blue, label="MC, $L=%d$" % L)
ax[1, 0].set_ylabel(r"$C$"); ax[1, 0].set_title("Specific heat")

ax[1, 1].plot(Tex, internal_energy(Tex), "-", color=red, lw=2, label="Onsager (exact)")
ax[1, 1].plot(T, e, "o", ms=4, color=blue, label="MC, $L=%d$" % L)
ax[1, 1].set_ylabel(r"$\langle e\rangle$"); ax[1, 1].set_title("Internal energy")

for a in ax.flat:
    a.axvline(Tc, ls="--", color="gray", lw=1)
    a.set_xlabel(r"temperature $T$")
    a.grid(True, alpha=0.3)
    if a.get_legend_handles_labels()[0]:
        a.legend(fontsize=8)
ax[0, 0].text(Tc + 0.03, 0.5, r"$T_c=\frac{2}{\ln(1+\sqrt{2})}$", color="gray", fontsize=9)
fig.suptitle("2D Ising model: Monte Carlo vs exact Onsager solution", fontsize=13)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
