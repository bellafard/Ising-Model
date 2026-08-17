#!/usr/bin/env python3
"""Transfer-matrix free energy of Ising strips converging to the Onsager bulk.

Runs the exact strip transfer matrix for several widths W over a temperature
grid and overlays Onsager's exact bulk free energy per site.

Usage:  python3 plot_transfer_matrix.py path/to/ising_tm out.png
"""

import sys
import subprocess
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BIN = sys.argv[1] if len(sys.argv) > 1 else "../transfer-matrix/ising_tm"
OUT = sys.argv[2] if len(sys.argv) > 2 else "transfer_matrix_free_energy.png"

def onsager_f(T):
    K = 1.0 / T
    def integrand(th):
        k = 1.0 / (np.sinh(2 * K) ** 2)
        return np.log(np.cosh(2 * K) ** 2 + (1.0 / k) * np.sqrt(1 + k * k - 2 * k * np.cos(2 * th)))
    val, _ = quad(integrand, 0, np.pi)
    return -T * (np.log(2) / 2 + val / (2 * np.pi))

Ts = np.linspace(1.6, 3.4, 28)
fig, ax = plt.subplots(figsize=(7, 4.8))
ax.plot(Ts, [onsager_f(T) for T in Ts], "-", color="#c0392b", lw=2.5, label="Onsager bulk (exact)")

cmap = plt.get_cmap("viridis")
for k, W in enumerate([4, 8, 10]):
    f = [float(subprocess.run([BIN, str(W), f"{T:.4f}"], capture_output=True, text=True).stdout.split()[2]) for T in Ts]
    ax.plot(Ts, f, "o--", ms=4, color=cmap(k / 2.5), label=r"transfer matrix, $W=%d$" % W)

ax.set_xlabel(r"temperature $T$")
ax.set_ylabel(r"free energy per site  $f(T)$")
ax.set_title("Exact strip transfer matrix converges to the Onsager free energy")
ax.legend()
ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
