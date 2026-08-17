#!/usr/bin/env python3
"""Spin-spin correlation function and structure factor of the 2D Ising model.

Reads corr_T*.dat (columns: r  G(r)) at several temperatures and shows, left,
the connected correlation G(r) - <m>^2 on a log scale (exponential decay away
from T_c, slow decay at T_c), and right, the static structure factor
S(k) = sum_r G(r) cos(k r), whose k->0 growth signals the diverging
susceptibility near criticality.
"""

import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "correlation_structure_factor.png"

fig, (axL, axR) = plt.subplots(1, 2, figsize=(11, 4.4))
cmap = plt.get_cmap("plasma")
files = sorted(glob.glob("corr_T*.dat"))
for k, f in enumerate(files):
    d = np.loadtxt(f)
    r, G = d[:, 0].astype(int), d[:, 1]
    L = len(r)
    half = L // 2
    m2 = G[half]                     # plateau ~ <m>^2 at large r
    Gc = np.clip(G[:half] - m2, 1e-4, None)
    T = f.split("_T")[1].split(".dat")[0]
    col = cmap(k / max(len(files) - 1, 1))
    axL.semilogy(r[:half], Gc, "o-", ms=3, color=col, label=r"$T=%s$" % T)

    k_vals = 2 * np.pi * np.arange(1, half) / L
    Sk = np.array([np.sum(G * np.cos(kk * r)) for kk in k_vals])
    axR.plot(k_vals, Sk, "o-", ms=3, color=col, label=r"$T=%s$" % T)

axL.set_xlabel(r"separation $r$"); axL.set_ylabel(r"$G(r)-\langle m\rangle^2$")
axL.set_title("Connected correlation function"); axL.legend(); axL.grid(True, alpha=0.3)
axR.set_xlabel(r"wavevector $k$"); axR.set_ylabel(r"structure factor $S(k)$")
axR.set_title("Structure factor"); axR.legend(); axR.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
