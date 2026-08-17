#!/usr/bin/env python3
"""Exact Onsager solution of the 2D square-lattice Ising model (J = 1, k_B = 1).

Provides the exact critical temperature and the exact temperature dependence of
the spontaneous magnetization, internal energy, and specific heat, for
overlaying on the Monte Carlo data.
"""

import numpy as np
from scipy.special import ellipk, ellipe   # note: scipy uses parameter m = k^2

Tc = 2.0 / np.log(1.0 + np.sqrt(2.0))       # 2.269185...


def magnetization(T):
    """Spontaneous magnetization m(T) (Yang 1952); zero above T_c."""
    T = np.atleast_1d(T).astype(float)
    m = np.zeros_like(T)
    below = T < Tc
    m[below] = (1.0 - np.sinh(2.0 / T[below]) ** (-4)) ** (1.0 / 8.0)
    return m


def internal_energy(T):
    """Exact internal energy per spin u(T)."""
    T = np.atleast_1d(T).astype(float)
    K = 1.0 / T
    k = 2.0 * np.sinh(2 * K) / np.cosh(2 * K) ** 2
    K1 = ellipk(k ** 2)
    return -1.0 / np.tanh(2 * K) * (1.0 + (2.0 / np.pi) * (2.0 * np.tanh(2 * K) ** 2 - 1.0) * K1)


def specific_heat(T):
    """Exact specific heat per spin c(T) (logarithmically divergent at T_c)."""
    T = np.atleast_1d(T).astype(float)
    K = 1.0 / T
    k = 2.0 * np.sinh(2 * K) / np.cosh(2 * K) ** 2
    kp = 2.0 * np.tanh(2 * K) ** 2 - 1.0
    K1 = ellipk(k ** 2)
    E1 = ellipe(k ** 2)
    return (2.0 / np.pi) * (K / np.tanh(2 * K)) ** 2 * (
        2.0 * K1 - 2.0 * E1 - (1.0 - kp) * (np.pi / 2.0 + kp * K1))


if __name__ == "__main__":
    print("T_c =", Tc)
    for T in [1.5, 2.0, Tc, 2.5, 3.0]:
        print("T=%.4f  m=%.4f  u=%.4f  c=%.4f"
              % (T, magnetization(T)[0], internal_energy(T)[0], specific_heat(T)[0]))
