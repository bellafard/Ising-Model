# The 2D Ising Model — Computational Physics

The two-dimensional Ising model is the canonical model of a continuous phase
transition and one of the few interacting many-body systems solved exactly. This
repository studies it **three complementary ways** — **Monte Carlo simulation**,
the **exact transfer matrix**, and the **exact Onsager solution** — and computes
the full suite of thermodynamic observables and correlation functions, checking
the simulations against exact results at every step.

Author: **Arash Bellafard**.

---

## The model

Spins $s_i = \pm 1$ on a square lattice with nearest-neighbour ferromagnetic
coupling (with $J = 1$),

$$
H = -J \sum_{\langle i,j\rangle} s_i s_j .
$$

Onsager (1944) showed it orders below the exact critical temperature

$$
T_c = \frac{2J}{\ln(1+\sqrt{2})} = 2.269185\ldots
$$

with continuous-transition critical exponents $\beta=1/8$, $\gamma=7/4$,
$\nu=1$, and a logarithmically divergent specific heat ($\alpha=0$).

## 1 — Monte Carlo: observables vs the exact solution

Using local **Metropolis** updates and **Wolff single-cluster** updates (which
beat critical slowing down near $T_c$), we measure the magnetization, magnetic
susceptibility $\chi = \frac{N}{T}\big(\langle m^2\rangle - \langle|m|\rangle^2\big)$,
specific heat $C = \frac{N}{T^2}\big(\langle e^2\rangle - \langle e\rangle^2\big)$,
and internal energy. Every quantity tracks Onsager's exact curves:

![Observables vs temperature](figures/observables_vs_temperature.png)

The spontaneous magnetization follows the exact result
$m(T) = \left[ 1 - \sinh^{-4}(2J/T) \right]^{1/8}$ below $T_c$, and the specific
heat reproduces the logarithmic divergence at $T_c$.

## 2 — Locating $T_c$: the Binder cumulant

The fourth-order Binder cumulant
$U_4 = 1 - \langle m^4\rangle / (3\langle m^2\rangle^2)$
is size-independent at criticality, so curves for different $L$ cross exactly at
$T_c$ — a parameter-free way to pin the transition:

![Binder crossing](figures/binder_crossing.png)

## 3 — Configurations across the transition

Snapshots make the transition tangible: long-range order below $T_c$, scale-free
critical fluctuations at $T_c$, and thermal disorder above it.

![Spin configurations](figures/spin_configurations.png)

## 4 — Correlations and the structure factor

The connected correlation function $G(r) - \langle m\rangle^2$ decays
exponentially away from $T_c$ (finite correlation length $\xi$) and slowly at
$T_c$ ($\xi\to\infty$); its Fourier transform, the structure factor
$S(k) = \sum_r G(r)\cos(kr)$, grows at small $k$ as criticality is approached,
mirroring the diverging susceptibility:

![Correlations and structure factor](figures/correlation_structure_factor.png)

## 5 — Exact transfer matrix

For a strip of width $W$ the partition function is $Z = \mathrm{Tr} V^{L_y}$ with
the $2^W\times 2^W$ transfer matrix (with $K = J/T$)

$$
V_{a,b} = \exp\Big[K\big(\sum_i a_i a_{i+1} + \sum_i a_i b_i\big)\Big] .
$$

and the free energy per site is $f(T) = -\frac{T}{W}\ln\lambda_{\max}(V)$,
obtained by power iteration. As $W$ grows, $f(T)$ converges to Onsager's exact
bulk free energy:

![Transfer-matrix free energy](figures/transfer_matrix_free_energy.png)

## Repository layout

```
.
├── monte-carlo/
│   ├── ising2d_mc.cpp          Metropolis + Wolff MC (C++), full observable suite
│   └── matlab/                 vectorized checkerboard Metropolis (MATLAB)
├── transfer-matrix/
│   └── ising_transfer_matrix.cpp   exact strip transfer matrix (power iteration)
├── analysis/
│   ├── onsager.py              exact Onsager m(T), u(T), c(T)
│   ├── plot_observables.py     MC vs Onsager (4 panels)
│   ├── plot_binder.py          Binder crossing -> T_c
│   ├── plot_configs.py         configuration snapshots
│   ├── plot_correlation.py     G(r) and S(k)
│   └── plot_transfer_matrix.py free-energy convergence
├── demo/run_ising.sh           generates all datasets
├── figures/
└── Makefile
```

## Build & run

Requires a C++ compiler and Python 3 (`numpy`, `scipy`, `matplotlib`); the MATLAB
scripts run under MATLAB or Octave.

```bash
make                 # build ./bin/ising2d_mc and ./bin/ising_tm
make figures         # run all sweeps + regenerate every figure

# direct use:
./bin/ising2d_mc 32 2.269 6000 1500 wolff 1        # L, T, sweeps, equil, algo, seed
./bin/ising_tm   10 2.269                            # strip width W, T -> f(T)
```

## References

- L. Onsager, *Crystal statistics. I. A two-dimensional model with an
  order-disorder transition*, Phys. Rev. **65**, 117 (1944).
- U. Wolff, *Collective Monte Carlo updating for spin systems*,
  Phys. Rev. Lett. **62**, 361 (1989).
- K. Binder, *Finite size scaling analysis of Ising model block distribution
  functions*, Z. Phys. B **43**, 119 (1981).
- M. E. J. Newman and G. T. Barkema, *Monte Carlo Methods in Statistical
  Physics*, Oxford University Press (1999).

## License

Released under the MIT License — see [LICENSE](LICENSE).
