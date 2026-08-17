/*
 * ============================================================================
 *  2D Ising model  --  Monte Carlo (Metropolis + Wolff cluster)
 * ============================================================================
 *
 *  Square-lattice ferromagnetic Ising model,
 *
 *      H = -J sum_<ij> s_i s_j ,   s_i = +/-1 ,   J = 1 , periodic BC.
 *
 *  The model orders below the exact Onsager temperature
 *  T_c = 2 / ln(1+sqrt2) = 2.269185...  This program measures the standard
 *  thermodynamic observables and, optionally, a spin configuration and the
 *  spin-spin correlation function, using either local Metropolis updates or
 *  Wolff single-cluster updates (which beat critical slowing down near T_c).
 *
 *  Author: Arash Bellafard.
 *  Build:  g++ -O2 ising2d_mc.cpp -o ising2d_mc
 *  Run:    ./ising2d_mc L T nsweeps nequil algo seed [--config f] [--corr f]
 *          algo = metro | wolff
 *  Output (stdout, one line): T L <|m|> <m^2> <m^4> <e> C chi binder
 * ============================================================================
 */

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <random>

int L, N;
std::vector<signed char> s;
std::mt19937_64 rng;
std::uniform_real_distribution<double> uni(0.0, 1.0);

inline int idx(int x, int y) { return x * L + y; }
inline int pbc(int a) { return (a + L) % L; }

double energy_per_spin()   // H/N with J=1
{
    long e = 0;
    for (int x = 0; x < L; x++)
        for (int y = 0; y < L; y++)
            e -= s[idx(x, y)] * (s[idx(pbc(x + 1), y)] + s[idx(x, pbc(y + 1))]);
    return (double)e / N;
}

double magnetization_per_spin()
{
    long m = 0;
    for (int i = 0; i < N; i++) m += s[i];
    return (double)m / N;
}

// ---- local Metropolis sweep (N attempted flips) ----
void metropolis_sweep(double T)
{
    // dE = 2 s_i * sum_neighbors takes values in {-8,-4,0,4,8}; precompute weights
    double w[17];
    for (int dE = -8; dE <= 8; dE += 4) w[dE + 8] = std::exp(-dE / T);
    for (int n = 0; n < N; n++)
    {
        int x = (int)(uni(rng) * L), y = (int)(uni(rng) * L);
        int i = idx(x, y);
        int nbr = s[idx(pbc(x + 1), y)] + s[idx(pbc(x - 1), y)]
                + s[idx(x, pbc(y + 1))] + s[idx(x, pbc(y - 1))];
        int dE = 2 * s[i] * nbr;
        if (dE <= 0 || uni(rng) < w[dE + 8]) s[i] = -s[i];
    }
}

// ---- Wolff single-cluster update ----
void wolff_update(double T)
{
    double padd = 1.0 - std::exp(-2.0 / T);
    int x0 = (int)(uni(rng) * L), y0 = (int)(uni(rng) * L);
    int seed = idx(x0, y0);
    signed char s0 = s[seed];
    std::vector<int> stack; stack.push_back(seed);
    s[seed] = -s0;
    while (!stack.empty())
    {
        int cur = stack.back(); stack.pop_back();
        int x = cur / L, y = cur % L;
        int nb[4] = { idx(pbc(x + 1), y), idx(pbc(x - 1), y),
                      idx(x, pbc(y + 1)), idx(x, pbc(y - 1)) };
        for (int k = 0; k < 4; k++)
            if (s[nb[k]] == s0 && uni(rng) < padd) { s[nb[k]] = -s0; stack.push_back(nb[k]); }
    }
}

// spin-spin correlation G(r) = <s_i s_{i+r}> averaged over rows and columns
void accumulate_corr(std::vector<double> &g)
{
    for (int r = 0; r < L; r++)
    {
        long acc = 0;
        for (int x = 0; x < L; x++)
            for (int y = 0; y < L; y++)
                acc += s[idx(x, y)] * s[idx(pbc(x + r), y)] + s[idx(x, y)] * s[idx(x, pbc(y + r))];
        g[r] += (double)acc / (2.0 * N);
    }
}

int main(int argc, char **argv)
{
    if (argc < 7) { fprintf(stderr, "usage: L T nsweeps nequil algo seed [--config f] [--corr f]\n"); return 1; }
    L = atoi(argv[1]);
    double T = atof(argv[2]);
    long nsweeps = atol(argv[3]);
    long nequil  = atol(argv[4]);
    bool wolff = (strcmp(argv[5], "wolff") == 0);
    rng.seed(strtoul(argv[6], nullptr, 10));
    const char *config_file = nullptr, *corr_file = nullptr;
    for (int a = 7; a < argc; a++) {
        if (!strcmp(argv[a], "--config") && a + 1 < argc) config_file = argv[++a];
        if (!strcmp(argv[a], "--corr")   && a + 1 < argc) corr_file   = argv[++a];
    }

    N = L * L;
    s.assign(N, 1);
    for (int i = 0; i < N; i++) s[i] = (uni(rng) < 0.5) ? 1 : -1;

    auto sweep = [&](double TT) { if (wolff) wolff_update(TT); else metropolis_sweep(TT); };

    for (long i = 0; i < nequil; i++) sweep(T);

    double am = 0, m2 = 0, m4 = 0, e = 0, e2 = 0;
    std::vector<double> g(L, 0.0);
    long ncorr = 0;
    for (long i = 0; i < nsweeps; i++)
    {
        sweep(T);
        double m = magnetization_per_spin();
        double ee = energy_per_spin();
        double amag = std::fabs(m);
        am += amag; m2 += m * m; m4 += m * m * m * m; e += ee; e2 += ee * ee;
        if (corr_file && (i % 5 == 0)) { accumulate_corr(g); ncorr++; }
    }
    am /= nsweeps; m2 /= nsweeps; m4 /= nsweeps; e /= nsweeps; e2 /= nsweeps;

    double chi = N * (m2 - am * am) / T;
    double C   = N * (e2 - e * e) / (T * T);
    double binder = 1.0 - m4 / (3.0 * m2 * m2);

    printf("%g\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n",
           T, L, am, m2, m4, e, C, chi, binder);

    if (config_file) {
        FILE *f = fopen(config_file, "w");
        for (int x = 0; x < L; x++) { for (int y = 0; y < L; y++) fprintf(f, "%d ", s[idx(x, y)]); fprintf(f, "\n"); }
        fclose(f);
    }
    if (corr_file) {
        FILE *f = fopen(corr_file, "w");
        fprintf(f, "# r  G(r)   (T=%g L=%d)\n", T, L);
        for (int r = 0; r < L; r++) fprintf(f, "%d\t%.6f\n", r, g[r] / ncorr);
        fclose(f);
    }
    return 0;
}
