/*
 * ============================================================================
 *  2D Ising model  --  exact transfer matrix (strip geometry)
 * ============================================================================
 *
 *  The partition function of an Ising strip of width W (periodic around the
 *  strip) is Z = Tr V^Ly, where V is the 2^W x 2^W row-to-row transfer matrix
 *
 *      V_{a,b} = exp[ K ( sum_i a_i a_{i+1}  +  sum_i a_i b_i ) ] ,   K = J/T,
 *
 *  with a, b the spin rows.  In the long-strip limit the free energy per site is
 *
 *      f(T) = -(T / W) ln lambda_max(V) ,
 *
 *  set by the largest eigenvalue, obtained here by power iteration (the matrix
 *  is applied on the fly, never stored).  As the width W grows, f(T) converges
 *  to Onsager's exact bulk free energy -- a controlled, disorder-free complement
 *  to the Monte Carlo results.
 *
 *  Author: Arash Bellafard.
 *  Build:  g++ -O2 ising_transfer_matrix.cpp -o ising_tm
 *  Run:    ./ising_tm W T          ->  prints  "T  W  f(T)"
 * ============================================================================
 */

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

int W, dim;
double K;

inline int bit(int state, int i) { return (state >> i) & 1; }        // 0/1
inline int spn(int state, int i) { return 2 * bit(state, i) - 1; }   // -1/+1

// intra-row energy of a spin row (periodic around the strip width)
double row_bond(int a)
{
    int e = 0;
    for (int i = 0; i < W; i++) e += spn(a, i) * spn(a, (i + 1) % W);
    return e;
}

// Apply V to vector x -> y.  V_{a,b} = exp(K*row_bond(a)) * exp(K * a.b).
// The inter-row alignment a.b = W - 2*hamming(a,b), so exp(K a.b) depends only
// on the popcount of (a XOR b) -- precompute it as a length-(W+1) table.
std::vector<double> wa, inter_tab;

void precompute()
{
    wa.assign(dim, 0.0);
    for (int a = 0; a < dim; a++) wa[a] = std::exp(K * row_bond(a));
    inter_tab.assign(W + 1, 0.0);
    for (int h = 0; h <= W; h++) inter_tab[h] = std::exp(K * (W - 2 * h));
}

void apply_transfer(const std::vector<double> &x, std::vector<double> &y)
{
    for (int a = 0; a < dim; a++)
    {
        double acc = 0.0;
        for (int b = 0; b < dim; b++)
            acc += inter_tab[__builtin_popcount(a ^ b)] * x[b];
        y[a] = wa[a] * acc;
    }
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: %s W T\n", argv[0]); return 1; }
    W = atoi(argv[1]);
    double T = atof(argv[2]);
    K = 1.0 / T;
    dim = 1 << W;

    precompute();
    std::vector<double> x(dim, 1.0 / std::sqrt((double)dim)), y(dim);
    double lambda = 1.0;
    for (int it = 0; it < 500; it++)
    {
        apply_transfer(x, y);
        double norm = 0.0;
        for (int a = 0; a < dim; a++) norm += y[a] * y[a];
        norm = std::sqrt(norm);
        double newlam = norm;
        for (int a = 0; a < dim; a++) x[a] = y[a] / norm;
        if (std::fabs(newlam - lambda) < 1e-12 * newlam) { lambda = newlam; break; }
        lambda = newlam;
    }

    double f = -(T / W) * std::log(lambda);
    printf("%g\t%d\t%.8f\n", T, W, f);
    return 0;
}
