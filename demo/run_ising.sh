#!/bin/bash
# ---------------------------------------------------------------------------
# Generate all Monte Carlo datasets for the 2D Ising figures.
# ---------------------------------------------------------------------------
set -e
BIN=../bin/ising2d_mc
SEED=20160101

# 1) Observables vs temperature (single size, fine T grid) -- Wolff
rm -f observables.dat
for T in $(seq 1.50 0.05 3.50); do
    "$BIN" 32 "$T" 6000 1500 wolff $((SEED++)) >> observables.dat
done
echo "observables.dat done"

# 2) Binder cumulant vs T for several sizes -> crossing at T_c
for L in 8 16 24 32; do
    rm -f binder_L${L}.dat
    for T in $(seq 2.05 0.05 2.55); do
        "$BIN" "$L" "$T" 8000 2000 wolff $((SEED++)) >> binder_L${L}.dat
    done
    echo "binder_L${L}.dat done"
done

# 3) Spin configurations below / near / above T_c
"$BIN" 128 1.80  400 400 wolff $((SEED++)) --config config_T1.80.txt  >/dev/null
"$BIN" 128 2.269 400 400 wolff $((SEED++)) --config config_T2.27.txt  >/dev/null
"$BIN" 128 3.20  400 400 wolff $((SEED++)) --config config_T3.20.txt  >/dev/null
echo "configs done"

# 4) Spin-spin correlation function at three temperatures
"$BIN" 64 2.10  6000 1500 wolff $((SEED++)) --corr corr_T2.10.dat >/dev/null
"$BIN" 64 2.269 6000 1500 wolff $((SEED++)) --corr corr_T2.27.dat >/dev/null
"$BIN" 64 2.60  6000 1500 wolff $((SEED++)) --corr corr_T2.60.dat >/dev/null
echo "correlations done"
