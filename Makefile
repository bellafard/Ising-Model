# 2D Ising model: Monte Carlo + transfer matrix + figures.
#   make            build both C++ programs into ./bin
#   make figures    run all Monte Carlo sweeps + regenerate figures/
#   make clean

CXX      ?= g++
CXXFLAGS ?= -O2 -Wall
BIN       = bin

all: $(BIN)/ising2d_mc $(BIN)/ising_tm

$(BIN)/ising2d_mc: monte-carlo/ising2d_mc.cpp | $(BIN)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN)/ising_tm: transfer-matrix/ising_transfer_matrix.cpp | $(BIN)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN):
	mkdir -p $(BIN)

figures: all
	cd demo && bash run_ising.sh
	cd demo && PYTHONPATH=../analysis python3 ../analysis/plot_observables.py observables.dat ../figures/observables_vs_temperature.png
	cd demo && PYTHONPATH=../analysis python3 ../analysis/plot_binder.py ../figures/binder_crossing.png
	cd demo && python3 ../analysis/plot_configs.py && mv spin_configurations.png ../figures/
	cd demo && python3 ../analysis/plot_correlation.py && mv correlation_structure_factor.png ../figures/
	python3 analysis/plot_transfer_matrix.py $(BIN)/ising_tm figures/transfer_matrix_free_energy.png

clean:
	rm -rf $(BIN) demo/*.dat demo/config_*.txt demo/corr_*.dat

.PHONY: all figures clean
