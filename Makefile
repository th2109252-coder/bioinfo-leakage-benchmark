# Reproduce all results (fixed seeds, deterministic).
# Raw GEO data download automatically on first run.

.PHONY: all simulation real sensitivity expanded clean

all: simulation real sensitivity expanded

simulation:
	python3 src/run_experiment.py

real:
	python3 src/run_real_data.py

sensitivity:
	python3 src/run_sensitivity_permutation.py

expanded:
	python3 src/run_expanded.py


clean:
	rm -rf src/__pycache__ paper/__pycache__
