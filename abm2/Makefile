FC = gfortran
FFLAGS = -O2 -Wall -Wextra -std=f2008 -fopenmp
export OMP_NUM_THREADS ?= 2

abm2: src/ABM2.f90
	$(FC) $(FFLAGS) $< -o $@

.PHONY: demo test clean
demo: abm2
	./abm2 cluster
	./abm2 binary

test: abm2
	python3 tests/check.py

clean:
	rm -f abm2 binary.csv cluster.csv
