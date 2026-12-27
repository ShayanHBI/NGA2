# Standalone build of gas_supply_tools against the scratch mirror of the solver sources
ROOT = /private/tmp/claude-501/s273451754373/scratchpad
HERE = $(ROOT)/stage1
MIR  = $(ROOT)/mirror/src
FC   = gfortran
PY   = source $(HOME)/venv/combustion/bin/activate && OMP_NUM_THREADS=1 python
SRC  = $(MIR)/libraries/precision_dp.f90 $(MIR)/amrmpsolvers/heat_rate_tools.f90 gas_supply_tools.f90 gs_driver.f90
OPT  = -O2 -ffree-line-length-none
CHK  = -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow
FAST = -O3 -ffast-math -ffree-line-length-none
CASES = prof fit strip edge ratio donor
SHELL = /bin/bash

all: gs_driver gs_driver_chk gs_driver_fast

gs_driver: $(SRC)
	mkdir -p $(HERE)/mod && $(FC) $(OPT) -J $(HERE)/mod -I $(HERE)/mod $(SRC) -o $@
gs_driver_chk: $(SRC)
	mkdir -p $(HERE)/modc && $(FC) $(CHK) -J $(HERE)/modc -I $(HERE)/modc $(SRC) -o $@
gs_driver_fast: $(SRC)
	mkdir -p $(HERE)/modf && $(FC) $(FAST) -J $(HERE)/modf -I $(HERE)/modf $(SRC) -o $@

inputs:
	for c in $(CASES); do $(PY) compare.py write $$c || exit 1; done

# results.txt: optimised build, then the checking build and the -ffast-math build against the same references
check: all inputs
	@rm -f results.txt
	@for exe in gs_driver gs_driver_chk gs_driver_fast; do \
	   echo "==================== $$exe ====================" >> results.txt; \
	   for c in $(CASES); do ./$$exe $$c >> results.txt 2>&1 || echo "FAILED $$exe $$c" >> results.txt; $(PY) compare.py check $$c >> results.txt 2>&1 || echo "FAILED compare $$c" >> results.txt; done; \
	   ./$$exe special >> results.txt 2>&1 || echo "FAILED $$exe special" >> results.txt; \
	done

clean:
	rm -rf mod modc modf data gs_driver gs_driver_chk gs_driver_fast *.o
