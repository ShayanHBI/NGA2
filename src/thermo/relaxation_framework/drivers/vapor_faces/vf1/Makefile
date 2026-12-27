R=/Users/shayanhbi/Repositories/NGA2/src
S=/private/tmp/claude-501/s/544656750918/scratchpad/vf1
SRC=$(R)/libraries/precision_dp.f90 $(R)/libraries/string.f90 $(R)/libraries/material_class.f90 $(S)/messager_stub.f90 $(R)/thermo/igmix_class.f90
all: test_vf1
test_vf1: test_vf1.f90 $(SRC)
	mkdir -p $(S)/mod
	cd $(S) && gfortran -O2 -ffree-line-length-none -J $(S)/mod -I $(S)/mod $(SRC) test_vf1.f90 -o test_vf1
run: test_vf1
	cd $(S) && ./test_vf1 | tee results_vf1.txt
