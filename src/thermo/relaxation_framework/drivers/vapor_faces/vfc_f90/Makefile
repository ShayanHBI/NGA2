# Driver vfc_f90 (SPEC_VFC_F90.md). Objects, .mod files and executable go to BUILD only; results to RESULTS.
# Run:    make -f <this Makefile> run
# Check:  make -f <this Makefile> check
FC      = gfortran
BUILD   = /private/tmp/claude-501/s/030349213039/scratchpad/vfc_build
NGA     = $(HOME)/Repositories/NGA2
HERE    = $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
RESULTS = $(HERE)results_vfc_f90.txt
PREC    = $(NGA)/src/libraries/precision_dp.f90
OPT     = -O2
FFLAGS  = $(OPT) -ffree-line-length-none -J$(BUILD)/mod -I$(BUILD)/mod

# Repo sources in dependency order (as ../vf2/Makefile)
THERMO  = $(NGA)/src/libraries/string.f90 \
          $(NGA)/examples/eos_relax/messager_stub.f90 \
          $(NGA)/examples/eos_relax/amrvof_class.f90 \
          $(NGA)/src/libraries/material_class.f90 \
          $(NGA)/src/libraries/thermorelax_class.f90 \
          $(NGA)/src/thermo/ideal_gas_class.f90 \
          $(NGA)/src/thermo/stiffened_gas_class.f90 \
          $(NGA)/src/thermo/nasg_class.f90 \
          $(NGA)/src/thermo/igmix_class.f90 \
          $(NGA)/src/thermo/relax_igmix_sg_class.f90 \
          $(NGA)/src/thermo/relax_igmix_max_ent_inst_class.f90 \
          $(NGA)/src/thermo/relax_igmix_nasg_max_ent_inst_class.f90
THERMO_OBJ = $(patsubst %.f90,$(BUILD)/lib/%.o,$(notdir $(THERMO)))
EXE     = $(BUILD)/test_vfc_step.exe

all: $(EXE)

$(BUILD)/mod:
	mkdir -p $(BUILD)/mod $(BUILD)/lib

$(BUILD)/precision_dp.o: $(PREC) | $(BUILD)/mod
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/thermo.stamp: $(THERMO) $(BUILD)/precision_dp.o
	@mkdir -p $(BUILD)/lib
	@for f in $(THERMO); do $(FC) $(FFLAGS) -c $$f -o $(BUILD)/lib/`basename $$f .f90`.o || exit 1; done
	touch $@

$(BUILD)/vfc_step_mod.o: $(HERE)vfc_step_mod.f90 $(BUILD)/thermo.stamp
	$(FC) $(FFLAGS) -c $< -o $@

$(EXE): $(HERE)test_vfc_step.f90 $(BUILD)/vfc_step_mod.o
	$(FC) $(FFLAGS) $< $(BUILD)/vfc_step_mod.o $(BUILD)/precision_dp.o $(THERMO_OBJ) -o $@

run: $(EXE)
	$(EXE) $(HERE) > $(RESULTS)

check:
	$(MAKE) -f $(HERE)Makefile run BUILD=$(BUILD)/check OPT="-g -fcheck=all -ffpe-trap=invalid,zero,overflow" RESULTS=$(BUILD)/check/results_check.txt

clean:
	rm -rf $(BUILD)/*.o $(BUILD)/*.exe $(BUILD)/mod $(BUILD)/lib $(BUILD)/thermo.stamp

.PHONY: all run check clean
