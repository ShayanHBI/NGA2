# Diagnostic driver vfc_stab (stability of the frozen 4x4 system). Objects, .mod files, executables go to BUILD only.
# Build:  make -f <this Makefile> all      Run: BUILD/vfc_stab.exe <E|N|D|K> [ndraw]
FC      = gfortran
BUILD   = /private/tmp/claude-501/s/465422229972/scratchpad/vfc_t1
NGA     = $(HOME)/Repositories/NGA2
HERE    = $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
PREC    = $(NGA)/src/libraries/precision_dp.f90
FFLAGS  = -O2 -ffree-line-length-none -J$(BUILD)/mod -I$(BUILD)/mod

# Repo thermo sources in dependency order (as drivers/vapor_faces/vfc_eval/Makefile)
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
          $(NGA)/src/thermo/relax_igmix_nasg_class.f90 \
          $(NGA)/src/thermo/relax_igmix_max_ent_inst_class.f90 \
          $(NGA)/src/thermo/relax_igmix_nasg_max_ent_inst_class.f90 \
          $(NGA)/src/thermo/relax_igmix_nasg_finite_class.f90 \
          $(NGA)/src/thermo/relax_igmix_max_ent_finite_class.f90 \
          $(NGA)/src/thermo/relax_igmix_nasg_max_ent_finite_class.f90
THERMO_OBJ = $(patsubst %.f90,$(BUILD)/lib/%.o,$(notdir $(THERMO)))

all: $(BUILD)/vfc_stab.exe

$(BUILD)/mod:
	mkdir -p $(BUILD)/mod $(BUILD)/lib

$(BUILD)/precision_dp.o: $(PREC) | $(BUILD)/mod
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/thermo.stamp: $(THERMO) $(BUILD)/precision_dp.o
	@mkdir -p $(BUILD)/lib
	@for f in $(THERMO); do $(FC) $(FFLAGS) -c $$f -o $(BUILD)/lib/`basename $$f .f90`.o || exit 1; done
	touch $@

$(BUILD)/vfc_stab.exe: $(HERE)vfc_stab.f90 $(BUILD)/thermo.stamp
	$(FC) $(FFLAGS) $< $(BUILD)/precision_dp.o $(THERMO_OBJ) -framework Accelerate -o $@

clean:
	rm -rf $(BUILD)/*.o $(BUILD)/*.exe $(BUILD)/mod $(BUILD)/lib $(BUILD)/thermo.stamp

.PHONY: all clean
