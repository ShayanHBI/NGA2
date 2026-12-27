# Verification driver vfc_sec (task N1b). Objects, .mod files, executables and output go to BUILD only.
# Build:  make -f <this Makefile> all      Run: BUILD/vfc_sec.exe <C|E|D|X> [ndraw] [stride of subset (b)] [chunk nchunk] (chunk c>0: integrate slice c of nchunk, write res_<set>_<c>.bin in cwd; chunk -1: report from the nchunk files)
FC      = gfortran
BUILD   = /private/tmp/claude-501/s/666543005594/scratchpad/P2/build
NGA     = $(HOME)/Repositories/NGA2
HERE    = $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
CFDIR   = $(HOME)/Repositories/NGA2/src/thermo/relaxation_framework/drivers/coupled_faces
PREC    = $(NGA)/src/libraries/precision_dp.f90
FFLAGS  = -O2 -ffree-line-length-none -J$(BUILD)/mod -I$(BUILD)/mod

# Repo thermo sources in dependency order (as drivers/vapor_faces/vfc_stab/Makefile)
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

all: $(BUILD)/vfc_sec.exe

$(BUILD)/mod:
	mkdir -p $(BUILD)/mod $(BUILD)/lib

$(BUILD)/precision_dp.o: $(PREC) | $(BUILD)/mod
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/thermo.stamp: $(THERMO) $(BUILD)/precision_dp.o
	@mkdir -p $(BUILD)/lib
	@for f in $(THERMO); do $(FC) $(FFLAGS) -c $$f -o $(BUILD)/lib/`basename $$f .f90`.o || exit 1; done
	touch $@

$(BUILD)/cf_tools.o: $(CFDIR)/cf_tools.f90 $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/vfc_mod.o: $(HERE)vfc_mod.f90 $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/vfc_sec.exe: $(HERE)vfc_sec.f90 $(HERE)vsec.inc $(HERE)vsec_report.inc $(BUILD)/vfc_mod.o $(BUILD)/thermo.stamp
	$(FC) $(FFLAGS) -fopenmp -fstack-arrays $< $(BUILD)/vfc_mod.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o $(THERMO_OBJ) -framework Accelerate -o $@

clean:
	rm -rf $(BUILD)/*.o $(BUILD)/*.exe $(BUILD)/mod $(BUILD)/lib $(BUILD)/thermo.stamp

.PHONY: all clean
