# Verification drivers of the face conduction inside the coupled step (SPEC_CF.md). Objects, .mod files, executables and output go to BUILD only.
# Run from BUILD:  make -f <this Makefile> results
FC      = gfortran
BUILD   = /private/tmp/claude-501/s/148261005707/scratchpad/cf_build
NGA     = $(HOME)/Repositories/NGA2
HERE    = $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
PREC    = $(NGA)/src/libraries/precision_dp.f90
FFLAGS  = -O2 -ffree-line-length-none -J$(BUILD)/mod -I$(BUILD)/mod

# Repo thermo sources in dependency order (as ~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/thermal_rate/s3_drivers/Makefile)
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

all: results

$(BUILD)/mod:
	mkdir -p $(BUILD)/mod $(BUILD)/lib

$(BUILD)/precision_dp.o: $(PREC) | $(BUILD)/mod
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/cf_tools.o: $(HERE)cf_tools.f90 $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/cf_net.o: $(HERE)cf_net.f90 $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/thermo.stamp: $(THERMO) $(BUILD)/precision_dp.o
	@mkdir -p $(BUILD)/lib
	@for f in $(THERMO); do $(FC) $(FFLAGS) -c $$f -o $(BUILD)/lib/`basename $$f .f90`.o || exit 1; done
	touch $@

$(BUILD)/cf_eos.o: $(HERE)cf_eos.f90 $(BUILD)/cf_tools.o $(BUILD)/thermo.stamp
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/test_cf_units.exe: $(HERE)test_cf_units.f90 $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o -o $@

$(BUILD)/test_cf_net.exe: $(HERE)test_cf_net.f90 $(BUILD)/cf_net.o $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_net.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o -o $@

$(BUILD)/test_cf_eos.exe: $(HERE)test_cf_eos.f90 $(BUILD)/cf_eos.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_eos.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o $(THERMO_OBJ) -o $@

units: $(BUILD)/test_cf_units.exe
	$(BUILD)/test_cf_units.exe | tee $(BUILD)/out_units.txt

net: $(BUILD)/test_cf_net.exe
	$(BUILD)/test_cf_net.exe | tee $(BUILD)/out_net.txt

eos: $(BUILD)/test_cf_eos.exe
	$(BUILD)/test_cf_eos.exe | tee $(BUILD)/out_eos.txt

# Planted faults F1..F5: V1(b)/V2/V0-V4 with the fault switched on (quick sample sizes), verdict lines only
faults: $(BUILD)/test_cf_units.exe $(BUILD)/test_cf_net.exe $(BUILD)/test_cf_eos.exe
	( for f in 1 2 3 4 5; do echo "##### fault $$f"; $(BUILD)/test_cf_units.exe $$f | grep -E 'VERDICT|max'; $(BUILD)/test_cf_net.exe $$f quick | grep -E 'VERDICT|##'; $(BUILD)/test_cf_eos.exe $$f quick | grep -E 'VERDICT|##'; done ) | tee $(BUILD)/out_faults.txt

results: units net eos faults
	( cat $(BUILD)/out_units.txt; echo; cat $(BUILD)/out_net.txt; echo; cat $(BUILD)/out_eos.txt; echo; cat $(BUILD)/out_faults.txt ) > $(BUILD)/results_cf_raw.txt

clean:
	rm -rf $(BUILD)/*.o $(BUILD)/*.exe $(BUILD)/mod $(BUILD)/lib $(BUILD)/thermo.stamp

# ---- Round 2 (SPEC_CF2.md). Run with BUILD=<round-2 build dir> on the command line:  make -C $(BUILD) -f <this Makefile> BUILD=<dir> results2
$(BUILD)/test_cf_closed.exe: $(HERE)test_cf_closed.f90 $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o -o $@

$(BUILD)/test_cf_eos2.exe: $(HERE)test_cf_eos2.f90 $(BUILD)/cf_eos.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_eos.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o $(THERMO_OBJ) -o $@

$(BUILD)/test_cf_net2.exe: $(HERE)test_cf_net2.f90 $(BUILD)/cf_net.o $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_net.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o -o $@

closed: $(BUILD)/test_cf_closed.exe
	$(BUILD)/test_cf_closed.exe | tee $(BUILD)/out2_closed.txt

eos2: $(BUILD)/test_cf_eos2.exe
	$(BUILD)/test_cf_eos2.exe | tee $(BUILD)/out2_eos.txt

net2: $(BUILD)/test_cf_net2.exe
	$(BUILD)/test_cf_net2.exe | tee $(BUILD)/out2_net.txt

# Planted faults G1..G4 (cf_fault 11..14) on the closed form, quick sizes, verdict lines and key numbers only
faults2: $(BUILD)/test_cf_closed.exe $(BUILD)/test_cf_eos2.exe $(BUILD)/test_cf_net2.exe
	( for f in 0 11 12 13 14; do echo "##### fault $$f"; $(BUILD)/test_cf_closed.exe $$f quick | grep -E 'VERDICT|closed form: max'; $(BUILD)/test_cf_eos2.exe $$f quick | grep -E 'VERDICT|KEY'; $(BUILD)/test_cf_net2.exe $$f quick | grep -E 'VERDICT|KEY'; done ) | tee $(BUILD)/out2_faults.txt

results2: closed eos2 net2 faults2
	( cat $(BUILD)/out2_closed.txt; echo; cat $(BUILD)/out2_eos.txt; echo; cat $(BUILD)/out2_net.txt; echo; cat $(BUILD)/out2_faults.txt ) > $(BUILD)/results_cf2_raw.txt

# ---- Round 3 (SPEC_CF3.md). Run with BUILD=<build dir> on the command line:  make -C $(BUILD) -f <this Makefile> BUILD=<dir> results3
$(BUILD)/test_cf_closed3.exe: $(HERE)test_cf_closed3.f90 $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o -o $@

$(BUILD)/test_cf_eos3.exe: $(HERE)test_cf_eos3.f90 $(BUILD)/cf_eos.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_eos.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o $(THERMO_OBJ) -o $@

$(BUILD)/test_cf_net3.exe: $(HERE)test_cf_net3.f90 $(BUILD)/cf_net.o $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_net.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o -o $@

closed3: $(BUILD)/test_cf_closed3.exe
	$(BUILD)/test_cf_closed3.exe | tee $(BUILD)/out3_closed.txt

eos3: $(BUILD)/test_cf_eos3.exe
	$(BUILD)/test_cf_eos3.exe | tee $(BUILD)/out3_eos.txt

net3: $(BUILD)/test_cf_net3.exe
	$(BUILD)/test_cf_net3.exe | tee $(BUILD)/out3_net.txt

# Planted faults H1..H3 (cf_fault 21..23) on the unified closed form, quick sizes, verdict lines only
faults3: $(BUILD)/test_cf_closed3.exe
	( for f in 0 21 22 23; do echo "##### fault $$f"; $(BUILD)/test_cf_closed3.exe $$f quick | grep -E 'VERDICT|max error'; done ) | tee $(BUILD)/out3_faults.txt

results3: closed3 eos3 net3 faults3
	( cat $(BUILD)/out3_closed.txt; echo; cat $(BUILD)/out3_eos.txt; echo; cat $(BUILD)/out3_net.txt; echo; cat $(BUILD)/out3_faults.txt ) > $(BUILD)/results_cf3_raw.txt

.PHONY: all units net eos faults results clean closed eos2 net2 faults2 results2 closed3 eos3 net3 faults3 results3

# ---- Round 4 (receiver caps CFE, CFEU, CF0U). make -f <this Makefile> BUILD=<dir> net4
$(BUILD)/test_cf_net4.exe: $(HERE)test_cf_net4.f90 $(BUILD)/cf_net.o $(BUILD)/cf_tools.o
	$(FC) $(FFLAGS) $< $(BUILD)/cf_net.o $(BUILD)/cf_tools.o $(BUILD)/precision_dp.o -o $@

net4: $(BUILD)/test_cf_net4.exe
	$(BUILD)/test_cf_net4.exe | tee $(BUILD)/out4_net.txt

.PHONY: net4

# ---- Round 5 (SPEC_CF5.md). Own build directory BUILD5 (absolute -J), independent of BUILD:
#      cd $(BUILD5) && make -f <this Makefile> beta5 eos5 real5     (real5 needs the extracted cells: python extract_cells.py $(BUILD5)/data)
BUILD5     = /private/tmp/claude-501/s/242410495400/scratchpad/cf5_build
FFLAGS5    = -O2 -ffree-line-length-none -J$(BUILD5)/mod -I$(BUILD5)/mod
THERMO_OBJ5 = $(patsubst %.f90,$(BUILD5)/lib/%.o,$(notdir $(THERMO)))

$(BUILD5)/mod:
	mkdir -p $(BUILD5)/mod $(BUILD5)/lib $(BUILD5)/data

$(BUILD5)/precision_dp.o: $(PREC) | $(BUILD5)/mod
	$(FC) $(FFLAGS5) -c $< -o $@

$(BUILD5)/cf_tools.o: $(HERE)cf_tools.f90 $(BUILD5)/precision_dp.o
	$(FC) $(FFLAGS5) -c $< -o $@

$(BUILD5)/thermo.stamp: $(THERMO) $(BUILD5)/precision_dp.o
	@mkdir -p $(BUILD5)/lib
	@for f in $(THERMO); do $(FC) $(FFLAGS5) -c $$f -o $(BUILD5)/lib/`basename $$f .f90`.o || exit 1; done
	touch $@

$(BUILD5)/cf_eos.o: $(HERE)cf_eos.f90 $(BUILD5)/cf_tools.o $(BUILD5)/thermo.stamp
	$(FC) $(FFLAGS5) -c $< -o $@

$(BUILD5)/test_cf_beta5.exe: $(HERE)test_cf_beta5.f90 $(BUILD5)/cf_tools.o
	$(FC) $(FFLAGS5) $< $(BUILD5)/cf_tools.o $(BUILD5)/precision_dp.o -o $@

$(BUILD5)/test_cf_eos5.exe: $(HERE)test_cf_eos5.f90 $(BUILD5)/cf_eos.o
	$(FC) $(FFLAGS5) $< $(BUILD5)/cf_eos.o $(BUILD5)/cf_tools.o $(BUILD5)/precision_dp.o $(THERMO_OBJ5) -o $@

$(BUILD5)/test_cf_real5.exe: $(HERE)test_cf_real5.f90 $(BUILD5)/cf_eos.o
	$(FC) $(FFLAGS5) $< $(BUILD5)/cf_eos.o $(BUILD5)/cf_tools.o $(BUILD5)/precision_dp.o $(THERMO_OBJ5) -o $@

beta5: $(BUILD5)/test_cf_beta5.exe
	$(BUILD5)/test_cf_beta5.exe | tee $(BUILD5)/out5_beta.txt

eos5: $(BUILD5)/test_cf_eos5.exe
	$(BUILD5)/test_cf_eos5.exe | tee $(BUILD5)/out5_eos.txt

real5: $(BUILD5)/test_cf_real5.exe
	$(BUILD5)/test_cf_real5.exe $(BUILD5)/data | tee $(BUILD5)/out5_real.txt

.PHONY: beta5 eos5 real5
