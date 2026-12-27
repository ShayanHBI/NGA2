# S3.1 standalone drivers (heat step). Objects, .mod files and executables go to BUILD (never into the repo or this folder).
FC      = gfortran
BUILD   = /private/tmp/claude-501/s/490330723468/scratchpad/s3_build
NGA     = $(HOME)/Repositories/NGA2
PREC    = $(NGA)/src/libraries/precision_dp.f90
FFLAGS  = -O2 -ffree-line-length-none -J$(BUILD)/mod -I$(BUILD)/mod
HERE    = $(CURDIR)

# Repo thermo sources in dependency order (as examples/eos_relax/Makefile; messager and amrvof stubs from there)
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

$(BUILD)/heat_step_tools.o: $(HERE)/heat_step_tools.f90 $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/heat_net.o: $(HERE)/heat_net.f90 $(BUILD)/heat_step_tools.o
	$(FC) $(FFLAGS) -c $< -o $@

# Thermo objects compiled in order in one recipe (stamp)
$(BUILD)/thermo.stamp: $(THERMO) $(BUILD)/precision_dp.o
	@mkdir -p $(BUILD)/lib
	@for f in $(THERMO); do $(FC) $(FFLAGS) -c $$f -o $(BUILD)/lib/`basename $$f .f90`.o || exit 1; done
	touch $@

$(BUILD)/test_units.exe: $(HERE)/test_units.f90 $(BUILD)/heat_step_tools.o $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) $< $(BUILD)/heat_step_tools.o $(BUILD)/precision_dp.o -o $@

$(BUILD)/test_grids.exe: $(HERE)/test_grids.f90 $(BUILD)/heat_net.o $(BUILD)/heat_step_tools.o $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) $< $(BUILD)/heat_net.o $(BUILD)/heat_step_tools.o $(BUILD)/precision_dp.o -o $@

$(BUILD)/test_t4.exe: $(HERE)/test_t4.f90 $(BUILD)/heat_net.o $(BUILD)/heat_step_tools.o $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) $< $(BUILD)/heat_net.o $(BUILD)/heat_step_tools.o $(BUILD)/precision_dp.o -o $@

$(BUILD)/test_eos.exe: $(HERE)/test_eos.f90 $(BUILD)/heat_step_tools.o $(BUILD)/thermo.stamp
	$(FC) $(FFLAGS) $< $(BUILD)/heat_step_tools.o $(BUILD)/precision_dp.o $(THERMO_OBJ) -o $@

units: $(BUILD)/test_units.exe
	$(BUILD)/test_units.exe | tee $(BUILD)/out_units.txt

grids: $(BUILD)/test_grids.exe
	$(BUILD)/test_grids.exe full | tee $(BUILD)/out_grids.txt

grids4: $(BUILD)/test_grids.exe
	$(BUILD)/test_grids.exe m4 | tee $(BUILD)/out_grids_m4.txt

t4: $(BUILD)/test_t4.exe
	$(BUILD)/test_t4.exe | tee $(BUILD)/out_t4.txt

eos: $(BUILD)/test_eos.exe
	$(BUILD)/test_eos.exe | tee $(BUILD)/out_eos.txt

mut: $(BUILD)/test_units.exe
	BUILD=$(BUILD) FC="$(FC)" FFLAGS="$(FFLAGS)" PREC=$(PREC) HERE=$(HERE) sh $(HERE)/run_mut.sh > $(BUILD)/out_mut_raw.txt
	python3 -I $(HERE)/mutsum.py $(BUILD)/out_mut_raw.txt | tee $(BUILD)/out_mut.txt

results: units grids grids4 t4 eos mut
	( echo "##### S3.1 results (make results)"; echo; \
	  cat $(BUILD)/out_units.txt; echo; cat $(BUILD)/out_grids.txt; echo; echo '##### M4 (grids; M0 repeated for reference)'; cat $(BUILD)/out_grids_m4.txt; echo; cat $(BUILD)/out_t4.txt; echo; \
	  cat $(BUILD)/out_eos.txt; echo; cat $(BUILD)/out_mut.txt ) > $(HERE)/results_s3.txt

clean:
	rm -rf $(BUILD)/*.o $(BUILD)/*.exe $(BUILD)/mod $(BUILD)/lib $(BUILD)/mut $(BUILD)/thermo.stamp

.PHONY: all units grids grids4 t4 eos mut results clean
