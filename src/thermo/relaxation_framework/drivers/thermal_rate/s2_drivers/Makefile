# Standalone S2 drivers. All objects, .mod files and executables go to BUILD (never into the repo or this folder).
FC      = gfortran
BUILD   = /private/tmp/claude-501/s/617437493327/scratchpad/s2_build
PREC    = $(HOME)/Repositories/NGA2/src/libraries/precision_dp.f90
FFLAGS  = -O2 -ffree-line-length-none -J$(BUILD)/mod -I$(BUILD)/mod
HERE    = $(CURDIR)

all: rate cont fit mut diag

$(BUILD)/mod:
	mkdir -p $(BUILD)/mod

$(BUILD)/precision_dp.o: $(PREC) | $(BUILD)/mod
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/heat_rate_tools.o: $(HERE)/heat_rate_tools.f90 $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/heat_rate_tools_var.o: $(HERE)/heat_rate_tools_var.f90 $(BUILD)/heat_rate_tools.o
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD)/%.exe: $(HERE)/%.f90 $(BUILD)/heat_rate_tools.o $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) $< $(BUILD)/heat_rate_tools.o $(BUILD)/precision_dp.o -o $@

rate: $(BUILD)/test_rate_formulas.exe
	$(BUILD)/test_rate_formulas.exe | tee $(BUILD)/out_rate.txt

cont: $(BUILD)/test_un_continuity.exe
	$(BUILD)/test_un_continuity.exe | tee $(BUILD)/out_cont.txt

fit: $(BUILD)/test_fit_sphere.exe
	$(BUILD)/test_fit_sphere.exe full | tee $(BUILD)/out_fit.txt

$(BUILD)/test_fit_diag.exe: $(HERE)/test_fit_diag.f90 $(BUILD)/heat_rate_tools_var.o $(BUILD)/heat_rate_tools.o $(BUILD)/precision_dp.o
	$(FC) $(FFLAGS) $< $(BUILD)/heat_rate_tools_var.o $(BUILD)/heat_rate_tools.o $(BUILD)/precision_dp.o -o $@

diag: $(BUILD)/test_fit_diag.exe
	$(BUILD)/test_fit_diag.exe | tee $(BUILD)/out_diag.txt

mut: $(BUILD)/test_fit_sphere.exe
	BUILD=$(BUILD) FC="$(FC)" FFLAGS="$(FFLAGS)" PREC=$(PREC) HERE=$(HERE) sh $(HERE)/run_mut.sh > $(BUILD)/out_mut_raw.txt
	python3 -I $(HERE)/mutsum.py $(BUILD)/out_mut_raw.txt | tee $(BUILD)/out_mut.txt

# Concatenate the outputs of all targets into results_s2.txt
results: rate cont fit mut diag
	( cat $(HERE)/results_s2_rounds12.txt; echo; echo "##### Round 3 (decisions: surface coords, no limiter, +-4)"; \
	  cat $(BUILD)/out_rate.txt $(BUILD)/out_cont.txt $(BUILD)/out_fit.txt $(BUILD)/out_diag.txt $(BUILD)/out_mut.txt $(HERE)/notes_round3.txt ) > $(HERE)/results_s2.txt

clean:
	rm -rf $(BUILD)/*.o $(BUILD)/*.exe $(BUILD)/mod $(BUILD)/mut_*

.PHONY: all rate cont fit mut diag results clean
