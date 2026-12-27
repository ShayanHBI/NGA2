NGA     := $(HOME)/Repositories/NGA2
SRC     := $(NGA)/src
STUB    := $(NGA)/examples/eos_relax
SCRATCH := /private/tmp/claude-501/s/842224723772/scratchpad/stefan_check

FC      := gfortran
FFLAGS  := -O2 -ffree-line-length-none -J $(SCRATCH)/mod -I $(SCRATCH)/mod

LIBS := \
   $(SRC)/libraries/precision_dp.f90        \
   $(SRC)/libraries/string.f90              \
   $(STUB)/messager_stub.f90                \
   $(STUB)/amrvof_class.f90                 \
   $(SRC)/libraries/material_class.f90      \
   $(SRC)/libraries/thermorelax_class.f90   \
   $(SRC)/thermo/ideal_gas_class.f90        \
   $(SRC)/thermo/stiffened_gas_class.f90    \
   $(SRC)/thermo/nasg_class.f90             \
   $(SRC)/thermo/igmix_class.f90            \
   $(SRC)/thermo/relax_igmix_sg_class.f90   \
   $(SRC)/thermo/relax_igmix_max_ent_inst_class.f90  \
   $(SRC)/thermo/relax_igmix_nasg_max_ent_inst_class.f90  \
   $(SRC)/thermo/relax_igmix_max_ent_finite_class.f90 \
   $(SRC)/thermo/relax_igmix_nasg_max_ent_finite_class.f90

.PHONY: run clean

$(SCRATCH)/stefan_check: $(LIBS) stefan_ref.f90 stefan_check.f90
	mkdir -p $(SCRATCH)/mod
	$(FC) $(FFLAGS) $^ -o $@

run: $(SCRATCH)/stefan_check
	$(SCRATCH)/stefan_check > stefan_check.out

clean:
	rm -rf $(SCRATCH)
