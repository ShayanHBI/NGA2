# NGA location
NGA_HOME ?= ../..

# Compilation parameters
PRECISION = DOUBLE
USE_MPI   = TRUE
USE_FFTW  = FALSE
USE_HYPRE = TRUE
USE_LAPACK= FALSE
USE_AMREX = TRUE
USE_HDF5  = TRUE
PROFILE   = FALSE
DEBUG     = FALSE
COMP      = gnu
EXEBASE   = nga2

# Directories that contain user-defined code
Udirs   := src

# Include user-defined sources
Upack   += $(foreach dir, $(Udirs), $(wildcard $(dir)/Make.package))
Ulocs   += $(foreach dir, $(Udirs), $(wildcard $(dir)))
include $(Upack)
INCLUDE_LOCATIONS += $(Ulocs)
VPATH_LOCATIONS   += $(Ulocs)

# NGA compilation definitions
include $(NGA_HOME)/tools/GNUMake/Make.defs

# Include NGA base code
Bdirs   := amrbase amrmpsolvers thermo libraries core
Bpack   += $(foreach dir, $(Bdirs), $(NGA_HOME)/src/$(dir)/Make.package)
include $(Bpack)

# Inform user of Make.packages used
ifdef Ulocs
   $(info Taking user code from: $(Ulocs))
endif
$(info Taking base code from: $(Bdirs))

# Target definition
all: $(executable)
	@echo COMPILATION SUCCESSFUL

# NGA compilation rules
include $(NGA_HOME)/tools/GNUMake/Make.rules

$(objBuildDir)/amrmpcompstag_class.o: $(NGA_HOME)/src/amrmpsolvers/amrmpcompstag_class.f90
	@mkdir -p $(objBuildDir)
	sed -e 's/this%gas_y(pQ,/gas_y(this,pQ,/g' -e 's/this%liq_y(pQ,/liq_y(this,pQ,/g' $< > $(objBuildDir)/amrmpcompstag_class.f90
	$(SILENT) $(F90CACHE) $(F90) $(F90FLAGS) $(fincludes) -c $(objBuildDir)/amrmpcompstag_class.f90 -o $@

.PHONY: check-inversion
check-inversion: $(executable)
	$(SILENT) $(F90) $(F90FLAGS) $(fincludes) $(LDFLAGS) -o build/check_inversion verification/check_inversion.f90 $(sort $(filter-out %/main.o,$(objForExecs))) $(libraries)
	./build/check_inversion

.PHONY: study-inputs
study-inputs: runs/cpd128/input_test runs/cpd256/input_test runs/cpd1024/input_test

runs/cpd128/input_test: level=4
runs/cpd256/input_test: level=5
runs/cpd1024/input_test: level=7
runs/cpd%/input_test: input
	@mkdir -p $(@D)
	sed -E 's/^Max level[[:space:]]*:.*/Max level : $(level)/' $< > $@
