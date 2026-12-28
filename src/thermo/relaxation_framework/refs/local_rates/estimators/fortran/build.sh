#!/bin/bash
# builds drv_local_rates against the live NGA2 src; modules, objects and exe go to the scratch dir
SRC=$HOME/Repositories/NGA2/src; E=$HOME/Desktop/finite_rate_framework/drivers/eos
D=$(cd "$(dirname "$0")" && pwd); W=/private/tmp/claude-501/s/563049942913/scratchpad/v1c
mkdir -p $W/mod; cd $W
LIBS="$SRC/libraries/precision_dp.f90 $SRC/libraries/string.f90 $E/messager_stub.f90 $E/amrvof_class.f90 $SRC/libraries/material_class.f90 $SRC/libraries/thermorelax_class.f90 $SRC/thermo/ideal_gas_class.f90 $SRC/thermo/stiffened_gas_class.f90 $SRC/thermo/nasg_class.f90 $SRC/thermo/igmix_class.f90 $SRC/thermo/relax_igmix_sg_class.f90 $SRC/thermo/relax_igmix_max_ent_inst_class.f90 $SRC/thermo/relax_igmix_nasg_max_ent_inst_class.f90 $SRC/thermo/relax_igmix_max_ent_finite_class.f90 $SRC/thermo/relax_igmix_nasg_max_ent_finite_class.f90"
FL="-O2"; [ "$1" = debug ] && FL="-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow"
gfortran $FL -ffree-line-length-none -J $W/mod -I $W/mod $LIBS $D/drv_local_rates.f90 -o $W/drv_local_rates
