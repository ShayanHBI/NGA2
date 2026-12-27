#!/bin/sh
# usage: build.sh <driver.f90> <exe>
S=$HOME/Repositories/NGA2/src; E=$HOME/Repositories/NGA2/src/thermo/relaxation_framework/drivers/eos
mkdir -p mod_$2
gfortran -O2 -ffree-line-length-none -J mod_$2 $S/libraries/precision_dp.f90 $S/libraries/string.f90 $E/messager_stub.f90 $E/amrvof_class.f90 $S/libraries/material_class.f90 $S/libraries/thermorelax_class.f90 $S/thermo/ideal_gas_class.f90 $S/thermo/stiffened_gas_class.f90 $S/thermo/nasg_class.f90 $S/thermo/igmix_class.f90 $S/thermo/relax_igmix_sg_class.f90 $S/thermo/relax_igmix_max_ent_inst_class.f90 $S/thermo/relax_igmix_nasg_max_ent_inst_class.f90 $S/thermo/relax_igmix_max_ent_finite_class.f90 $S/thermo/relax_igmix_nasg_max_ent_finite_class.f90 wrap.f90 $1 -o $2 > $2.log 2>&1 || { grep -B4 -A3 Error $2.log | head -40; exit 1; }
