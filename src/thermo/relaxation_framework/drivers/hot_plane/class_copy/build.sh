#!/bin/bash
# build.sh orig|new [extra flags]: class sources compiled into H/<name>/{mod,lib}
set -e
H=/private/tmp/claude-501/s594638233470/scratchpad/hotclass
NGA=$HOME/Repositories/NGA2
B=$H/$1; shift
mkdir -p $B/mod $B/lib
CLS=$H/relax_igmix_max_ent_finite_class.f90
[[ $B == */orig* ]] && CLS=$NGA/src/thermo/relax_igmix_max_ent_finite_class.f90
FF="-O2 -ffree-line-length-none -J $B/mod -I $B/mod $@"
cd $B
for f in $NGA/src/libraries/precision_dp.f90 $NGA/src/libraries/string.f90 $NGA/examples/eos_relax/messager_stub.f90 \
   $NGA/examples/eos_relax/amrvof_class.f90 $NGA/src/libraries/material_class.f90 $NGA/src/libraries/thermorelax_class.f90 \
   $NGA/src/thermo/ideal_gas_class.f90 $NGA/src/thermo/stiffened_gas_class.f90 $NGA/src/thermo/nasg_class.f90 \
   $NGA/src/thermo/igmix_class.f90 $NGA/src/thermo/relax_igmix_sg_class.f90 $NGA/src/thermo/relax_igmix_max_ent_inst_class.f90 \
   $NGA/src/thermo/relax_igmix_nasg_max_ent_inst_class.f90 $CLS $NGA/src/thermo/relax_igmix_nasg_max_ent_finite_class.f90; do
   gfortran $FF -c $f -o $B/lib/$(basename $f .f90).o
done
