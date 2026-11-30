#!/bin/bash
# build a step-3 driver: ./build.sh name
set -e
D=$(cd "$(dirname "$0")" && pwd); N=$HOME/Repositories/NGA2/src; E=$HOME/Repositories/NGA2/examples/eos_relax
cd $D
gfortran -O2 -ffree-line-length-none -J$D/mod -I$D/mod $N/libraries/precision_dp.f90 $N/libraries/string.f90 $E/messager_stub.f90 $E/amrvof_class.f90 \
 $N/libraries/material_class.f90 $N/libraries/thermorelax_class.f90 \
 $N/thermo/{ideal_gas,stiffened_gas,nasg,igmix,relax_igmix_sg,relax_igmix_nasg,relax_igmix_max_ent_inst,relax_igmix_nasg_max_ent_inst,relax_igmix_nasg_finite,relax_igmix_max_ent_finite,relax_igmix_nasg_max_ent_finite}_class.f90 \
 step3_mod.f90 ${2:-} $1.f90 -o $1.exe
