#!/bin/bash
# build a gas-branch driver against the scratch prototype: ./build.sh name
set -e
D=$(cd "$(dirname "$0")" && pwd); N=/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/ca1acdf8-122d-415f-953d-350128605ea5/scratchpad/nga2g/src; E=$HOME/Repositories/NGA2/examples/eos_relax; S=$HOME/Desktop/cavitation_review/work/data/step3
mkdir -p $D/mod; cd $D
gfortran -O2 -ffree-line-length-none -J$D/mod -I$D/mod $N/libraries/precision_dp.f90 $N/libraries/string.f90 $E/messager_stub.f90 $E/amrvof_class.f90 \
 $N/libraries/material_class.f90 $N/libraries/thermorelax_class.f90 \
 $N/thermo/{ideal_gas,stiffened_gas,nasg,igmix,relax_igmix_sg,relax_igmix_nasg,relax_igmix_max_ent_inst,relax_igmix_nasg_max_ent_inst,relax_igmix_nasg_finite,relax_igmix_max_ent_finite,relax_igmix_nasg_max_ent_finite}_class.f90 \
 $S/step3_mod.f90 $1.f90 -o $1.exe
