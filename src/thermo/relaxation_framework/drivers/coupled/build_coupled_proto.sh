#!/bin/bash
# usage: build_coupled_proto.sh [debug]  (builds against the live NGA2 src; modules and exe go to a temp dir)
D=$(cd "$(dirname "$0")" && pwd); SRC=$HOME/Repositories/NGA2/src; E=$D/../eos
W=$(mktemp -d /tmp/drv_coupled_proto.XXXX); mkdir -p $W/mod; cd $W
LIBS="$SRC/libraries/precision_dp.f90 $SRC/libraries/string.f90 $E/messager_stub.f90 $E/amrvof_class.f90 $SRC/libraries/material_class.f90 $SRC/libraries/thermorelax_class.f90 $SRC/thermo/ideal_gas_class.f90 $SRC/thermo/stiffened_gas_class.f90 $SRC/thermo/nasg_class.f90 $SRC/thermo/igmix_class.f90 $SRC/thermo/relax_igmix_sg_class.f90 $SRC/thermo/relax_igmix_max_ent_inst_class.f90 $SRC/thermo/relax_igmix_nasg_max_ent_inst_class.f90 $SRC/thermo/relax_igmix_max_ent_finite_class.f90 $SRC/thermo/relax_igmix_nasg_max_ent_finite_class.f90 $D/relax_igmix_max_ent_coupled_class.f90"
FL="-O2"; [ "$1" = debug ] && FL="-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow"
gfortran $FL -ffree-line-length-none -J $W/mod -I $W/mod $LIBS $D/drv_coupled_proto.f90 -o drv_coupled_proto > build.log 2>&1 || { echo BUILD FAIL; grep -B3 -A3 Error build.log | head -60; exit 1; }
echo "exe: $W/drv_coupled_proto"
