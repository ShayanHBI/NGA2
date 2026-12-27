#!/bin/sh
# usage: build.sh <scratch dir> <heat_rate_tools.f90>
N=$HOME/Repositories/NGA2/src/libraries/precision_dp.f90; H=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1/mod" && gfortran -O2 -ffree-line-length-none -J"$1/mod" "$N" "$2" "$H/test_fit_concave.f90" -o "$1/tfc.exe" && "$1/tfc.exe"
