#!/bin/sh
set -e
export PYTHONDONTWRITEBYTECODE=1
. ~/venv/combustion/bin/activate
D=$(cd "$(dirname "$0")" && pwd); cd $D/build
gfortran -O2 -fPIC -ffree-line-length-none -J $D/mod -I $D/mod -c precision_dp.f90 heat_rate_tools.f90 gas_supply_tools.f90
python -m numpy.f2py -c -m fw fwrap.f90 -I$D/mod --f90flags="-ffree-line-length-none -I$D/mod" precision_dp.o heat_rate_tools.o gas_supply_tools.o > f2py.log 2>&1
mv fw*.so $D/
