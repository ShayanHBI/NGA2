#!/bin/bash
# usage: run_short.sh <name> "<sed expr>" : CPD 64 to 1.5 D/U from the case input with one change, prints the gas/liquid pressure range
R=$HOME/Desktop/local_rates/i3/runs/diag_$1; C=$HOME/Repositories/NGA2/examples/gas_over_liq_drop
rm -rf $R; mkdir -p $R; cp $C/nga2.dp.gnu.opt.mpi.exe $R/
sed -e 's/^Max time .*/Max time : 3.0e-5/' -e 's/^Output period .*/Output period : 1.0e-5/' -e 's/^Checkpoint period .*/Checkpoint period : -1/' -e "$2" $C/input > $R/input_test
cd $R && mpiexec -n 8 ./nga2.dp.gnu.opt.mpi.exe -i input_test > run.log 2>&1; echo "$1 rc=$? change: $2"
awk 'NR>2' monitor/gas_over_liq_drop_cpd64_simulation | awk -v D=2e-5 'BEGIN{n=split("0.5 0.75 1 1.25 1.5",T," ")} {t=$2/D; for(k=1;k<=n;k++) if(!done[k] && t>=T[k]-1e-9){done[k]=1; printf "  tU/D=%5.2f PL[min,max]=%7.0f %7.0f  PG[min,max]=%7.0f %7.0f\n",t,$10,$11,$16,$17}}'
