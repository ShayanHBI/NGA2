#!/bin/bash
# usage: run_inv.sh <cpd> <wall limit s>; kills the run on wall limit or dt < 1e-11
d=$HOME/Desktop/local_rates/i3/runs/inv_cpd$1; lim=$2
cd $d || exit 1
date > t_start
mpiexec -n 8 ./nga2.dp.gnu.opt.mpi.exe -i input_test > run.log 2>&1 &
pid=$!; t0=$(date +%s); why=done
while kill -0 $pid 2>/dev/null; do
   sleep 30
   if (( $(date +%s)-t0 > lim )); then why=wall_limit; kill $pid; break; fi
   f=monitor/gas_over_liq_drop_cpd$1_simulation
   if [ -f $f ]; then dt=$(tail -1 $f | awk '{print $3}'); if awk -v x="$dt" 'BEGIN{exit !(x+0>0 && x+0<1e-11)}'; then why=dt_collapse; kill $pid; break; fi; fi
done
wait $pid; rc=$?
echo "rc=$rc reason=$why" > t_end; date >> t_end
cat t_end
