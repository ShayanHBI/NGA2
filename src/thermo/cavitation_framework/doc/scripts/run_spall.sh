#!/bin/bash
# Usage: SPALL_CASE=<built examples/spall> RUNS=<dir> [SHORT=1.2e-3,0.4e-3] [TAG=..] run_spall.sh <dx [m]> <ranks per run> <test:E[:max time]> ...
source ~/venv/combustion/bin/activate
H=$(cd $(dirname $0) && pwd); : ${SPALL_CASE:?case directory}; export SPALL_CASE; cd ${RUNS:?run directory}
dx=$1; n=$2; shift 2
for a in "$@"; do ( IFS=: read t E mt <<< "$a"; d=t${t}_E${E}_dx${dx}${TAG}; s=$(date +%s)
python $H/spall_case.py $d $t $dx $n "Checkpoint period=-1" "Output period=1" "AMReX max grid size=256" "Cavitation tension rate=$E" ${mt:+"Max time=$mt"} > $d.out 2>&1
echo "$(tail -1 $d.out) | $(grep -ho 'p_cav(T0)=.*' $d/run.log $d/monitor/log | head -1) | $(( $(date +%s)-s )) s" ) & done; wait
