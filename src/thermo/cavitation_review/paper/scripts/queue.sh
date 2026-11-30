#!/bin/bash
# Chain follow-on runs: wait for a run to finish (run.log contains 'finalized' or 'done' file), then launch the next
P=$HOME/Desktop/cavitation_review/paper; R=$P/runs
fin(){ grep -q "finalized" "$1/run.log" 2>/dev/null; }
waitfor(){ while ! fin "$1"; do sleep 60; done; }
run(){ cd "$1" && [ ! -f done ] && /usr/bin/time -p mpiexec -n $2 "$3" -i input_test > run.log 2>&1; touch done; }
case $1 in
 A) waitfor $R/field/pT_L3; run $R/field/KCT_L3 3 $P/bin/field_m1.exe; run $R/field/TNP_L3 3 $P/bin/field_m2.exe;;
 B) waitfor $R/field/TNP_L2; run $R/field/KCT_L2 1 $P/bin/field_m1.exe;;
 C) waitfor $R/field/pT_L4; run $R/field/KCT_L4 6 $P/bin/field_m1.exe; run $R/field/TNP_L4 6 $P/bin/field_m2.exe;;
 D) while [ $(ls $R/ked/*/done 2>/dev/null | wc -l) -lt 30 ]; do sleep 60; done
    cd $R/spall; for d in KCT_t* TNP_t*; do NR=2 $P/scripts/runjob.sh $d $P/bin/spall_m2.exe; done;;
esac
