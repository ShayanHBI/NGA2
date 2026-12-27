#!/bin/zsh
# After both runs: comparison with the runs without the fixes, Nu and Sh, cold cells; copies everything small next to the results
S=/private/tmp/claude-501/s/948384632560/scratchpad
B=~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/hot_drop; D=$B/trace_cell/fix_run/full; mkdir -p $D/monitor
source ~/venv/combustion/bin/activate; cd $S
for r in 100 1000; do (
  tail -1 run$r/log_run > $D/eval_$r.txt
  python cmp2.py $B/monitor $r >> $D/eval_$r.txt
  cp /private/tmp/claude-501/s/261148062425/scratchpad/case3/plot_Sh.py run$r/
  (cd run$r && python -B $S/hot_$r.py) | grep "ends\|T_l" >> $D/eval_$r.txt 2>&1
  cat run$r/trace_*.txt | grep "^COLD\|^TRACE FULL" | sort -k2n > $D/cold_$r.txt
  echo "failed heat steps in the log: $(grep -c HSFAIL run$r/log_run)" >> $D/eval_$r.txt
  echo "cells below 300 K at the end of the step:" >> $D/eval_$r.txt; awk '$3==3&&$8==6' $D/cold_$r.txt >> $D/eval_$r.txt
  cp run$r/monitor/* $D/monitor/
) & done; wait
