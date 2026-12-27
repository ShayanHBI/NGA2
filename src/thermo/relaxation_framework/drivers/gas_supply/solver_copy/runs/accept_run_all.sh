#!/bin/sh
# Four runs one after another, 8 ranks, 1.5e-4 to 2.42e-4 s (8.7 to 14 D/U)
L=/private/tmp/claude-501/s594638233470/scratchpad/merged/_long
for t in Re100_curved Re1000_curved Re100_flat Re1000_flat; do
  cd $L/$t || exit 1
  s=$(date +%s); caffeinate -i mpiexec -n 8 $L/nga2_merged.exe -i input_* > run.log 2>&1; e=$?
  echo "$t exit $e wall $(( $(date +%s)-s )) s" | tee -a $L/status.txt
done
