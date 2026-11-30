#!/bin/bash
# run one case dir with the given exe on 2 ranks; skip if done
cd "$1" && [ ! -f done ] && mpiexec -n ${NR:-2} "$2" -i input_test > run.log 2>&1 && touch done
exit 0
