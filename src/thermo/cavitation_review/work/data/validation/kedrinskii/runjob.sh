#!/bin/bash
cd /private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/ca1acdf8-122d-415f-953d-350128605ea5/scratchpad/runs/ked/$1 && [ ! -f done ] && mpiexec -n 2 /private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/ca1acdf8-122d-415f-953d-350128605ea5/scratchpad/nga2g/examples/spall_stag/nga2.dp.gnu.opt.mpi.exe -i input_test > run.log 2>&1 && touch done
exit 0
