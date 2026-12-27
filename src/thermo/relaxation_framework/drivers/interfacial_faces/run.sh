b=$1; n=$2; shift 2; S=/private/tmp/claude-501/s/205592132691/scratchpad
mkdir -p $S/stefan_$b/$n; cd $S/stefan_$b/$n; sed -e 's/^Max time.*/Max time : 8.337e-4/' -e 's/^Output period.*/Output period : 2.5e-6/' ../input_nx50_cfm > input_test
for a in "$@"; do echo "$a" >> input_test; done
mpiexec -n 2 ../nga2.dp.gnu.opt.mpi.exe -i input_test > run.log 2>&1; tail -1 monitor/massstep* | cut -c1-200 > last.txt; echo "$b $n: $(cat last.txt)"
