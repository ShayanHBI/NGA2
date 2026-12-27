#!/bin/sh
# Mutation test on the clean module copies (single-match replacement); caller mutations use the clean module and runtime flags.
# Needs BUILD, FC, PREC, HERE from the environment. Prints raw MUTDATA/BMAX lines for mutsum.py.
set -e
MUT=$BUILD/mut
mkdir -p $MUT
bmax() {
   # max |div|/D over the 3D model rows of driver B
   $1 | grep '^   3' | awk 'BEGIN{m=0}{if ($5+0>m) m=$5+0}END{print m}'
}
run_module_mutation() {
   label=$1
   old=$2
   new=$3
   dir=$MUT/$label
   rm -rf $dir
   mkdir -p $dir/mod
   python3 -I $HERE/mutate.py $HERE/heat_rate_tools.f90 $dir/heat_rate_tools.f90 "$old" "$new"
   fl="-O2 -ffree-line-length-none -J$dir/mod -I$dir/mod"
   $FC $fl -c $PREC -o $dir/precision_dp.o
   $FC $fl -c $dir/heat_rate_tools.f90 -o $dir/heat_rate_tools.o
   $FC $fl $HERE/test_fit_sphere.f90 $dir/heat_rate_tools.o $dir/precision_dp.o -o $dir/fit.exe
   $dir/fit.exe mut $label
   $FC $fl $HERE/test_un_continuity.f90 $dir/heat_rate_tools.o $dir/precision_dp.o -o $dir/cont.exe
   echo "BMAX $label $(bmax $dir/cont.exe)"
}
$BUILD/test_fit_sphere.exe mut clean
echo "BMAX clean $(bmax $BUILD/test_un_continuity.exe)"
run_module_mutation M1 'nn(:)=n(:)' 'nn(:)=-n(:)'
run_module_mutation M2 'kap=kappa' 'kap=0.0_WP'
run_module_mutation M3 'w=2.0_WP*dx' 'w=dx'
run_module_mutation M4 'uc=uf(i)-ui(e)' 'uc=uf(i)'
run_module_mutation M5a 'unu=lr_un(eta,1.0_WP/dx,kap,dx,dim)' 'unu=0.0_WP'
run_module_mutation M5b 'if (dim.eq.3) then' 'if (dim.eq.4) then'
run_module_mutation M5c '(1.0_WP+0.5_WP*kappa*eta)**2*(eta*erf' '(1.0_WP+0.5_WP*kappa*eta)*(eta*erf'
run_module_mutation M9 'curv=kappa.ne.0.0_WP' 'curv=.false.'
run_module_mutation M10 'call lr_rot_pair(t1,t2,kk,phi,tf1,tf2)' 'tf1=t1;tf2=t2'
for l in M6a M6b M7a M7b; do
   $BUILD/test_fit_sphere.exe mut $l
   echo "BMAX $l $(bmax $BUILD/test_un_continuity.exe)"
done
