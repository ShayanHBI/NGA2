#!/bin/sh
# Planted faults, one at a time, on copies of the clean sources. Needs BUILD, FC, FFLAGS-less flags, PREC, HERE from the environment.
# Prints "MUT <label> <driver> <pass|fail>" lines for mutsum.py.
set -e
MUT=$BUILD/mut
mkdir -p $MUT
run_one() {
   label=$1; file=$2; old=$3; new=$4
   dir=$MUT/$label
   rm -rf $dir
   mkdir -p $dir/mod
   cp $HERE/heat_step_tools.f90 $HERE/heat_net.f90 $dir/
   if [ "$label" != "clean" ]; then
      python3 -I $HERE/mutate.py $HERE/$file $dir/$file "$old" "$new"
   fi
   fl="-O2 -ffree-line-length-none -J$dir/mod -I$dir/mod"
   $FC $fl -c $PREC -o $dir/precision_dp.o
   $FC $fl -c $dir/heat_step_tools.f90 -o $dir/heat_step_tools.o
   $FC $fl -c $dir/heat_net.f90 -o $dir/heat_net.o
   objs="$dir/heat_net.o $dir/heat_step_tools.o $dir/precision_dp.o"
   $FC $fl $HERE/test_units.f90 $dir/heat_step_tools.o $dir/precision_dp.o -o $dir/units.exe
   $FC $fl $HERE/test_t4.f90 $objs -o $dir/t4.exe
   $FC $fl $HERE/test_grids.f90 $objs -o $dir/grids.exe
   $dir/units.exe | grep '^VERDICT U' | sed "s/^VERDICT /MUT $label /"
   $dir/t4.exe | grep -E '^VERDICT T4(M4)? pass' | sed "s/^VERDICT /MUT $label /"
   $dir/grids.exe t5 | grep '^VERDICT T5' | sed "s/^VERDICT /MUT $label /"
}
run_one clean heat_step_tools.f90 '' ''
run_one F1 heat_step_tools.f90 'min(C1,C2)/(2.0_WP*real(dim,WP))' 'max(C1,C2)/(2.0_WP*real(dim,WP))'
run_one F2 heat_step_tools.f90 'min(C1,C2)/(2.0_WP*real(dim,WP))' 'min(C1,C2)/2.0_WP'
run_one F3 heat_step_tools.f90 'Q=(Tl-Tg)/(1.0_WP/HI+1.0_WP/Cl+1.0_WP/Cg)' 'Q=(Tl-Tg)/(1.0_WP/HI+1.0_WP/Cl)'
run_one F4 heat_net.f90 'dE(k,j)=dE(k,j)-fl' 'dE(k,j)=dE(k,j)+fl'
run_one F5 heat_net.f90 'Tt(1),Tt(2),n%RT(i)*dt)' 'T(1,i),T(2,i),n%RT(i)*dt)'
run_one F1p heat_net.f90 'n%C(k,pc)/(2.0_WP*real(n%dim,WP))' 'n%C(k,ic)/(2.0_WP*real(n%dim,WP))'
run_one F2p heat_net.f90 'n%C(k,pc)/(2.0_WP*real(n%dim,WP))' 'n%C(k,pc)/2.0_WP'
run_one F4p heat_net.f90 'dEp(k,pc)=dEp(k,pc)-Fx' 'dEp(k,pc)=dEp(k,pc)+Fx'
run_one F4e heat_net.f90 'dEE(k,j)=dEE(k,j)-fl' 'dEE(k,j)=dEE(k,j)+fl'
run_one F5p heat_net.f90 'b(1)/a(1),b(2)/a(2),n%RT(i)*dt)' 'Th(1),Th(2),n%RT(i)*dt)'
run_one F6p heat_net.f90 'G=min(dt*kf*n%fw(k,f)/(n%fd(k,f)*n%dx),n%C(k,pc)/(2.0_WP*real(n%dim,WP)))' 'G=dt*kf*n%fw(k,f)/(n%fd(k,f)*n%dx)'
