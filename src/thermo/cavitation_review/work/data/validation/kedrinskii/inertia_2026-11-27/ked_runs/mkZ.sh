#!/bin/bash
# mk.sh label P T N [nx dx-domain]
d=$1; mkdir -p $d; T=$3; tend=$(python3 -c "print(f'{$T+3.0e-6:.4e}')")
sed -e "s/@P@/$2/" -e "s/@T@/$T/" -e "s/@N@/$4/" -e "s/@tend@/$tend/" -e "s/@lab@/$d/" base_final > $d/input_test
if [ -n "$5" ]; then sed -i '' "s/^Base nx       : 1152/Base nx       : $5/" $d/input_test; fi
