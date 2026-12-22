#!/bin/bash
# make_input.sh label nx W cg cl VF tmax maxgrid : writes input_<label> from input (gas Mach ~0.1 needs cg ~ 1.25*W)
sed -e "s/^Base nx .*/Base nx                      : $2/" \
    -e "s/^Domain width .*/Domain width \/ delta_g       : $3/" \
    -e "s/^Domain half height .*/Domain half height \/ delta_g : $3/" \
    -e "s/^Gas sound speed .*/Gas sound speed    : $4/" \
    -e "s/^Liquid sound speed .*/Liquid sound speed : $5/" \
    -e "s/^Interface cell VF .*/Interface cell VF            : $6/" \
    -e "s/^Max time .*/Max time      : $7/" \
    -e "s/^AMReX max grid size .*/AMReX max grid size          : $8/" \
    -e "s/^Output period .*/Output period  : 1e-2/" \
    -e "s/^Run label .*/Run label      : $1/" input > input_$1_nx$2_vf$6
