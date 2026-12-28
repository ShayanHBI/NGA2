Local thermal/chemical relaxation rates: scratch design + verification (NGA2 untouched; src files are compiled read-only)

local_rates.pdf     design note (model, derivations, test problem, results)
local_rates.tex     its source; figures fig*.pdf come from analyze.py, schematic from fig_setup.tikz

consts.f90          prints the EOS constants (NASG water, igmix vapor/air of the max-ent tests) -> consts.txt
check_nu.f90        identities: Clapeyron dps/dT, linear nu vs exact Stefan interface solve
st_cases.py         resolved sphere-in-cell reference + 0D models (shared simplified thermodynamics)
run_st.py           tests A, B, C1, C2 -> st_results.pkl  (~12 s)
class_run.f90       test B through relax_igmix_max_ent_finite with nu from the rate model -> class_dt*.csv (0.03 s)
analyze.py          metrics.json + fig*.pdf

Rerun (python: source ~/venv/combustion/bin/activate):
  S=~/Repositories/NGA2/src; E=~/Repositories/NGA2/examples/eos_relax
  gfortran -O2 -ffree-line-length-none -J . $S/libraries/precision_dp.f90 $S/libraries/string.f90 $E/messager_stub.f90 \
    $S/libraries/material_class.f90 $S/thermo/ideal_gas_class.f90 $S/thermo/stiffened_gas_class.f90 $S/thermo/nasg_class.f90 \
    $S/thermo/igmix_class.f90 consts.f90 -o consts && ./consts > consts.txt
  gfortran -O2 -ffree-line-length-none -J . $S/libraries/precision_dp.f90 $S/libraries/string.f90 $E/messager_stub.f90 \
    $E/amrvof_class.f90 $S/libraries/material_class.f90 $S/libraries/thermorelax_class.f90 $S/thermo/ideal_gas_class.f90 \
    $S/thermo/stiffened_gas_class.f90 $S/thermo/nasg_class.f90 $S/thermo/igmix_class.f90 $S/thermo/relax_igmix_sg_class.f90 \
    $S/thermo/relax_igmix_max_ent_inst_class.f90 $S/thermo/relax_igmix_max_ent_finite_class.f90 class_run.f90 -o class_run && ./class_run
  python -I run_st.py && python -I analyze.py && latexmk -pdf local_rates.tex
