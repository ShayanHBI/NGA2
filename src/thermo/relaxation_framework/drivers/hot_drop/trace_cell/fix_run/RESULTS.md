# Supply-step fix in a scratch copy, Re 1000, steps 0 to 2320 (2026-12-26)
Repository and tex untouched. One run, 4 ranks. Reference: ../../monitor (same case without the fix).

## Fix as coded (gas_supply.f90, new routine mark_end_cells called in donor_values)
A cell with a corrected inflow and dt*sum(M_out) > min(m0,m1), over all outflow faces and with plain masses, gets flag 3: all its outflow faces carry its end value (MOD = 2, r = 1). Repeated until no new cell, ghosts filled in between.
The coded donor test also has the layer weights FD_HY, FD_HT (up to 119). With them about 30 healthy pure gas cells per sub-iteration are marked, so they are not used here.

## Checks
| | fix | reference |
|---|---|---|
| T_g min (K) | 283.5 (step 661) | -939.9 (step 2295) |
| p_g min (Pa) | 6.27e4 (step 3, start) | -2.08e5 |
| Y_v max | 0.1705 | 0.4523 |
| failed heat-step cells | 0 | 8 |
| steps with T_g < 300 K | 1 | 7 |
| Nu_f, 2-9 D/U (8-9) | 20.28 (20.83) | 20.28 (20.74) |
| Sh_f, 2-9 D/U (8-9) | 19.66 (19.97) | 19.66 (19.95) |
- Cell (35,1,1), step 1134: T_g 326.0 K, Y_v 0.1523 after the supply step, 361.7 K at the end.
- Supply step: net vapor at most 1.1e-15 and net energy 3.2e-15 of the amount moved; it does not write the gas mass.
- Marks: 1321 steps from 557 on, always one pass, all with 1-VF < 4.5e-3.
- Forced test (threshold 2 %): same marks and monitors on 4 and 3 ranks, two passes. Energy is not conserved if a marked cell lies at the edge of the finest level (leak = the sum over those faces); not the case in the run.

## Cold step 661: round-off in the heat step, not the supply step and not the fix
Cell (33,3,1), 1-VF = 2.6e-12; the earlier trace run without the fix has the same 283.49 K. The supply step does not touch the cell (463.8 K before and after). The coupled step ends at 331.62 K, the stored state has 283.49 K.
relax_igmix_max_ent_finite_class.f90, vfc_end_plane (and vfc_end_state): H0 = Cvl*(t01-(Tl-Tg)). Cvl = 3.4e6 J/(m3 K) times the rounding unit of the 132 K difference = 9.64e-8 J/m3, that is 48 K for this gas. The error found is 9.58e-8. The gas gets hg = dUBl - hl, so it takes the error. With hg = Ql, which the class also computes, T_g = 331.62 K (check661.py).

## Cold right after the supply step, back within the step
Lowest 129 K, cell (28,2,0), step 2305: M_out/m0 = 0.99 passes the test, so the drop is 461 K of the bound gamma dT_in = 485 K; 332.6 K after the heat step.
The bound does not give T > 0 by itself: gas at 590 K with inflow corrected from 800 to 332 K could drop 660 K. Not seen in this run.

## Not covered
Re 1000 after step 2320, all of Re 100.
