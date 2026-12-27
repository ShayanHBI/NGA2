# Failing gas cell of the hot drop, Re 1000, step 1134 (session 43, 2026-12-26)
Two scratch runs from t = 0 to step 1140, 4 ranks. Repository, tex and handoff untouched.
Run 1 (stage snapshots): simulation, heatstep and supply monitors identical to the earlier run; T_g = -822 K at 1134. Its trace file kept only the last step (bug in the trace).
Run 2 (with the fluxes of the supply step, prints inside gas_supply.f90): differs by round-off from step 3; same cell, same step, T_g = -771 K. The numbers below are from run 2.

## Cause (verified): the gas supply step, not the heat step
Cell (35,1,1) is pure liquid at step 1133. At 1134 gas is swept through it. Masses are per cell volume:
in through x+ 1.773e-11, out through y+ 0.761e-11 and z+ 0.768e-11, left in the cell m1 = 0.244e-11 (1-VF = 3.4e-12, VFlo = 1e-12).
| stage, last sub-iteration | T_g (K) | p_g (Pa) | Y_v |
|---|---|---|---|
| after transport | 465.2 | 1.012e5 | 0.1104 |
| after mechanical relaxation | 464.4 | 1.006e5 | 0.1104 |
| after the supply step | -771.3 | -1.94e5 | 0.4144 |
| after the heat step, and at the end | -771.3 | -1.94e5 | 0.4144 |
- The supply step gives the inflow face the plane values (T_I = 331.5 K, Y_I = 0.1523) in place of the transported ones (465 K, 0.1104).
- The two outflow faces have gas fraction 0 in the end geometry, so they are not modeled, and dM = 0. donor_values (gas_supply.f90) skips such faces, and they keep the transported values.
- The whole change of the inflow stays in the gas left: dY1 = (M_in/m1) dY_in, M_in/m1 = 7.3. Check: 0.1104 + 7.3*0.0419 = 0.415. replay.py gives Y_v 0.4147 and T_g -770.8 K.
- Same at steps 1135 to 1140 with M_in/m1 falling from 3.4 to 1.4: T_g after the supply step -144, 24, 97, 140, 169, 191 K (replay within 1 K).

## The heat step (hypothesis refuted)
- It fails because T_g < 0 already at its start: get_state returns 3 (RELAX_BAD_GAS), at every N_sub.
- The explicit fallback adds exactly 0 to the gas: k_g = 0 in a newly mixed cell (transport coefficients of the previous step), so no gas face has a conductance.
- 135 cells against 134 of the supply step: the supply step skips cells with k_g = 0, the heat step counts by VF.
- Step 1136, cold without a failure: the supply step leaves 24 K, still positive, and the coupled step runs.

## Proposed fix (derived, replayed offline, NOT run in the solver)
Balance of a cell: m1 Y1 = m0 Y0 + M_in Y_in - M_out Y_out, m1 = m0 + M_in - M_out.
- Now, outflow unchanged: dY1 = (M_in/m1) dY_in. No bound if M_out > m0. If M_out <= m0 then m1 >= M_in and dY1 <= dY_in.
- Fix: if a cell receives a corrected flux and its total outflow fails the existing donor test (dt*sum M_out <= min(m0,m1)), all its outflow faces carry the end value of the cell, also uncorrected ones (MOD = 2, r = 1, already used for faces with dM /= 0).
  Then (m1 + M_out) Y1 = m0 Y0 + M_in Y_in and dY1 = M_in/(m0 + M_in) dY_in <= dY_in. No clamp. Conservative: both cells of a face use the same value.
- Temperature: dT1 = gamma M_in/(m1 + gamma M_out) dT_in, between 0 and gamma dT_in (constant cp, cv).
- Code: donor_values, the two tests that skip faces with MOD = 0 and dM = 0. The mark passes on to the downstream cell, so it is repeated until no new face is marked.
Replay at 1134: Y_v 0.1523, T_g 326.0 K, 363.5 K after pressure relaxation. The fix values at 1135 to 1140 start from the already damaged cell and are not a clean test.

## Limits
- A new cell can still go cold for one stage: the supply step changes enthalpy at fixed volume, T1 = T_s + gamma (T_f - T_s); seen at steps 51 to 53, 206 to 253 K, back to 330 K at step 51 after the heat step. T1 > 0 needs T_f/T_s > 1 - 1/gamma = 0.29; here 331/800 = 0.41.
- Not traced: the other cold steps of Re 1000 (2295 on, 3854, 3856) and all of Re 100.

## Files
trace_solver.patch, trace_case.patch (instrumentation only), trace_1130_1140.txt, log_fail_1134.txt, replay.py
