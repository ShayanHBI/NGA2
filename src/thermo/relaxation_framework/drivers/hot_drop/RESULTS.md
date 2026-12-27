# Case 3, drop in a hot stream (session 42, 2026-12-26). NOT FINISHED: failing gas cell to be traced

## Request and decisions (user)
- First the correlations and the size of the lost interface area, then stop and show the conditions. Then: "yes, leave the area and run both cases in scratch". Then: "yes, trace the failing cell in scratch", moved to a new chat.
- Nothing is approved for the repository or the tex. Nothing was changed there.

## Correlations (extracts: ~/Desktop/lit_extracts/Renksizbulut1983exp_7045.md, 1983num_7044.md, 1991_7047.md)
Film properties at r = 1/2; Re_M = rho_inf U d / mu_f (free-stream density).
- 1983 experiments, eq. 13: Nu_f (1+B_f)^0.70 = 2 + 0.57 Re_M^(1/2) Pr_f^(1/3); 0.57 +- 0.032, 0.70 +- 0.062. Re_M 24-1974, B 0.07-2.79. The water data only cover Re_M 24-201, 477-1059 K, B 0.07-0.46.
- 1983 computations, eq. 22: 0.48 Re_M^0.55 in place of 0.57 Re_M^(1/2), Re_M 10-150 only: do not use it at Re 1000.
- 1991, eq. 22: Sh_f (1+B_M)^0.7 = 2 + 0.87 Re_M^(1/2) Sc_f^(1/3), Re_M 10-2000, from an n-heptane simulation. Sh on the diffusive flux.

## Runs (10 cells/D, modeled mode, nonlinear plane, 800 K gas, drop 331.4 K; inputs here)
4706 steps, 20 D/U, both complete, held steps 0. About 0.5 s per step with two 4-rank runs side by side, 40 min for the pair.
Scratch-only change, mu_gas.patch: local gas viscosity (mu_field=mu_gas) to get_heat_rate and apply_gas_supply, as amrcomp_impact does. The repository case passes the free-stream mu_g, wrong for hot gas with Sutherland viscosity. Needed in the repository for this case, NOT yet approved.
Mean over 12-20 D/U (hot.py, use its T_l rows; the T_I rows are not valid):
| | Re_M | Nu_f | eq. 13 exp | eq. 22 num | Sh_f against 1991 |
|---|---|---|---|---|---|
| Re 100 | 125 | 7.07 | 6.70 (+6 %) | 7.05 (+0.3 %) | -25 % |
| Re 1000 | 1249 | 20.8 | 17.4 (+20 %) | out of range | -19 % |
- Re 1000 by window (2-4, 4-8, 8-12, 12-16, 16-20 D/U): +13.3, +17.6, +17.3, +20.1, +19.5 %. CAUSE NOT ESTABLISHED. Hypothesis: no blowing effect in the layer thickness; against it, Re 100 at the same B (0.21) is fine. Look at it only after the failing cell.
- Sh low was expected: with constant Pr, Sc our Sh stays near Nu.
- Area, polygon over smooth surface (area/): cold runs 0.97-1.05; hot Re 100 1.04-1.065, Re 1000 0.976-1.047. No loss.

## THE DEFECT TO TRACE: unphysical gas cell
T_g min down to -1207 K, p_g min to -3.0e5 (Re 100) and -4.4e5 Pa (Re 1000), Y_v max to 0.91 and 1.00. 20 steps with T_g min < 300 K in each run; the cold runs never went below 287 K.
From the monitors (verified):
- All 16 steps with a failed heat-step cell are cold steps, in both runs. Failed cells: 17 and 18 in total.
- Re 100 failed: 1994-1997, 2000, 2004, 2008, 2009, 4363-4370. Cold without a failure: 731, 1998, 2005, 4371.
- Re 1000 failed: 1134, 1135, 2295-2298, 3013-3015, 4373-4376, 4382, 4383, 4386. Cold without a failure: 1136, 3016, 3854, 3856.
- Heat step counts more interfacial cells than the supply step (column 3 of _heatstep and _supply) in 18 and 19 of the 20 cold steps. This happens in only 36 and 38 steps of 4706, so it goes with the bursts (18 and 19 of those steps are clean). At 1134: supply 134, heat step 135.
- Example, Re 1000: step 1133 T_g min 331 K; 1134 -822 K, p_g -2.1e5 Pa; 1135 -166 K; 1136 143 K; 1137 331 K.
From the code (read, not tested), src/amrmpsolvers/interface_heat_rate.f90:
- Line 622 on: if the coupled step of a cell fails (ierc /= 0) the cell keeps its start state and gets the EXPLICIT face heats, dEI = sum Gf (T_nb - T), and one failed cell is counted (st(4)).
- face_H limits a face to a pure cell by the capacity of the pure neighbour (Cb_/(2 dim)), not by that of the interfacial cell itself.
HYPOTHESIS, not verified: a cell that has just become interfacial has almost no gas (or no supply data); its coupled step fails, and the explicit heat is far larger than its gas heat capacity, which gives T_g < 0 and p_g < 0.
Two separate questions: (1) why the coupled step fails there; (2) whether the fallback may be explicit. It does not cover the cold steps without a failure (731, 3854, 3856).

## Next step
1. Print, in the scratch copy only, at the failure (interface_heat_rate.f90 line 622 on; copy the file into the case's src or use a mirror tree with NGA_HOME, never edit the repository file): step, cell, VF, Q, T_l, T_g, Y_v, ierc, sH, sHv, Gf, C, the neighbours, and whether the cell was interfacial at the supply step. Also the state of the same cell after transport, before the supply step.
2. Rerun Re 1000 from t = 0 to step 1140, 4 ranks, about 10 min (above the 10 min limit of a foreground command: ask for a background run, or split). Restarts are inexact, and the first checkpoint is step 2000.
3. Report the cause with numbers and a derived fix, then ask. No clipping of fluxes, no clamps, nothing in the repository or the tex.
4. Then the +20 % at Re 1000, then the user decides on the repository and the tex.

## Files
Here: inputs, patch, patched case file, evaluators, monitors. Full scratch copy with build, amrviz and restart (a reboot can clear it): /private/tmp/claude-501/s/261148062425/scratchpad/case3
