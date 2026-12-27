# Prototype of the gas supply step in a scratch copy of the solver (session 33, 2026-12-24). Both failures cured; not in the repository
Files here = changed files of the copy. Rebuild: copy NGA2/src, tools and examples/gas_over_liq_drop to a scratch mirror, overwrite with these, `make NGA_HOME=<mirror>`. New key `Face layer : fit | cell` (default fit; cell = design/bounded_value.pdf). Use: `Gas supply : modeled`, `Face layer : cell`, `Profile conduction : false`. Session 32 files: backups/solver_copy_session32.
**Failure 1 (cell (30,2,2)), traced:** smallest outflow ratio 0; the old rule gives Y = 5 to 118, r=1 gives 0.0267, in the range of the neighbours. At most 3 passes, no unconverged cell.
**Failure 2 (range), 200 steps at Re 1000 from 3.5e-4:** see the table in design/bounded_value.pdf. First gas cells with `cell`: T_g <= 374.7 K (stagnation 374.8 K; `fit` 377.9), Y_v > 0 (`fit` -5.6e-4). One spike of 377.5 K for 2 steps in the variant profile conduction + Leveque: made by the flow step (cell next to a vanishing liquid rest), not by the supply step.
Conservation at round-off; 1 and 8 processes give identical monitors (8 steps).
**Sh at 50/100/150/200 steps** (scaled from the evaporated mass with the `off` run at 15.98, approximate), all still rising, no conclusion about the acceptance (18.16 +- 5 %):
| `Face layer : cell` | exponential distance | Leveque distance, laminar fit |
|---|---|---|
| two-point conduction | 16.70 17.65 18.44 18.92 | 13.54 14.51 15.34 15.87 |
| profile conduction | 17.75 18.78 19.54 19.96 | 14.48 15.53 16.36 16.84 |
**Long runs, Re 1000, 10 cells/D, 20.3 to 26.1 D/U (2000 steps from the checkpoint 3.5e-4), 2026-12-25.** `Face layer : cell`, two-point conduction. Monitors and inputs: runs/long_{exp,lev}; `python -I evaluate.py runs/long_exp runs/long_lev` (Sh as in plot_Sh.py; replaces the scaled estimates above).
| | exponential distance | Leveque distance, laminar fit |
|---|---|---|
| Sh, last two windows of 2 D/U | 18.68 18.82 | 16.15 16.17 |
| to 18.16 (25 cells/D at 12 to 14 D/U, the acceptance value) | +3.6 % | -11.0 % |
| to 17.67 (25 cells/D at 18 to 20 D/U, the latest there is) | +6.5 % | -8.5 % |
| T_g max, steps above 374.85 K, steps with Y_v<0 | 374.67 K, 0, 0 | 374.68 K, 0, 0 |
Sh settles about 1.5 D/U after switch-on. Without the step at 10 cells/D: 16.12 at 12 to 14, 15.56 at 18 to 20 D/U. **The acceptance is not decided:** the 25-cell run falls with time (18.33, 18.16, 17.95, 17.80, 17.67 in windows of 2 D/U from 10 to 20) and ends at 20.3 D/U, so there is no reference at the times of these runs.

**Same-time run, Re 1000, Leveque distance + laminar fit (user's choice, session 34, 2026-12-25).** 1.5e-4 to 2.42e-4 s, 1842 steps. Monitors: runs/same_time_lev. Sh 17.33 at 10-12 and **17.23 at 12-14 D/U: -5.1 % to 18.16 (limit 5 %)**, -4.3 % to Ranz-Marshall. FAIL by a hair, and the run is not valid as it stands: pressure bursts.
**Bursts, in BOTH same-time runs [measured, whole gas field; the monitor columns of the supply step do not show the worst].** Leveque: 1972 K, 13.5 bar, 712 m/s (step 3320 on). Exponential: 525 K, 2.8 bar, 186 m/s; the "378.74 K in 15 steps" below holds only for the cells next to the drop. About 20 bursts per run. The runs without the step have none.
**Cause [traced, cell (34,4,4), step 4070].** On faces with a corrected flux but no modeled value, the code took the value as MsY/Ms, the solver's vapor flux over its mass flux. In the band around the interface these come from a swept volume, which can hold gas of both sides: Ms cancels, MsY does not, and the value is unbounded (Y=-5.4, enthalpy 5 times too high). It hinges on roundoff: replays with other compiled code burst at other steps.
**Fix [in gas_supply.f90 here].** On swept faces, and where Ms and Mc have opposite signs, the whole flux Mc carries the value of the cell it comes from (the treatment MOD=2 that existed for low-gas cells). Other faces keep MsY/Ms, which is there the solver's WENO value. No clipping, no constant. A first version, which gave the donor value to dM only, was wrong (steady 380 K: the value of the whole flux is then extrapolated).
**Tests (runs/swept_fix):** 1.5e-4 to 1.67e-4 and 2.0e-4 to 2.12e-4 s, 580 steps: no burst, T_g <= 374.80 K, largest pressure 1.095 bar (first window); evaporation within 0.06 % of the run with bursts. Still drop, 200 steps: evaporation on/off within 0.015 %. Full run with the fix: NOT done. Sh should stay near 17.2 [prediction].
Small rest: cells with about 1e-10 kg/m^3 of gas next to a cell that just filled with liquid reach Y_v 0.036 and 267 K for 1 to 3 steps (up to 72 steps above Y_v 0.0275). No effect on the flow seen; cause not separated.

**Same-time run, Re 1000, exponential distance (session 34, 2026-12-25): FAIL.** From the checkpoint 1.5e-4 (without the step) to 2.42e-4 s, 1840 steps, 12.7 min on 8 cores. Monitors: runs/same_time_exp. The rebuilt copy repeats the first 10 steps of long_exp digit by digit.
| Sh | 10-12 D/U | 12-14 D/U |
|---|---|---|
| exponential distance, erf fit | 20.68 | **20.40 (+12.3 %, limit 5 %)** |
| 25 cells/D | 18.33 | 18.16 |
| 10 cells/D without the step | 16.22 | 16.12 |
Next to the drop: Y_v >= 0 in all steps, T_g at most 378.74 K. Whole field: bursts, see above.
**Why** (scripts and output in check_same_time/):
1. Conductance of the plane too high [measured]. One setting changed at a time, restart at 2.0e-4, 300 steps (runs/same_time_swaps), evaporation over that of the exponential run at the same step:
| | step 1 (same gas) | step 300 |
|---|---|---|
| Leveque distance, erf fit | 0.815 | 0.869 |
| exponential distance, laminar fit | 0.949 | 0.968 |
| both | 0.772 | 0.841 |
At the same gas the exponential distance gives 1/0.815 = 23 % more than Leveque, the erf fit 5 % more than the laminar one. Leveque is within 2 % of the exact layers, the exponential up to +29 % (drivers/profile_shape); 1D predicted +16 % at 10 and +5 % at 25 cells/D.
2. It was hidden by the starved gas [measured]. Y_I-Y_v in the interfacial cells over the filtered 25-cell run, 2.2e-4 and 2.4e-4 s: 0.83 without the step, 0.96 with it (heat 0.83, 0.97). So the old -11 % was two errors of opposite sign, and the supply step removed one of them.
3. The supply is not the main cause: Y_v/Y_s of the interfacial cells against the exact layer on a sphere (potential flow, exactmean2.py): 0-30 deg 0.17 to 0.20 (exact 0.23 to 0.27, 25-cell run 0.33), 30-60 deg 0.27 to 0.28 (exact 0.22 to 0.26, 25-cell run 0.38). The front cap is somewhat too dry, with the Leveque distance too; it carries 9 % of the evaporation. Cause open.
The 2D tests of the method used the Leveque distance and the laminar fit only, never this combination.
**Prediction (made before the run, which gave 17.23):** Leveque + laminar at 12 to 14 D/U: 17.2 to 17.5 (-5.5 to -3.5 %), from the ratios 0.841 (step 300) and 0.859 (long runs). The 25-cell reference uses the exponential distance as well; by the 1D test it is itself about 2.5 % above its Leveque value.

**Still drop** (Re 0, modeled, mass step, 200 steps from the resolved checkpoint 1e-4), Nu against `off`: +0.03 % (cell, two-point) PASS; +6.1 % (fit, profile conduction), +6.3 % (cell, profile conduction) FAIL. So profile conduction stays off.
Not done: Stefan (periodic directions are refused by the step and the example does not call it), Leveque + laminar at the time of the reference, Re 100 and 1e4.

---
# Session 32 (superseded where it differs)
Files here = changed files of the copy (src/amrmpsolvers and the example's simulation.f90), saved without the debug prints. Rebuild: copy NGA2/src, tools and examples/gas_over_liq_drop to a scratch mirror, overwrite with these, `make NGA_HOME=<mirror>`. Keys: Gas supply, Layer profile, Outer flow fit, Profile conduction (defaults = present code). Spec: design/PROTOTYPE_SPEC.md.
Checks: defaults give bitwise the same fields; continuity 1e-16, vapor and energy 1e-15; 1 and 8 processes identical. 0.72 s per step against 0.27.
Tangential gas speed over the model, 0-30/30-60/60-90/>90 deg: before .59 .36 .46 .33, after 1.01 .96 .96 .93.
Re 1000, 10 cells/D, 200 steps (1e-5 s) from the checkpoint 3.5e-4, cell (30,2,2) left out:
| | Sh at 50/100/150/200 | first gas cells: T_g max, Y_v min at 200 |
|---|---|---|
| off | 16.01 16.01 16.00 15.98 | 374.2 K, > 0 |
| on | 17.05 17.59 17.96 18.16 | 383.6 K, -1.6e-3 |
| on, profile conduction | 18.25 18.96 19.37 19.51 | 377.9 K, -5.5e-4 |
| on, profile conduction, Leveque distance, laminar fit | 14.81 15.52 15.94 16.08 | 378.7 K, -7.3e-4 |
Sh still rises in all three: no conclusion about the acceptance (18.16 +- 5 %) yet. The two d_eff profiles differ by 3.4 in Sh.

## Failure 1: cell (30,2,2), almost no gas, breaks at step 147. Fix 15 did not cure it
Explanation [derived; not traced in the run]: a cell with the end value has yb=(m0 y0+dt*sum_in G y_U)/(m1+dt*sum_out G), G=M*r. If its outflow faces lie close to the plane, r -> 0 there, and with m1 -> 0 the denominator vanishes while gas flows in: yb is unbounded (found: Y of 1e3 to 1e4). A cell that only passes gas on has no layer of its own.
Proposed rule: a cell with the end value gives this value to ALL its outflow faces (r=1). By continuity yb is then a mean of the start value and of the inflowing face values with weights that sum to one, so it stays in their range for any m0, m1. No constant.
## Failure 2: Y_v slightly negative, T_g above the inlet, first gas cells, 22 to 45 deg
The size is that of the 2D test: excess over the outer value 13 % (T_g) and 6 % (Y_v) without, 6 % and 2 % with profile conduction; 2D: up to 12 % and 10 %. So it belongs to the method, not to the code [supported]. Reason: with r < 1 on an outflow face and other ratios on the inflow faces nothing keeps the cell below the outer value. Open; no clipping.
Not done: trace of cell (30,2,2), term-by-term budget of cell (27,1,1), still drop, Stefan, uniform gas.
