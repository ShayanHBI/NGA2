# Prototype of the gas supply step in a scratch copy of the solver (session 32, 2026-12-24). NOT ready, not in the repository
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
