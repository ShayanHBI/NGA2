# Sphere test: does curvature explain the Re 100 failure? (plan, 2026-12-25; nothing built or run yet)
**Question.** At Re 100, 10 cells/D, the supply step LOWERS the evaporation by about 2 % (Sh 6.07; 25 cells 6.64); in the flat 2D test at the same dx/ell it RAISES it (plate +5, stagnation +22 points, ../thick/RESULTS.md). Is curvature the difference?
**Why suspected [hypothesis].** ell is the flat-layer formula (lr_inv_ell in heat_rate_tools.f90): infinite layer without flow, where a sphere has Sh = 2. Area mean of D/ell: 5.56 at Re 100 (25-cell Sh 6.64), 16.63 at Re 1000 (17.50). The face values and the profile conduction use flat profiles too.
**Against it, to keep in mind.** d_g is mostly smaller than ell, so ell sets only part of the conductance; the bounded value takes its thickness from two gas values, which contain the curvature partly; the still drop is unchanged by the step (+0.03 %), but there is no flow there.

## Before any run: write SPEC.md with the rule (as in ../thick/SPEC.md), then do not tune
1. **Reference.** Steady axisymmetric flow and scalar around a sphere on a fine body-fitted grid (r, theta), Re 100, Pr/Sc = 0.65, plane value 0, outer value 1. Checks: Sh = 2 at Re 0; Sh at Re 100 near 7 (Ranz-Marshall 7.06 with the Sc of the runs; the 25-cell run has 6.64); drag about 1.09; grid halved.
2. **Method on a coarse mesh**, dx/R = 0.2, several positions of the sphere relative to the mesh, parts switched one at a time as in ../thick/thick.py: solver alone (gas of the interfacial cells slowed to 0.25 to 0.65), step, step with exact values, exact flux with modeled values, exact flux with exact values, step with profile conduction.
   Cheapest form first: an (x, r) mesh of ring cells, base ../modflux/modflux.py (faces and volumes get the factor r; the strip of the missing flow is axisymmetric). If that is too much rewriting, use the solver copy itself.
3. **Flat control.** The same code with a large radius (dx/R -> 0) must repeat the flat result of ../thick within 1 point. This isolates curvature.
4. **Separation control.** Report 0-90 deg and 90-180 deg separately: if the loss sits only behind the separation, it is not curvature.
Proposed rule (fix it in SPEC.md): SUPPORTED if the step loses at least 5 points of flux over 0-90 deg from dx/R -> 0 to dx/R = 0.2 at the same dx/ell. REFUTED if less than 2. In between: undecided.
**Other candidates if refuted:** separated rear; 3D strip (../missflow); evaporation outflow; unsteady flow; the 25-cell reference itself (resolved layer, no supply step: Leveque + modeled at 25 cells not run at Re 100).

## Measured facts to use (../solver_copy/RESULTS.md, top)
- dx/ell on the Re 100 drop: 0.97 / 0.86 / 0.64 / 0.47 / 0.22 (0-30 / 30-60 / 60-90 / 90-120 / 120-180 deg). Gas speed over the 25-cell run in the interfacial cells: 0.65 / 0.38 / 0.32 / 0.24 / reversed.
- Same gas, vapor carried off by the gas flow, Sh units: solver 2.02, step 0.69 (Re 1000: 9.17, 12.66).
- 1-Y_v/Y_s against the filtered 25-cell run: +29 / +16 / -7 / -6 %. Front too dry, sides too moist.
- Do NOT use the split of the 25-cell field into diffusion and flow (it does not close).
- Checkpoints of both 10-cell runs: ../solver_copy/runs/{Re100,full_lev_fixed}/restart (2.0e-4, 2.42e-4 s, for short foreground restarts; at the root each folder also has the input).
