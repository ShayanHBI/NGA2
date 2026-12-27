# Sphere test: does curvature explain the Re 100 failure? (written before any run, 2026-12-25; do not tune)
**Question.** At Re 100, 10 cells/D (dx/R = 0.2), the supply step lowers the evaporation of the drop (Sh 6.07; 25 cells 6.64). In the flat 2D test at the same dx/ell it raises it. Is curvature the difference?

## Rule (fixed before the run)
E(dx/R) = flux error of the row "step" over 0-90 deg from the front, mean over the 8 positions, gas speed "measured" (Section 4), at the pairs (dx/R, Re) = (0.2, 100), (0.1, 400), (0.05, 1600). These keep dx/ell, since ell/R goes as Re^-1/2; only the curvature on the scale of the cell and of the layer changes.
Loss to the flat limit, linear in dx/R: **loss = (4/3) [E(0.05) - E(0.2)]** in points.
- **SUPPORTED** if loss >= 5. **REFUTED** if loss < 2. In between: undecided.
- **Relevance, separate from the verdict:** the test contains the failure of the drop only if the step at dx/R = 0.2, whole sphere, is 4 to 13 % below the reference. If not, the cause is something the test leaves out, whatever the verdict.
- **Separation control:** 90-180 deg reported apart; it does not enter the verdict.
- The verdict is void if a check of Section 6 fails, or if more than 2 of the 8 positions of a pair that enters the rule are not converged.
- Reported next to the rule, not part of it: loss of every other row (which part carries it), loss with constant gas speeds 0.25, 0.4, 0.65, windows 0-60 and 60-90 deg, dx/ell by window (must agree between the three pairs within 15 % over 0-60 deg; if not, say so).
Caveat known beforehand: Re changes with dx/R, so the separation point moves (it stays behind 90 deg).

## 1. Units and mesh
dx = 1, U = 1, sphere radius R = 5, 10, 20, nu = 2R/Re, D = nu/0.65, plane value 0, far value 1. Ring cells: x index i, r index j, cell [x,x+1] x [j,j+1], axis r = 0 on a mesh line (as in the solver, where the drop centre is on the mesh lines in y and z). Sphere centre at x offsets (k+0.5)/8, k = 0..7. Flow in +x; angle th from the front (the -x side).
All volumes, areas and fluxes per 2 pi: weight r.

## 2. Reference
Steady axisymmetric Navier-Stokes, stream function and vorticity on a body-fitted (ln r, th) grid, Newton, continuation in Re; then the steady scalar on the same grid, conservative. Re 0 (conduction only), 100, 400, 1600. Outer radius at least 40 R with free stream and value 1. Smooth interpolation (cubic spline) of the Stokes stream function psi and of the scalar.

## 3. Coarse geometry
Sphere cut exactly: gas of a cell = part with r > rc(x), rc = sqrt(R^2-(x-xs)^2); integrals over x split where rc crosses the cell. Per cell: ring volume V, plane area (gas fraction f, barycentre xb; not ring weighted, as in a 3D cell), exact arc in the cell with its end angles, exact plane flux of the arc from the reference.
Plane of an interfacial cell: normal along the chord of the arc (gas side), position such that the plane cuts off the same gas area. d_g = distance of xb from it, xI = projection of the cell centre, area AI = length of the plane segment times its mean r.
Faces: wet part w, ring area, exact flux = difference of psi (psi = 0 inside).

## 4. Coarse flow ("solver" fluxes)
As ../oblique/oblique.py class NS (staggered, WENO weights of the solver, unknown faces between pure gas cells), with the ring terms. Region: gas cells with 0 < distance < H = 10 from the surface; exact velocities on all other faces; one pressure pinned.
Faces of interfacial cells: flux = difference of b(th_node) psi_exact(node). b = 0.25, 0.4, 0.65, and "measured": 0.65 / 0.38 / 0.32 / 0.24 at 15 / 45 / 75 / 105 deg (linear in between, constant beyond; values of the Re 100 drop, ../solver_copy/RESULTS.md).

## 5. Step, as in ../solver_copy (settings of the user: Leveque distance, laminar fit)
Use the solver's own routines (gas_supply_tools.f90, heat_rate_tools.f90) compiled into a Python module: gs_fit, gs_surf, gs_Umod, gs_ramp, gs_two_values, gs_ratio2, gs_cond, gs_G, lr_inv_ell, lr_L.
- Fit: candidate faces between pure gas cells, copied in azimuth (spacing about 1) to get the 3D sample set; kappa = 2/R, ul = 0. 1/ell = lr_inv_ell(max(trL,0), |Us|, nu, 0.65, lr_L(kappa,1,3), 3). d_eff = ell gs_G(2 d_g/ell); without a fit d_eff = d_g.
- Missing flow: in steady axisymmetric flow the strip value is the Stokes stream function of the solver fluxes, so the node value of the correction is ramp(eta) [r Umod - psi_solver], Umod = weighted mean over fitted cells within an arc of 2.5; face correction = difference of the node values; 0 on dry nodes.
- Face values: bounded value (two values: cell, and gas at 2.5 to 3.5), gs_ratio2 on the faces of interfacial and first gas cells, low-gas rule with Courant number 0.035 as in ../thick. Two-point conduction. Steady state by ../bounded/bval.py solve.
"Exact" variants: ell from the local exact flux (ell = D/flux density), face values from the reference (flux weighted).

Rows: solver (step off, fitted ell) | step | step, exact ell | step, exact face values | exact flux, modeled values | exact flux, exact values | exact flux, WENO | step, profile conduction (gs_cond). "Exact flux" rows use the exact ell.
Per row, window (0-60, 60-90, 0-90, 90-180, 0-180 deg) and pair: flux error (sum over the cells of the plane flux over the exact flux of their arcs, minus 1), error of the scalar in the interfacial cells, largest |error| over positions, not converged.

## 6. Checks before any result is read
1. Reference: Sh(Re 0) = 2/(1-R/r_out) within 0.2 %; Cd(100) = 1.09 +- 0.02; separation angle at Re 100 126 to 128 deg from the front; Sh(100) 6.5 to 7.3; grid halved: Sh within 0.5 % at every Re.
2. Geometry: sum of V, AI, exact arc fluxes against the sphere (volume and arc flux to 1e-6, AI within 1 %); exact fluxes divergence free to round-off in every cell.
3. Coarse flow: net flux of every region cell to 1e-8; b = 1 with exact interfacial faces: report the error of the plane flux against the row "exact flux, WENO".
4. Correction: net flux of every cell unchanged to round-off.
5. Still sphere (psi = 0, d_eff = d_g): Sh against the reference of Re 0; report.
6. Flat control: same code without ring weights, kappa = 0, plane and flows of ../thick (plate and stagnation, dx/ell = 0.66, 6 angles, 4 positions, b = 0.25, 2D fit and 2D ell formula): rows solver, step, exact flux with exact values within 1 point of the angle means of ../thick/results.txt.
7. H = 14 instead of 10 at dx/R = 0.2: E changes by less than 0.5 point.

## Amendment (2026-12-25, after the reference was solved, before any coarse sphere result was seen)
The caveat above is wrong: the reference at Re 1600 separates at 86.9 deg (Re 100: 126.8, Re 400: 106.3), so the 0-90 deg window of the pair (0.05, 1600) holds a little separated flow. The rule and its window stay. Added condition: the same loss is computed over 0-60 deg, where all three flows are attached; if it falls in a different class (>= 5, < 2, between) than 0-90 deg, the verdict is **undecided**.
