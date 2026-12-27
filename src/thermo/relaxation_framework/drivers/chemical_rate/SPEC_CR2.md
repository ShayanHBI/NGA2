# SPEC_CR2 — round 2: hot-gas mass floor diagnosis + pure-vapour cases

Builds on SPEC_CR1.md and cr1/ (same model, constants, outputs, tolerances unless stated). Python, scratch dir given by the
lead. Do not interpret which variant is better; report numbers.

## Part 1. Closure variants in the coarse interfacial cell (cases A, B, C of CR1, sigma=1, all dx and alpha)
- DIAG, FULL-Tg: as in CR1 (FULL-Tg = CR1 FULL).
- FULL-NL (diagnostic, not a rate form): fluxes from the NONLINEAR plane problem of the coarse cell, unknowns T_I, rho_vI:
    q_l = a (T_l - T_I),  q_g = b (T_I - T_g),  q_l = q_g + L mdot,
    mdot = (D/d_g)(rho_vI - rho_v)                        (diffusion over d_g, gas part of the cell)
    mdot = beta (p_sat(T_I) - rho_vI R_v T_I)/sqrt(2 pi R_v T_I)   (kinetics at the plane)
  q = q_l (heat given by the liquid), mdot; energy bookkeeping as in CR1 (gas gains q + mdot h_l(T_l)).
  Solve: eliminate rho_vI (linear in it), scalar root in T_I (bracket [min(T_l,T_g)-50, max(T_l,T_g)+50]).
- FULL-TI: the FULL block with every temperature in it at T_I instead of T_g: L^2 g/T_I, r_CT = a L g/(T_I Den),
  secants g_D = D(rho_sat(T_I) - rho_v)/(d_g Phi_I), g_K = beta(p_sat(T_I) - p_vg)/(sqrt(2 pi R_v T_I) Phi_I) with
  p_vg = rho_v R_v T_I and Phi_I = R_v T_I ln(p_sat(T_I)/p_vg) (linear forms when |Phi_I| < 1e-8 R_v T_I); T_I from the
  linear elimination of DESIGN_CR1.md, iterated to |dT_I| < 1e-10 K (fixed point, max 50 iterations; report the max
  iteration count and any non-convergence). The forces stay the framework's F_T = T_l - T_g, F_C at T_g.
- Linearization diagnostic: along every FULL-Tg run of case A and B, at each output time, the relative difference of
  (q, mdot) between FULL-Tg and FULL-NL evaluated at the same coarse state; report its max over time per run.

## Part 2. Pure-vapour cases (no air)
Model: gas = pure vapour at p0 = p_sat(300 K) = 3537 Pa, CONSTANT vapour density rho_v0 = p0/(R_v*300) (stated
simplification, same in both models), c_pv = c_l (L constant as in CR1), k_v = 0.0196. Plane fixed; Stefan flow
u = mdot/rho_v0 uniform in the gas (positive = away from the liquid).
- Gas energy: rho_v0 c_pv (T_t + u T_x) = k_v T_xx; energy flux rho_v0 u h_v(T) - k_v T_x; first-order upwind for
  advection (same scheme in reference and coarse). x = H_g: Dirichlet T_inf (inflow when u<0, outflow when u>0).
- Reference plane: q_l = q_g + L mdot, mdot = beta (p_sat(T_I) - p0)/sqrt(2 pi R_v T_I); scalar root in T_I.
- Coarse cell: F_C = R_v T_g ln(p_sat(T_g)/p0); g = g_K secant (g_D = infinity); b = k_v/d_g; the cell gas part gets
  mdot with h_l(T_l) and sends u rho_v0 h_v through its gas face; variants DIAG, FULL-Tg, FULL-NL (no diffusion
  equation: p_vI = p0), FULL-TI (p_vg = p0).
- Cases: D (evaporation into superheated vapour): liquid 300 K, gas and T_inf 320 K; sigma = 1 and 0.04.
         E (condensation on subcooled liquid): liquid 290 K, gas and T_inf 300 K; sigma = 1.
- Same dx, alpha, t_end, output times as CR1; reference mesh study N = 500, 1000, 2000 per mm (+ coarser trio).

## Acceptance checks (PASS/FAIL with numbers)
1. FULL-NL -> FULL-Tg in the linear limit: 100 random states scaled so that |T_l - T_g|, |T_I - T_g| and
   |F_C|/(R_v T) are eps = 1e-3 and 1e-4 about a common T; relative flux difference scales as eps (observed exponent
   in [0.9, 1.1]) and is below 1e-2 at eps = 1e-4.
2. FULL-TI fixed point converges at every RHS call of every run (report max iterations).
3. Case D reference steady state vs analytic (extend t_end until steady): liquid uniform at T_I, steady advection-
   diffusion profile in the gas with Dirichlet T_inf at H_g, plane: q_l = 0, so -k_v T_x(0+) = -L mdot plus the
   enthalpy terms of the flux form used, kinetics for mdot; scalar root in T_I. Agreement 1e-4 K on the finest mesh.
4. Conservation drift as in CR1 (energy, and vapour mass including the outflow/inflow at H_g).
5. Reference mesh convergence: m(10 s) change < 0.1 % between the two finest meshes, all cases.

## Outputs
results_cr2.txt: header (model, departures), checks, mesh study, and per case a table over (dx, alpha) with, for DIAG,
FULL-Tg, FULL-NL, FULL-TI: max_t |<T_l> - ref| (K), m relative error at 0.1, 1, 10, 40 s; observed orders in dx
(least squares over 4 dx and the 0.1 -> 0.05 slope). Linearization diagnostic table (Part 1). notes_cr2.txt: problems,
departures, timing. One CSV per run in runs/.
