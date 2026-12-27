# SPEC_CR1 — 1D slab test of the chemical-rate closure (full T-C block vs diagonal R)

Design: DESIGN_CR1.md (this folder). Language: Python 3 (numpy, scipy), `source ~/venv/combustion/bin/activate`.
Work in the scratch dir given by the lead (the Bash sandbox cannot write in ~/Desktop); the lead copies results here.

## 1. Model (identical simplifications in reference and coarse model; state them in the output header)
1D, unit area, isobaric, fixed plane position x = 0 (liquid x<0, gas x>0), no interface motion, no Stefan flow,
dilute Fick diffusion, constant properties, constant air density, liquid mass and volume fixed (mass loss ignored in
the liquid geometry and energy per volume).
Constants: T0=300 K, rho_l=997, c_l=4180, k_l=0.6, rho_a=1.177, c_pa=1005, k_g=0.026, D=2.5e-5, R_v=461.5,
L=2.44e6 (constant), c_pv=c_l (so L is constant and consistent with Clausius-Clapeyron below),
p_sat(T)=p0*exp(L/R_v*(1/T0-1/T)), p0=3537 Pa, rho_sat(T)=p_sat(T)/(R_v T).
Enthalpies (reference T0): h_l(T)=c_l(T-T0), h_v(T)=L+c_l(T-T0).
Gas state per volume: rho_v and E_g = rho_a c_pa (T-T0) + rho_v h_v(T)  ->  T from (E_g, rho_v) in closed form.
Kinetics (Hertz-Knudsen-Schrage): mdot = beta (p_sat(T_I)-p_vI)/sqrt(2 pi R_v T_I), beta = 2 sigma/(2-sigma).

## 2. Reference (resolved, sharp plane)
- Liquid: rho_l c_l T_t = k_l T_xx on (-H_l, 0); x=-H_l adiabatic.
- Gas on (0, H_g): rho_v,t = D rho_v,xx;  E_g,t = d/dx[ k_g T_x + h_v(T) D rho_v,x ];
  x=H_g Dirichlet T=T_inf, rho_v=rho_v,inf.
- Plane: one temperature T_I (continuous), gas-side vapour density rho_vI (p_vI = rho_vI R_v T_I);
  vapour: -D rho_v,x(0+) = mdot (kinetic law above); energy: q_l = q_g + L mdot with
  q_l = -k_l T_x(0-), q_g = -k_g T_x(0+). Solve T_I, rho_vI by Newton each RHS call (2x2), or carry them as
  algebraic unknowns (DAE); either is fine.
- FV method of lines, uniform cells, plane on a face, one-sided half-cell gradients at the plane;
  scipy solve_ivp BDF, rtol 1e-8, atol scaled per variable.
- Mesh study: N, 2N, 4N cells per mm (start N=500). Report Richardson order and the error of the finest.

## 3. Coarse model (the closure under test)
- Uniform mesh dx; the cell containing x=0 is the interfacial cell with liquid fraction alpha (plane at x=0, cell
  spans [-alpha dx, (1-alpha) dx]). Nl pure liquid cells to the left, Ng pure gas cells to the right; the reference
  for this mesh uses the same H_l = (Nl+alpha) dx, H_g = (Ng+1-alpha) dx.
- Pure cells: same FV fluxes as the reference (conduction, vapour diffusion, h_v D rho_v,x enthalpy flux).
- Interfacial cell unknowns: T_l (liquid part, length alpha dx), E_g and rho_v (gas part, length (1-alpha) dx).
  Face fluxes: liquid part <-> first liquid neighbour over distance dx/2 + alpha dx/2; gas part <-> first gas
  neighbour over (1-alpha) dx/2 + dx/2 (conduction, diffusion, enthalpy flux).
- Interface exchange, framework convention: q (heat given by the liquid) and mdot (evaporation), mass leaving at the
  liquid state: liquid loses q; gas gains q + mdot h_l(T_l) and rho_v gains mdot/((1-alpha) dx).
  Forces at the cell state: F_T = T_l - T_g, F_C = R_v T_g ln(p_sat(T_g)/p_v).
  Conductances: a = k_l/d_l, b = k_g/d_g, d_l = alpha dx/2, d_g = (1-alpha) dx/2;
  g_D = D (rho_sat(T_g) - rho_v)/(d_g F_C), g_K = beta (p_sat(T_g) - p_v)/(sqrt(2 pi R_v T_g) F_C) (secants,
  limits rho_sat/(R_v T)... as F_C -> 0: use the linear forms D rho_v/(R_v T_g d_g) and
  beta p_v/(R_v T_g sqrt(2 pi R_v T_g)) when |F_C| < 1e-8 R_v T_g); 1/g = 1/g_D + 1/g_K.
  Den = L^2 g/T_g + a + b.
  * FULL:  q = [a(b+L^2 g/T_g) F_T + a L g F_C]/Den,  mdot = [a L g F_T + g T_g (a+b) F_C]/(T_g Den)
           (i.e. r_TT, r_TC, r_CT, r_CC of DESIGN_CR1.md).
  * DIAG:  q = a b/(a+b) F_T,  mdot = g F_C.
  Rates are re-evaluated at every RHS call (continuous time; the test is the closure, not the frozen step).
- Same integrator and tolerances as the reference.

## 4. Cases
- A (evaporative cooling): all at 300 K, rho_v everywhere and at x=H_g = 0.2 rho_sat(300); T_inf = 300.
- B (hot gas): liquid 300 K, gas and T_inf 350 K, rho_v = rho_v,inf = 0.2 rho_sat(300).
- C (condensation): liquid 290 K, gas and T_inf 310 K, rho_v = rho_v,inf = 0.8 rho_sat(310).
- sigma = 1 for all; case A also sigma = 0.04.
- Coarse meshes: dx in {0.5, 0.25, 0.1, 0.05} mm, alpha in {0.25, 0.5, 0.75}; Nl, Ng so that H_l ~ 1 mm, H_g ~ 2 mm.
- t_end = 40 s; outputs at 60 log-spaced times from 1e-4 s plus t_end.

## 5. Outputs (results_cr1.txt; one CSV per run for the lead to plot)
Per run: liquid mean temperature <T_l>(t), cumulative evaporated mass m(t) = int mdot dt (reference: at the plane;
coarse: interface exchange), total energy and total vapour+liquid-mass drift.
Table per case: for each (dx, alpha): max over t of |<T_l> - ref| (K), relative error of m at t = 0.1, 1, 10, 40 s,
steady T_l at t_end vs reference, for FULL and DIAG; observed order in dx for each closure.

## 6. Acceptance checks (report PASS/FAIL with numbers)
1. FULL fluxes = explicit elimination: solve the plane problem of DESIGN_CR1.md (q_l = a(T_l-T_I),
   q_g = b(T_I-T_g), mdot = g Phi, Phi = F_C + L/T_g (T_I-T_g), q_l = q_g + L mdot) for T_I by a linear solve at
   100 random states and compare q, mdot: relative 1e-12.
2. Entropy production of FULL >= 0 at those states: q F_T/(T_l T_g) + mdot F_C/T_g >= 0.
3. Reference steady state at t_end (case A, sigma=1) vs the analytic steady state: liquid uniform at T_I,
   gas linear: k_g (T_inf - T_I)/H_g = L D (rho_vI - rho_v,inf)/H_g (+ enthalpy-flux term, include it), kinetics
   gives rho_vI from mdot; scalar root in T_I. Agreement 1e-4 K on the finest mesh (if t_end is not steady,
   extend t_end and say so).
4. Energy and mass conservation: drift / initial-energy-scale below 1e-7 in all runs (Dirichlet boundary fluxes
   accounted for).
5. Reference mesh convergence: m(t=10 s) changes < 0.1 % between the two finest meshes.
Do not interpret which closure is better; report the numbers.
