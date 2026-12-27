# Chemical rate r_C — design round 1 (2026-12-21)

Status: proposal, nothing in the tex or the repo. Check: `elim.py` (sympy, this folder).

## Constraints (user)
- No saturated interface (film models rejected); heat and mass transfer both at disequilibrium.
- Same route as the thermal rate: resolved flux (plane, barycentre distances), modeled flux (sub-grid layer, d_eff),
  finite MTC with computed rates in the coupled scheme.

## Local interface model (mass analogue of tr_TI)
Per unit interface area A, plane at temperature T_I (no capacity), forces of the framework F^_T=T_l-T_g,
F^_C=mu^_{l|g}-mu^_v, theta=T_I-T_g:
- heat liquid -> plane  q_l = a (T_l - T_I),  a = k_l/d_l
- heat plane -> gas     q_g = b (T_I - T_g),  b = k_g/d_g   (or d_g,eff of tr_deff)
- mass liquid -> gas    mdot = g Phi,  Phi = F^_C + (L/T) theta  (Gibbs difference at the plane temperature)
- plane energy          q_l = q_g + L mdot  (latent heat taken at the plane)
- g = series conductance on Phi: 1/g = 1/g_K + 1/g_D
  - g_D gas-layer diffusion over d_g (resolved) or d_eff with Sc in place of Pr (modeled):
    linear form rho_g D Y_v / ((1-x_v) R_v T d)  (= RC_film per area with k_m = D/d)
  - g_K interface kinetics (Hertz-Knudsen-Schrage), accommodation coefficient sigma:
    linear form (2 sigma/(2-sigma)) p_v / (R_v T sqrt(2 pi R_v T))
- Pure vapour: g_D = infinity, g = g_K. Air-water: g_K/g_D ~ 1e3 at d = 0.1 mm (kinetics negligible).

## Result of eliminating T_I (derived, sympy-checked)
Fluxes (q_l, mdot) = U~_l-dot, m~_l-dot of the framework; with Den = L^2 g/T + a + b:
    r_TT = a (b + L^2 g/T)/Den     r_TC = a L g/Den
    r_CT = a L g/(T Den)           r_CC = g (a+b)/Den
- C R symmetric (Onsager), det(C R) = a b g/(T^3 Den) >= 0: dS/dt >= 0 at every state.
- Entropy production of the local model = framework F^' C R F^ exactly.
- g -> 0: r_TT = ab/(a+b) = h (tr_resolved), r_TC = 0. a -> 0: block diagonal.
- Consequence: R is NOT diagonal once phase change and liquid conduction act together. The cross term moves the latent
  heat to the plane (drawn mostly from the liquid when a >> b); with diagonal R (r_T = A h, r_C = A g) it is taken
  from the gas of the cell (mass leaves at the liquid state).

## Size of the effect (water/air, 300 K, d_l = d_g = 0.1 mm)
- air-water (g ~ g_D): L^2 g/T = 915 W/m2K vs a = 6000, b = 260; r_CC/g = 0.87, r_TT/h = 3.94.
- pure vapour, sigma = 1: L^2 g/T = 1.1e6; r_CC/g = 0.006 (heat-limited), r_TT/h = 24.
  Diagonal R is off by factors, not percent.

## Code consequence
coupled_step passes Rv = [R_M,R_T,R_C] (diagonal) to phi1_step; a T-C block needs phi1_step with a matrix R
(exponential of -R S on the finite set). tau_T/tauC conversions (R = 1/(S_kk tau)) have no meaning for a full block.

## Open decisions (user)
1. Full T-C block from the elimination (thermo.tex rate law: R diagonal -> symmetric C R) vs diagonal r_C only.
2. Far from equilibrium (dry gas, p_v -> 0 makes the linear g_D, g_K -> 0): secant at the start state (Stefan flux
   between Y_v and the vapour content at Phi = 0) or linear.
3. Accommodation sigma: case input, default 1.
4. Verification round CR1 (driver-dev): 1D resolved reference (liquid | air+vapour slab, fine mesh, plane with kinetics)
   vs one coarse interfacial cell with full block and with diagonal R; transient evaporation + wet-bulb steady state.
5. Later: vapour face transfer of the interfacial cell (analogue of B_g) at coarse meshes.

## Outcome of rounds CR1, CR2, CR2b (2026-12-21; results in cr1/, cr2/, cr2b/)
- Block verified: = explicit T_I elimination to 5e-15; dS/dt >= 0; references converged (order 2) and match analytic
  steady states to < 1e-8 K.
- The block's entropy force at the plane, F_C + (L/T)(T_I - T_g), corresponds to isobaric mole-fraction (partial-pressure)
  Fick diffusion. Density-based Fick (CR1/CR2 spec) shifts the slope to L/T - R_v (~6 %) and caused the CR2 check-1
  plateau and the hot-gas floor; with pressure-based Fick (CR2b) the linear limit converges at exponent 1.00.
- CR2b air cases, dx 0.05 mm, alpha 0.5, mass error at 10 s, DIAG / FULL-Tg: A 1.8e-2 / 2.6e-5, B 3.2e-3 / 7.0e-5,
  C 1.8e-2 / 1.1e-5; FULL-Tg order ~2 in dx, DIAG ~1.
- Pure vapour (CR2): condensation E, DIAG off 2.5-6.5 K and 13-65 % in mass, FULL 0.04-0.2 K and 0.04-0.45 %;
  FULL-Tg = FULL-NL there.
- FULL-TI (block at T_I, fixed point) and FULL-NL (nonlinear plane) bring no gain that justifies an iteration in the cell.
