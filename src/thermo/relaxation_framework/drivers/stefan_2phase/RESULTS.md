# Case 2: 1D Stefan (Neumann) problem with a conducting liquid, pure vapor (resolved mode)
Session 41, 2026-12-26. Since then in the repository as examples/stefan_cond_liq (uncommitted; same source, case names without the prefix st2_) and in the tex, sec_val_stefan_cond.

## 1. Problem and assumptions
Wall at x = x_w held at T_w, pure vapor in x_w < x < s(t), liquid in x > s(t), far liquid at T_l,inf. Layer thickness zero at t = 0.
- A1 one dimension, low Mach number: p uniform in the energy equations and in the EOS densities; no viscosity, no curvature, vapor at rest at the wall.
- A2 Fourier conduction in both phases, k_v, k_l, cp_v, cp_l constant.
- A3 h = cp T + q at constant p in both phases: exact for the ideal gas and for the stiffened gas (b = 0).
- A4 interface in phase equilibrium at the uniform pressure, no temperature jump: T_v = T_l = T_I = T_sat(p). In the solver: accommodation coefficient 1.999.
- A5 kinetic energy, viscous work and recoil, mdot^2 (1/rho_v - 1/rho_l), neglected at the interface (as tex eq. jump).
- A6 no nucleation: the liquid may be superheated, the vapor next to a cold liquid stays vapor.
- C1 (conventional reference only) constant densities rho_v = rho_v(p,T_I), rho_l = rho_l(p,T_I).
h_lv enters only at T_I, so cp_l = cp_v is NOT needed for the solution (the lead of session 40 asked for it); it only removes the T-dependence of h_v - h_l inside a cell. Kept as a convenience.

## 2. Equations [derived]
Each phase: rho_t + (rho u)_x = 0;  rho cp (T_t + u T_x) = k T_xx.
Interface, mdot > 0 for evaporation:
- (I1) mdot = rho_v (s' - u_v) = rho_l (s' - u_l)
- (I2) mdot h_lv(T_I) = -k_v T_x|v + k_l T_x|l      (heat arriving from the vapor side plus heat arriving from the liquid side)
- (I3) T_v = T_l = T_I,  g_l(p,T_I) = g_v(p,T_I)
Wall: u_v = 0, T = T_w. Far liquid: T -> T_l,inf.

## 3. Conventional solution, constant densities [derived]
Constant rho_v and a wall give u_v = 0. (I1): mdot = rho_v s', u_l = (1 - r) s', r = rho_v/rho_l, uniform in the liquid.
With xi = x - x_w - (1 - r)(s - x_w), T_t + u_l T_x = alpha_l T_xx becomes T_t = alpha_l T_xi xi. With X = x - x_w, s = x_w + 2 lambda sqrt(alpha_v t):
- vapor: T = T_w - (T_w - T_I) erf(X/(2 sqrt(alpha_v t)))/erf(lambda)
- liquid: T = T_inf + (T_I - T_inf) erfc(z_l)/erfc(lambda_l), z_l = xi/(2 sqrt(alpha_l t)), lambda_l = r lambda sqrt(alpha_v/alpha_l)
- (I2): rho_v h_lv lambda sqrt(alpha_v) = k_v (T_w - T_I) exp(-lambda^2)/(sqrt(pi alpha_v) erf lambda) + k_l (T_inf - T_I) exp(-lambda_l^2)/(sqrt(pi alpha_l) erfc lambda_l)
The leads of the handoff are confirmed. lambda > 0 for a cold liquid too: the layer starts from zero thickness, the wall must supply more than the liquid takes.

## 4. EOS density in both phases, on top of the conventional one [derived]
eta = X/(2 sqrt(a0 t)), a0 = k_v/(rho0 cp_v), rho0 = rho_v(p,T_I), u = sqrt(a0/t) U(eta), m = rho (eta - U)/rho0. Continuity gives m' = rho/rho0 in each phase,
(I1) gives m continuous across the interface, m(lambda) = m_I, mdot = rho0 m_I sqrt(a0/t).
- vapor: T'' = -2 m T', m(0) = 0, T(0) = T_w, T(lambda) = T_I
- liquid: T'' = -2 A m T', A = cp_l k_v/(cp_v k_l), T(lambda) = T_I, T(inf) = T_l,inf
- (I2): 2 k_v (h_lv/cp_v) m_I = -k_v T'_v + k_l T'_l
Two unknowns (lambda, T' at the wall), two conditions (T_I at lambda, T_l,inf). With rho = const it is Section 3.
Liquid pressure (momentum, interface at p): rho Du/Dt = -p_x gives p(eta) - p = (a0/t) int_lambda^eta rho [U + (eta - U) U'] d eta. It is of order 40 Pa and set at the open end, as in case 1.

## 5. Heat of the two sides from the runs [derived]
With constant cp and p, per unit area since t0:
- vapor side: Q_v = Q_wall - Delta int rho_v cp_v (T - T_I) dx      (vapor enters at T_I, carries nothing)
- liquid side: Q_l = -Delta int rho_l cp_l (T - T_l,inf) dx - M cp_l (T_I - T_l,inf)      (M evaporated mass, leaves at T_I; the outflow at T_l,inf carries nothing)
- (I2) in time: M h_lv = Q_v + Q_l
Valid for uniform constant p. With pressure waves the sums also carry -Delta int (p - p0) dx [measured in the 40-step test: 3.89e-2 against 3.90e-2 J/m2]; at the end of the runs Q_v + Q_l closes on M h_lv within 0.07 %.

## 6. Fluid and case (fictitious, chosen by its groups)
Real water cannot be used: k_l rho_l/(k_v rho_v) is so large that a few tenths of a kelvin in the liquid outweigh the wall, and the layers have very different thickness.
Vapor of case 1: R = 40, cp = 2000, h_lv = 1e5, k_v = 1, p = p_sat(500 K) = 1e5, rho_v = 5, alpha_v = 1e-4. Liquid: cp_l = 2000, c_l = 200, rho_l = 50, k_l = 5.
- rho_l/rho_v = 10 keeps the two heat flows comparable for +-3 K in the liquid, 30 times the change of T_sat for 100 Pa (dT_sat/dp = 9e-4 K/Pa), and makes the liquid motion visible (lambda_l = 0.08 to 0.11).
- alpha_l = alpha_v/2: liquid layer 2 sqrt(alpha_l t) = 0.35 to 0.71 mm.
- wall +60 K, h_lv/cp = 50 K. Hot: far liquid +3 K, gives 35 % of the latent heat. Cold: -3 K, takes 47 %, the wall side gives 147 %.
Start when 2 sqrt(alpha_v t) = 0.5 mm (t0 = 0.625 ms), end at 4 t0 = 2.5 ms. Domain 4 mm: far end 4.6 (hot) and 4.9 (cold) liquid layers from the interface at the end, erfc about 1e-10 or less.
At the start (nx64 / nx128) vapor layer 4.7 / 9.4 cells (cold), 6.4 / 12.8 (hot), liquid layer 5.7 / 11.3 cells. The interface crosses 4.7 to 12.9 cells. x_w = centre of the first cell, held at T_w, as in examples/stefan.
Initial state and open end: EOS-density solution, with the liquid pressure of Section 4 (hot 41 Pa, cold 32 Pa at 4 mm). Nucleation thresholds as in examples/stefan. Inputs: case/.

| | lambda conv | lambda EOS | m_I EOS (conv = lambda conv) | T'_v(I) | T'_l(I) |
|---|---|---|---|---|---|
| hot | 0.777543 | 0.802298 | 0.761822 | -49.28857 | 5.378734 |
| cold | 0.573841 | 0.588294 | 0.557246 | -81.85619 | -5.226313 |

## 7. Check of the solution before any solver run [verified] (stefan_check.f90, `make run`, stefan_check.out)
With the solver's EOS objects and get_psat; stefan_ref.f90 is the module the case uses. Both cases, both solutions, differences at two steps (error falls 13 to 16 times):
- mass and energy in vapor and liquid at most 4.4e-7 of the largest term; I1 1.4e-9; I2 6.8e-7; momentum 6.9e-9; I3: g_l - g_v 5e-14 R_v T_I, p_sat(500 K) = 1e5 to 6e-14.
- integral balances of Section 5 over t0 to 4 t0: 3e-12. Independent Python solution (design.py): all constants to 8e-12.
- error of constant densities: vapor up to 10.7 %, liquid 0.6 %.

## 8. Results [measured] (errors.py, errors.out, stefan_2phase.pdf; 2 ranks, nx64 2 min, nx128 6 min)
Error at 2.5 ms, in %, EOS-density reference / conventional reference. Heat = accumulated since t0 (Section 5); T = rms over the pure cells, vapor in % of 60 K, liquid (three layers) in % of 3 K.

| run | displacement | mass | heat from vapor | heat from liquid | wall heat | T_v | T_l |
|---|---|---|---|---|---|---|---|
| hot nx64 | +0.46 / +3.66 | +0.47 / -1.57 | -0.32 / -3.23 | +1.92 / +1.58 | -0.22 / -3.62 | 0.06 / 1.70 | 0.45 / 2.25 |
| hot nx128 | +0.14 / +3.33 | +0.16 / -1.86 | -0.07 / -2.99 | +0.58 / +0.25 | -0.06 / -3.47 | 0.01 / 1.63 | 0.14 / 1.99 |
| cold nx64 | -0.75 / +1.75 | -0.73 / -3.60 | +0.75 / -1.30 | +3.78 / +3.63 | +0.21 / -2.59 | 0.18 / 1.18 | 0.49 / 1.56 |
| cold nx128 | -0.18 / +2.33 | -0.16 / -3.04 | +0.21 / -1.83 | +1.01 / +0.86 | +0.06 / -2.72 | 0.05 / 1.35 | 0.13 / 1.19 |

- **Both liquid temperatures work**, no failed and no held step. No cell was traced.
- Against the EOS-density reference the end errors fall 2.9 to 4.6 times from nx64 to nx128. Two grids: no order of accuracy claimed. The difference to the conventional reference does not fall: it is the error of the constant densities.
- In both cases the liquid exchanges too much heat (cold: takes too much, hot: gives too much). This carries the mass error: cold too little, hot too much evaporation.
- Fluxes over 12 equal time windows, EOS reference, nx128: mass within 0.7 % (first window of cold -2.3 %), vapor side within 0.7 %, liquid side within 3.3 % (first window of cold +4.0 %). nx64: mass up to 6.8 %, vapor 1.8 %, liquid 20 % (cold), 11 % (hot).
- Fluxes at one instant from a parabola through T_I = 500 K and the two nearest pure cells: nx128 vapor within 1.1 %, liquid +4 to -0.8 % (hot), -6 to -8.5 % (cold). Less reliable for the liquid: 100 Pa shift T_I by 0.09 K, 3 % of the 3 K. Not used as the measure.

## 9. At the face crossings (known, not investigated)
- Pressure at the interface within +-290 Pa (0.3 % of p). No pulse as in the condensation of case 1. Largest values just after a crossing, except in cold nx128, where it is at the start.
- Cells emptied of liquid by complete evaporation: 1789, 1596 (hot nx64, nx128), 458, 126 (cold), counted over cells and steps; emptied of gas: 10 (cold nx128). Two mixed cells per row for a time after a crossing.
- VF stops being uniform in y, in the hot case growing with refinement: 2.1e-2 (nx64) and 0.14 of a cell (nx128) at the end. Cold: 1.1e-2 and 3.8e-3 at most. Same as in case 1 (4.6e-2). A longer or finer hot run may suffer.

## 10. Input: examples/stefan_cond_liq/input = hot, nx128 (agreed). Cold: `Far liquid superheat : -3`. Same settings as the runs, except the checkpoint period; the first 100 steps equal the hot nx128 run.

## 11. Rebuild
Mirror <M> as in SPEC.md part C; examples/stefan_2phase = examples/stefan with src/ from case/ plus stefan_ref.f90; `make -j8 NGA_HOME=<M>`; `mpiexec -n 2 ./nga2... -i input_hot_nx128`; `python errors.py runs/monitor`; `python plot_stefan2.py`.
