# Case 1: 1D evaporation into air, condensation from humid air (resolved mode)
Session 40, 2026-12-26. Since then in the repository as examples/evap_1d (uncommitted; same results as case/, names cleaned, profiles written to monitor/) and in the tex, sec_val_evap1d.

## 1. Problem and assumptions
Gas on the left (x < s(t)), pure liquid on the right, planar interface at s(t). Far gas at x -> -inf at rest, T_inf, Y_inf.
- A1 one dimension, low Mach number: p uniform and constant, in the gas and in the liquid. No viscosity, no curvature.
- A2 gas of vapor and air, Fourier q = -k dT/dx, Fick j_v = -rho D dY/dx (diffusion in Y_v), k and rho*D constant. No Soret or Dufour effect.
- A3 cp_v = cp_a = cp constant. The interdiffusion enthalpy j_v (h_v - h_a) then carries only the constant q_v - q_a and drops out of the temperature equation.
- A4 the liquid does not conduct (k_l = 0) and is uniform at T_l = T_I. T_I is therefore an unknown of the solution, the wet-bulb temperature, fixed by T_inf and Y_inf. A liquid at another temperature would add its sensible heat cp_l (T_I - T_l) to the latent heat; a conducting liquid is case 2.
- A5 the liquid takes up no air; the interface is impermeable to air.
- A6 interface in phase equilibrium, no temperature jump: accommodation coefficient -> 2 in the solver (1.999).
- A7 kinetic energy and viscous work neglected in the interface energy balance (as in tex eq. jump).
- C1 (conventional reference only) constant gas density rho_0 = rho_g(p, T_I, Y_I).

## 2. Equations [derived]
Gas:  rho_t + (rho u)_x = 0;  rho cp (T_t + u T_x) = k T_xx;  rho (Y_t + u Y_x) = rho D Y_xx.
Interface, mdot > 0 for evaporation:
- (I1) mass            mdot = rho_I (s' - u_I) = rho_l (s' - u_l)
- (I2) air             mdot (1 - Y_I) = rho D Y_x|_s              (the Stefan flow is contained in mdot Y_I)
- (I3) energy          mdot [h_v(T_I) - h_l(p,T_I)] = -k T_x|_s   (the vapor leaves the plane at T_I, k_l = 0)
- (I4) equilibrium     g_l(p, T_I) = g_v(p x_v(Y_I), T_I)          (solver: liquid at the gas pressure)
- (I4') conventional   p x_v(Y_I) = p_sat(T_I)                     (saturation of the pure substance; differs by the Poynting factor)

## 3. Conventional solution: constant density [derived]
Constant rho and gas at rest at infinity give u = 0 in the whole gas: the interface moves into the liquid and leaves gas at rest behind.
eta = (x - X0)/(2 sqrt(alpha t)), alpha = k/(rho_0 cp), Le = alpha/D, s = X0 + 2 lambda sqrt(alpha t), lambda_v = lambda sqrt(Le).
- T = T_inf + (T_I - T_inf) (1 + erf eta)/(1 + erf lambda),   Y = Y_inf + (Y_I - Y_inf) (1 + erf(sqrt(Le) eta))/(1 + erf lambda_v)
- mdot = rho_0 lambda sqrt(alpha/t),   u_l = (1 - rho_0/rho_l) s'
- with f(z) = sqrt(pi) z exp(z^2) (1 + erf z):   f(lambda_v) = (Y_I - Y_inf)/(1 - Y_I) = B,   f(lambda) = cp (T_inf - T_I)/L
Condensation: B < 0 gives lambda < 0, the interface moves into the gas. f is monotone for z > z_m, f(z) -> -1 as z -> -inf, and B > -1 for every Y_inf < 1,
so there is exactly one solution for each sign; nothing else in the derivation uses the sign of mdot.

**Consequence for condensation with k_l = 0:** the latent heat can only go into the gas, so T_inf < T_I while Y_inf > Y_I. The far gas is necessarily supersaturated:
p_v,inf > p_v,I = p_sat(T_I) > p_sat(T_inf). It is a valid solution only without nucleation in the gas, which the solver settings ensure. Humid air that is not
supersaturated condenses only on a liquid that takes the heat (k_l > 0, case 2).

## 4. EOS density, on top of the conventional one [derived]
rho = rho(p, T, Y) from the gas EOS. x - X0 = 2 sqrt(alpha_0 t) eta, u = sqrt(alpha_0/t) U(eta), m = rho (eta - U)/rho_0, alpha_0 = k/(rho_0 cp):
- m' = rho/rho_0,   T'' = -2 m T',   Y'' = -2 Le m Y'
- at eta = lambda: mdot = rho_0 m_I sqrt(alpha_0/t);  T' = -2 m_I L/cp;  Y' = 2 Le m_I (1 - Y_I)
- far gas at rest: m -> (rho_inf/rho_0) eta
Shooting from the interface into the gas; m_I from Y(-inf) = Y_inf; then T_inf and lambda follow. With rho = rho_0 it is the solution of Section 3 (m = eta).

## 5. Fluid (fictitious)
Real water cannot give this case: at strong flux the wet-bulb superheat is B L/cp, about 900 K at Y_I = 0.3. As for the Stefan fluid, the pair is chosen by its groups.
R_v = R_a = 40, cp = 2000 for liquid, vapor and air, L = q_v - q_l = 1e5, k = 1, Le = 0.85 (water vapor in air), p = 1e5, T_I = 500, p_v,I = 4e4, rho_l = 1000, c_l = 200 m/s.
Gives rho_0 = 5, alpha_0 = 1e-4, L/(R T) = 5, Y_I = x_I = 0.4. cp is large against R, so cp dT/L of order one costs only 7 % in T: the constant density solution is close to exact in mdot.
q_v = 1e5 and q_l = q_a = 0: a missing interdiffusion enthalpy would show in T.

## 6. Check of the solution before any solver run [verified] (evap_check.f90, `make run`, evap_check.out)
Uses the solver's EOS objects, get_psat and get_state; evap_ref.f90 is the same module the case uses. Both cases, both solutions, profile differences at two steps (error falls 16 times, 4th order):
- gas equations: at most 2.0e-7 of the largest term; interface balances I1 to I3 at most 3.0e-7; I4 5e-14; vapor and enthalpy balance over t0 to 4 t0 at most 4e-11.
- independent Python solution (design.py): lambda, m_I, T_inf agree to 2.1e-10.
- I4' (conventional saturation) differs from I4 by 0.30 % in p_v, the Poynting factor. Both references use Y_I of I4.
- conventional density error: rho/rho_0 - 1 up to 6.9 % (evaporation), 5.5 % (condensation).

| | B | lambda EOS | lambda conv | m_I EOS (conv = lambda conv) | T_inf EOS | T_inf conv | p_v,inf/p_sat(T_inf) |
|---|---|---|---|---|---|---|---|
| evaporation, Y_inf = 0 | 0.667 | 0.259894 | 0.292476 | 0.288772 | 537.256 | 537.294 | 0 |
| condensation, Y_inf = 0.7 | -0.5 | -0.427346 | -0.469385 | -0.474829 | 473.710 | 473.721 | 2.32 |

The conventional interface position is about 10 % off by itself: heated or cooled gas near the interface changes its volume, and the gas is closed at the far end. Its mass flux is within 1.3 %.

## 7. Case (case/, scratch build; departures from examples/stefan)
Gas 4 mm, liquid 1 mm, far end of the gas a reflecting wall. Start when the layer l = 2 sqrt(alpha_0 t) is 0.5 mm (6.4 / 12.8 cells), end at 4 t0 with l = 1 mm: the wall is then 3.55 vapor layers away, erfc = 5e-7.
The interface moves 0.13 mm (evaporation, 1.7 / 3.3 cells) and 0.21 mm (condensation, 2.7 / 5.5 cells). Initial state: EOS-density solution. No wall temperature. Nucleation thresholds as in examples/stefan.
**Open end [derived, measured]:** with constant pressure at the open end the first run (evap nx64, runs/constant_outlet_pressure) oscillated by up to 2.7 % of the displacement. Cause: u_l ~ t^(-1/2), the liquid column decelerates, and
that takes a pressure difference rho_l L_l u_l/(2t) = 83 Pa at t0, which the reference leaves out. The column on the gas spring, rho_l L_l xi'' = -gamma p xi/s + rho_l L_l u_l/(2t), without a fitted constant, gives the measured interface
and pressure deviations (peak 3.6e-6 m against 3.5e-6 m). Now the open end carries p + rho_l u_l/(2t) (x - s), so that the interface is at p: the solution of Sections 3 and 4 is then exact with the inertia of the liquid.

## 8. Results [measured] (errors.py, errors.out; 2 ranks, nx64 90 s, nx128 5 min)
Error against the reference; displacement and mass at the end; flux = mean over 12 equal windows; profiles as rms / max over the pure gas cells at the end, in % of T_inf - T_I and Y_inf - Y_I.

| run | displacement EOS | conv | mass EOS | conv | largest mass error in time | flux windows EOS | T rms/max EOS | Y rms/max EOS | T, Y rms conv |
|---|---|---|---|---|---|---|---|---|---|
| evap nx64 | +0.58 % | -10.6 % | +0.51 % | -0.76 % | 0.59 % | -3.6 to +4.3 % | 0.05 / 0.17 | 0.05 / 0.18 | 1.0, 1.0 |
| evap nx128 | +0.26 % | -10.9 % | +0.33 % | -0.94 % | 0.33 % | -1.3 to +1.5 % | 0.03 / 0.14 | 0.04 / 0.15 | 1.1, 1.0 |
| cond nx64 | -0.62 % | -9.5 % | -0.04 % | +1.1 % | 0.71 % | -4.4 to +2.3 % | 0.10 / 0.33 | 0.09 / 0.27 | 1.4, 1.3 |
| cond nx128 | -0.14 % | -9.1 % | -0.21 % | +0.95 % | 0.31 % | -2.5 to +0.6 % | 0.09 / 0.67 | 0.09 / 0.66 | 1.3, 1.3 |

- No failed and no held cells in any run. Condensation works with the same code path, sign reversed.
- **Smallest Y_v over all cells and all steps, from Q:** evaporation 1.1e-17 (the start value; 8e-7 at the end, the tail of the layer at the wall); condensation 0.377 (at a crossing; 0.41 at the end). Never negative.
- **Why the `_simulation` monitor shows 0:** it takes the minimum of fs%Yg, which get_primitive clamps to [0,1] (amrmpcomp_class.f90 l.1498). The monitor cannot show a negative value. The `min Yv` column here is Q(Yg_lo)/Q(2).
- Flux windows at nx128: condensation within 0.7 % except the last (-2.5 %, a crossing at its end); evaporation up to 1.5 %. The largest deviations at nx64 fall in windows with a face crossing.

## 9. Observed at the face crossings, not traced (known open point "Cell crossing" of the handoff)
- Evaporation: a remnant of liquid, VF 6e-6 to 3e-4, stays in the cell that the interface has left, for thousands of steps (nx128: until the end). Effect on T and Y there 0.15 %.
- Evaporation: VF stops being uniform in y at the first crossing and the difference grows slowly: 2.9e-3 (nx64) and 4.6e-2 of a cell (nx128) at the end. Growing with refinement. Cause unknown. A much longer or finer run may suffer.
- Condensation: a pressure pulse of up to 9.7 % (nx64) and 8.8 % (nx128) of p at some crossings, 32 and 57 steps above 1 % of p in the whole run; it does not fall with the mesh.
- Two grids only: errors fall by 2 to 4 in the displacement, no order of accuracy claimed. The mass error of condensation at the end is not converging because the nx128 run ends just after a crossing; its largest value in time falls from 0.71 to 0.31 %.

## 10. Rebuild
Copy src, tools and examples/stefan of the repository to a mirror <M> (see drivers/impact_3d/RESULTS.md); examples/evap_1d = copy of examples/stefan with src/ from case/ plus evap_ref.f90; `make -j8 NGA_HOME=<M>`; `mpiexec -n 2 ./nga2... -i input_evap_nx128`; `python errors.py .`
