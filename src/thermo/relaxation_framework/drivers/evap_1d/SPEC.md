# SPEC: driver and case evap_1d (from the lead; derivation in RESULTS.md Sections 1 to 5, design.py = independent Python solution)
Coding rules: ~/Repositories/NGA2/CLAUDE.md "Coding Standards" (real(WP), 3 spaces, .eq., one-line comments). NEVER edit anything in ~/Repositories/NGA2.
<D> = ~/Desktop/relaxation_framework/drivers/evap_1d. <M> = /private/tmp/claude-501/s/683890109932/scratchpad/nga (mirror).

## A. <D>/evap_ref.f90, module evap_ref (used by the driver AND by the case)
Type `evap_sol` (public fields p,TI,YI,Tinf,Yinf,L,cp,k,Le,rhoD,rhoL,rho0,a0, lamc (conventional), Tinfc, lam, mI (EOS), and tables on n=4001 uniform points of
eta from lam-12 to lam: T,Y,m,U).
- `init(gas,liq,psat,p,TI,YI,Yinf,k,Le)`: gas/liq are class(material); L=gas partial enthalpy of the vapor (get_hk_from_p_T) at (p,TI,YI) minus liq%get_h_from_p_T(p,TI);
  cp from gas%get_h_from_p_T by central difference; rho0=gas%get_rho_from_p_T(p,TI,[YI,1-YI]).
  Conventional: f(lamc*sqrt(Le))=(YI-Yinf)/(1-YI) by bisection, Tinfc=TI+f(lamc)*L/cp.
  EOS: RK4 on the table from the interface into the gas (Sec. 4), rho from gas%get_rho_from_p_T at every stage; m_I by secant/bisection on Y(end)=Yinf to 1e-13; lam=m_end*rho0/rho_end+12
  (eta_end=lam-12=m_end*rho0/rho_end); U=eta-m*rho0/rho; Tinf=T_end.
- evaluators, all with the same position s0 at time t0: `s_ref(t)`, `s_conv(t)`, `mdot_ref(t)`, `mdot_conv(t)`, `mass_ref(t)`, `mass_conv(t)` (evaporated mass per area since t0, closed form),
  `prof_ref(x,t,T,Y,u)`, `prof_conv(x,t,T,Y)` (T uses Tinfc), `ul_ref(t)`=s'-mdot/rhoL. Cubic Hermite interpolation with the ODE derivatives (store T',Y').
## B. <D>/evap_check.f90 + Makefile (pattern: ~/Repositories/NGA2/examples/stefan/eos_check/Makefile, -J <scratch>, stubs from examples/eos_relax)
Fluid of RESULTS Sec. 5: gas igmix gamma=2000/1960, cv=1960, q=[1e5,0], qp=0; liquid nasg gamma=1.04, b=0, cv=2000/1.04, pinf from rho=1000 at (1e5,500), q=0, brhomax=1, qp such that
g_l(1e5,500)=g_v(4e4,500) (g is linear in qp). Print all with 16 digits. relax_igmix_nasg_max_ent_finite initialized with them; p_sat(500) from get_psat; print the chemical force F_C of get_state at
(p,T_I,Y_I) if public, else g_l-g_v from the material API.
Cases: evap Yinf=0, cond Yinf=0.7. Output, for BOTH solutions and both cases, to evap_check.out:
 1. max over the profile of the residuals of the 3 gas equations (Sec. 2), evaluated in (x,t) by finite differences of prof_*/u (not from the ODE used to build them), scaled by the largest term; two step sizes
 2. residuals of I1 to I4 and of I4', relative, with derivatives at the interface from one-sided 4th-order differences of the profile, enthalpies and Gibbs energies from the EOS objects.
    For the conventional solution also say what its density error does: residual of the continuity equation with the EOS density
 3. global balances over t0..4 t0 (integrals of vapor mass and enthalpy over the gas, numerically) against the interface fluxes
 4. lam, m_I, Tinf, lamc, Tinfc against design.py (evap 0.2598944641 0.2887716267 537.2562798 | 0.2924756413 537.2939593; cond -0.4273458663 -0.4748287404 473.7100648 | -0.4693850129 473.7212089), supersaturation p_v,inf/p_sat(T_inf)
Accept: residuals small and falling with the step size, item 4 to 1e-7 relative.
## C. Case in the mirror
rsync src, tools, examples/stefan (no build, restart, amrviz, monitor, exe, *.o, *.mod, *.pdf) of the repository to <M>; copy examples/stefan to <M>/examples/evap_1d; work only there; `make -j8 NGA_HOME=<M>`.
Copy the final src/simulation.f90, Make.package and the inputs to <D>/case/. Changes to simulation.f90 only:
- case name `evap_nx<nx>`/`cond_nx<nx>` from new key `Case : evaporation|condensation` (no physics depends on it except the name). Reference from evap_ref.
- keys: remove Saturation temperature, Wall superheat, Initial vapor thickness; add Pressure, Interface temperature, Far vapor mass fraction, Initial interface position (s0), Initial layer thickness (l0=2 sqrt(a0 t0) gives t0).
  Y_I from the solver's equilibrium (I4) at (p,T_I). Liquid qp read from the input. rhoDG=k/(cp Le).
- initial state: EOS-density solution at t0 (T, Y at the gas barycentre, velocity U on the gas faces, ul_ref on the liquid faces), pressure p; open end x-high: liquid at (p,T_I) moving at ul_ref(t).
- x-low stays the reflecting wall (far gas at rest). DELETE hold_wall_temperature and its calls (no wall heat).
- `_interface` monitor: t, xI, s_ref, s_conv, evaporated mass per area ms_acc/area, mass_ref, mass_conv, P interface, uL, ul_ref, T_g and Y_v of the interfacial cell, mixed cells per row, min over all cells with gas of Q(Yg_lo)/Q(2)
  taken from Q (fs%Yg is clamped to [0,1]), max of the same, spread over y of VF.
- profile text files `profiles/<case>_<index>.txt` at every output time: row j=0, columns i, x of the gas barycentre, VF, TG, Q(Yg_lo)/Q(2), PG, RHOG, U(left face), T_ref, Y_ref, T_conv, Y_conv, es24.16.
- keep everything else, in particular `Cavitation pressure threshold : -1e30` and `Condensation temperature tolerance : 1e30`, accommodation 1.999, sub-steps 1, sliver fraction 1e-2.
Inputs input_evap_nx64, _nx128, input_cond_nx64, _nx128: ny 4, nz 1, blocking factor 1, domain 5e-3, s0 4.0e-3, l0 5e-4, Max time 2.5e-3 (= 4 t0), Max dt 1.5e-7 (nx64), 7.5e-8 (nx128), Max CFL 0.5, 3 subiterations,
output period 6.25e-4, liquid conductivity 0, gas conductivity 1. File names must keep the -i path below 64 characters.
Smoke test: evap nx64, 20 steps (input_smoke, Max time), 4 ranks, foreground. Report time per step. Do NOT run the full cases.
