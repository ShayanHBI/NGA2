# SPEC: driver and case stefan_2phase (from the lead; derivation in RESULTS.md Sections 1 to 5, design.py = independent Python solution)
Coding rules: ~/Repositories/NGA2/CLAUDE.md "Coding Standards" (real(WP), 3 spaces, .eq./.ne., one-line comments, no semicolon packing). NEVER edit or write anything in ~/Repositories/NGA2 (read only).
<D> = ~/Desktop/relaxation_framework/drivers/stefan_2phase. <S> = /private/tmp/claude-501/s/842224723772/scratchpad. <M> = <S>/nga (mirror).

## Fluid (inputs of the driver and the case)
Vapor: gamma 1.0204081632653061 (=2000/1960), cv 1960, q 1e5, qp 0 (R=40, cp=2000). Air (zero-mass carrier): gamma, cv of the vapor, q 0.
Liquid: nasg gamma 1.04, b 0, cv 1923.0769230769231, q 0, pinf 1.823076923076923e6 (rho_l=50 at 1e5 Pa, 500 K), brhomax 1, qp such that g_l(1e5,500)=g_v(1e5,500) (g linear in qp: solve it, print 16 digits, use that number in the inputs).
k_v=1, k_l=5. p=1e5, T_I=500, wall superheat 60. Far liquid superheat +3 (case hot) and -3 (case cold).
Expected (design.py): hot lamc 0.777543200481, lam 0.802297524633, mI 0.761822386915, T'_v(interface) -49.2885680671, T'_l(interface) 5.3787341249; cold lamc 0.573841223553, lam 0.588294001970, mI 0.557246228722, T'_v -81.8561894984, T'_l -5.2263133252 (primes d/deta).

## A. <D>/stefan_ref.f90, module stefan_ref (used by the driver AND by the case). Pattern: ../evap_1d/evap_ref.f90
Type `stefan_sol`, public real fields: p,TI,Tw,Tinf,L,cpv,cpl,kv,kl,rho0,rhoL,a0,al (alpha_v, alpha_l at (p,TI)),xw,t0; lamc,lamlc (conventional lambda, lambda_l); lam,mI,dTvI,dTlI,dTw (EOS solution: lambda, m_I, T' at the interface in vapor and liquid, T' at the wall).
Pointers gas, liq (class(material)); gas composition always [1,0].
- `init(gas,liq,p,TI,dTw,dTl,kv,kl)`: L from h_v-h_l at (p,TI), cp by central difference of h, densities from the EOS. xw and t0 are set by the caller afterwards (defaults 0).
  Conventional: bisection on (I2) of RESULTS Sec. 3. EOS (Sec. 4): vapor table on n=4001 uniform points of eta in [0,lam], liquid table on 4001 uniform points in [lam,lam+8]; RK4, rho from the EOS objects at every stage;
  inner solve T'(0) so that T(lam)=T_I, outer solve lam so that T(end)=T_I+dTl, both to round-off. Tables of T,T',m,U in both phases, and in the liquid P(eta)=int rho[U+(eta-U)U']deta (RK4 or 4th-order quadrature; U'=1-(m'/rho-m rho'/rho^2) rho0 with m'=rho/rho0, i.e. U'=rho0 m rho'/rho^2).
- functions of t: `s_ref`,`s_conv` (=xw+2 lam sqrt(a0 t)), `mass_ref`,`mass_conv` (evaporated mass per area since t0), `mdot_ref`,`mdot_conv`,
  `Qv_ref`,`Qv_conv`,`Ql_ref`,`Ql_conv` (heat arriving at the interface from the vapor and the liquid side per area since t0; flux = -kv T_x|v and +kl T_x|l), `Qw_ref`,`Qw_conv` (wall heat per area since t0).
  `flux_ref(t,qv,ql)`,`flux_conv(t,qv,ql)`: the two instantaneous fluxes.
- `prof_ref(x,t,liquid,T,u)`: logical `liquid` selects the table; cubic Hermite with stored derivatives; interface value past the interface, T_w and u=0 for x<=xw, far values past the liquid table. `prof_conv(x,t,liquid,T,u)` the same for the conventional solution.
- `pliq(x,t)`: p+(a0/t)P(eta) in the liquid, p at and left of the interface; past the table continue linearly with slope rho_inf u_inf/(2t) in x.
## B. <D>/stefan_check.f90 + Makefile (copy the pattern of ../evap_1d/Makefile; objects, .mod and binary only in <S>/stefan_check, -J there; output to <D>/stefan_check.out)
Both cases, both solutions:
 1. residuals of mass and energy in vapor and liquid by finite differences of prof_*/u in (x,t) (not from the ODE), energy in the form rho(h_t+u h_x)-k T_xx with h and rho from the EOS objects (for the conventional solution: constant rho, cp), scaled by the largest term; maximum over the layer; two step sizes. Differences must not cross the interface or the wall.
 2. residuals of I1 (from s' by differences of s_ref, u on both sides), I2 (one-sided 4th-order differences of the profiles, h_lv from the EOS objects), I3 (temperatures; g_l-g_v from the EOS and p_sat(500) of get_psat of relax_igmix_nasg_max_ent_finite against 1e5).
 3. integral balances over t0..4 t0 with t0=6.25e-4: Q_v and Q_l by RESULTS Sec. 5 with the profiles integrated numerically (liquid out to the far field), against Qv_ref, Ql_ref; and M L = Q_v+Q_l.
 4. momentum: finite difference of pliq in x against -rho Du/Dt by differences of u; value of pliq-p at x=4e-3, t=t0 (xw=0).
 5. all numbers of "Expected" against design.py, relative differences; and rho/rho0, rho/rhoL extremes (error of constant density).
Accept: residuals small and falling with the step; item 5 below 1e-8.
## C. Case in the mirror
Create <M> with rsync of src, tools, examples/stefan (exclude build, restart, amrviz, monitor, cellar, *.exe, *.o, *.mod, *.pdf); copy <M>/examples/stefan to <M>/examples/stefan_2phase and work only there; `make -j8 NGA_HOME=<M>` (NGA_HOME must be given, the shell exports the repository). Output of make to a log file, show only the tail.
Copy the final src/simulation.f90, Make.package and the inputs to <D>/case/. src = stefan simulation.f90 changed as follows, with ~/Repositories/NGA2/examples/evap_1d/src/simulation.f90 as the pattern, plus stefan_ref.f90 (from <D>):
- case name `st2_hot_nx<nx>`/`st2_cold_nx<nx>` by the sign of `Far liquid superheat` (0: `st2_sat`), plus the optional `Run label`.
- keys: `Pressure`, `Interface temperature`, `Wall superheat`, `Far liquid superheat`, `Initial layer thickness` (l0 = 2 sqrt(a0 t0), gives t0). Remove `Saturation temperature` and `Initial vapor thickness`. Die if get_psat(T_I) differs from the pressure by more than 1e-6 relative.
- xw = half a cell, as in stefan (first cell held at T_w by hold_wall_temperature, kept with its call and with Qw).
- initial state: EOS-density solution at t0: T at the barycentre of each phase, vapor at p, liquid at pliq, face velocity u of the solution (vapor faces from the vapor table, liquid faces from the liquid table). Every cell with both phases gets both. Clip nothing.
- open end x-high: liquid at T_l,inf, pressure pliq(x,t) at the ghost centre, moving at the reference velocity of the solution there.
- kL goes to diffL as now; rhoDG = kG/(cpV*Le).
- `<case>_interface` monitor columns: step, t, xI, s_ref, s_conv, evaporated mass per area, mass_ref, mass_conv, Qv, Qv_ref, Qv_conv, Ql, Ql_ref, Ql_conv, wall heat, Qw_ref, Qw_conv, P interface, uL, uL reference, T_g and T_l of the interfacial cell of row 0, mixed cells per row, y-spread of VF, max |T_l-T_l,inf| in the last cell. Qv and Ql by RESULTS Sec. 5 from sums over all cells per unit area in double precision (start value of the sums stored at t0; density and temperature of the phase, weights VF and 1-VF).
- profile files at every output time as in evap_1d (`monitor/<case>_profile_<index>.txt`, es24.16): first line t and the values s, M, Qv, Ql and their references as comments; columns i, x_g, x_l (barycentres), VF, TG, TL, PG, PL, RHOG, RHOL, U(left face), T_ref at x_g (vapor) , T_ref at x_l (liquid), T_conv the same two.
- keep the coupled step, `Cavitation pressure threshold : -1e30`, `Condensation temperature tolerance : 1e30`, accommodation 1.999, sub-steps 1, sliver fraction 1e-2, Lewis 1.
Inputs in <M>/examples/stefan_2phase and <D>/case: input_hot_nx64, input_hot_nx128, input_cold_nx64, input_cold_nx128. Base ny 4, nz 1, blocking factor 1, domain 4e-3, l0 5e-4 (t0 = 6.25e-4), Max time 2.5e-3, Max dt 1.2e-7 (nx64) and 6e-8 (nx128), Max CFL 0.5, 3 subiterations, CTU alpha 0.5, output period 3.125e-4, checkpoint period 1 (none during the run). The -i path must stay below 64 characters.
Smoke test: input_smoke (hot nx64, Max time = t0 + 40 steps), `mpiexec -n 2`, foreground. Report time per step, CFL columns, failed cells. Do NOT run the full cases.
