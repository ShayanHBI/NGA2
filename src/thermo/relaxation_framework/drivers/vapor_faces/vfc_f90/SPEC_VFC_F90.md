# SPEC vfc_f90: standalone Fortran driver of the one-cell step with C on (lead, 2026-12-22)

Sources of truth: `~/Desktop/relaxation_framework/sections/vapor_faces.tex` lines 360-690 (labels vfc_comp to vfc_recsub) and
`sections/chemical_rate.tex` lines 125-240 (cr_FCm to cr_UC). Read those ranges. Follow the tex literally: its variable names, equation
order, and the equation label in a comment at each equation (`! eq. vfc_heat`). If the tex and this spec disagree, or an equation seems
wrong, STOP and report; do not repair it yourself. Python references: `../vfc_gas/{pg,dbl,cmp,evap,evap3,capC,film,seed}.py` (do not edit them).

Write files only in `~/Desktop/relaxation_framework/drivers/vapor_faces/vfc_f90/` (approved by the user) and in the build folder.
No edits in ~/Repositories/NGA2, no tex edits, no git. No random states.

## Files
1. `ref_states.py`  -> writes `ref_*.txt` (17 significant digits) in vfc_f90/
2. `vfc_step_mod.f90` (module), `test_vfc_step.f90` (reads ref_*.txt, prints the comparison), `Makefile` (model: ../vf2/Makefile; BUILD overridable)
3. `results_vfc_f90.txt` (output of the final run)

## EOS (NGA2 routines only, never a transcribed formula)
`type(nasg) :: liq`, `type(igmix) :: gas` (species 1 = vapor, 2 = air), parameters as at the top of ../vfc_gas/chk_rowC.py
(liquid gamma 1.19, pinf 6.217e8, b 6.7212e-4, cv 3610, q -1177788, qp 0; vapor 1.47, 955, 2077616, 14317; air 1.4, 717.5, 0, 0).
Set `liq%brhomax=1.0e10_WP`. v_l=V_l/m_l, e_l=U_l/m_l; p_l get_p_from_rho_e; T_l get_T_from_rho_e; Gamma_l get_gruneisen_from_rho_e;
K_{s,l}=rho_l*c_l**2 with get_c_from_rho_e; s_l get_s_from_p_T(p_l,T_l); c_{v,l}=liq%cv.
Gas with y=[Y_v,1-Y_v]: T_g get_T_from_rho_e, p_g get_p_from_rho_T; C_{v,g}=m_g*get_cv_from_rho_T; h_k get_hk_from_p_T; R_k=gas%R; e_k=h_k-R_k T.
Partial quantities of the vapor: call igmix with pure vapor y=[1,0] at the partial pressure x_v p_g:
mu_v=get_g_from_p_T(x_v*p_g,T_g,[1,0]), sbar_v=get_s_from_p_T(x_v*p_g,T_g,[1,0]). x_v=Y_v R_v/(Y_v R_v+(1-Y_v)R_a).

## Module interface
State `x(7)=[V_l,U_l,m_l,V_g,U_g,m_v,m_a]`. Input type `vfc_input`: AUl, AUg, AUC (= A*Upsilon_l,g,C), rBl, rBg, rBv, TBl, TBg, YvB, hB, pj, Hrec
(all fixed over the whole step). Output type: x, outcome (0 both phases, 1 complete condensation, 2 complete evaporation, 3 failure = start state
returned), dtp (= the time at which a phase vanished, counted from the start of the call), nheld (sub-steps ended at m_{g,min}'), nsub used,
accumulated face transfers dUBl, dUBg, dmBv, and T_l', T_g', p_g', m_g', Y_v' of the last sub-step.

- `start_state(x,in)`: all quantities with superscript 0, and eq. vfc_res: r_CT/r_C, r_TC/r_C, 1/r_C, and Ah=AUl*AUg/(AUl+AUg).
- `end_state(mg', dm_l, dt, ..)`: one trial. Pass dm_l separately (it is the unknown for m_g'>m_g^0). Eqs. vfc_comp, vfc_heat, vfc_vol, vfc_root in this
  order; returns G = left side minus right side of vfc_root and the end state. Follow "Evaluation in double precision" of the tex exactly
  (expanded determinant, T_l'-T_g' from its own numerator, dt*h_l from the energy balance of the liquid, dm_Bv from the air, dV_l relative to the
  value at which p_g' or V_g' first reaches zero). `dbl.py:end` does the same algebra and is the model for the arithmetic. Trials with m_l'<=0 or T_g'<=0 return
  G=+huge-like 1e300; p_g'<=0 or Y_v'<=0 return -1e300. 0/0 in 1-Y_v' (no air, no exchange, m_g'=0) gives Y_v'=1.
- `solve_step`: order of the tests:
  (a) G at m_g'=m_g^0.
  (b) G<0 (evaporates at its start): complete evaporation test at dt'=dt: vfc_evapTg gives T_g'>0 and left side of vfc_evaproot not larger than right.
      If so solve vfc_evaproot for dt' (halve from dt until the left side is larger or T_g'<=0, then bracketed), state vfc_evapU. If AUl*AUg and rBl are both zero with
      r_CT>0: never entered. Otherwise iterate on dm_l>0 (start 1e-3 m_g^0, times 4 until G>=0, then bracketed).
  (c) G>=0 (condenses): if Hrec>0 find m_{g,min}' from vfc_rec / vfc_recsub (t' = time left AFTER this sub-step) by a bracketed solve of
      min(m_v'-Y_v^0*Hrec*exp(rBv*t'/m_g'), m_a'-(1-Y_v^0)*Hrec*exp(..))=0; Y_v^0 is the START OF THE CALL value, not of the sub-step; if the function is <=0 at m_g^0 only by
      rounding (<=1e-15 m_g^0) take m_g^0. If G>=0 at m_{g,min}': end state there, nheld+1. Otherwise root between.
      If Hrec=0 and the lower bound max(0, m_a^0-dt*rBv*YvB) is 0: test G at m_g'=0; G>=0 there -> complete condensation: dt' from vfc_root at m_g'=0 with
      dt' between m_a^0/(rBv*YvB) and dt (0 and dt if m_a^0=0), vfc_cond, vfc_condY, vfc_condU. Otherwise iterate on the logarithm of the distance of m_g' from its lower bound.
  Brackets: own Brent routine, relative tolerance 4 epsilon, at most 200 evaluations; no convergence -> failure.
- Update: eq. vfc_update. dUBl=dt*rBl*(TBl-T_l'), dUBg likewise, Q_l=dUBl-dt*h_l (dt*h_l from the liquid energy balance), dt*h_g=dUBg+Q_l.
- Acceptance of vfc_condU: rho<liq%get_rho_max, T_l>0, p_l>p_j, and get_g(vapor, pure, at p_l-p_j,T_l) >= liq%get_g_from_p_T(p_l,T_l). Then vfc_condT over the time left of the WHOLE step.
  If refused: repeat the whole call from its start state with N_sub doubled, at most to 16 times the input N_sub; then outcome 3.
- Complete evaporation: no acceptance condition; vfc_evapT over the time left of the WHOLE step (liquid faces closed).
- `vfc_step(x,in,dt,N_sub,restore_M,out)`: N_sub equal sub-steps. With restore_M, before the first sub-step and after every sub-step that keeps both phases, F_M=0 is restored with
  NGA2's own `relax_igmix_nasg_max_ent_inst%relax_M(VF,Q,Pjump,ierr)` (V=V_l+V_g; read the class for the layout of Q; it conserves U_l+U_g+p_j V_l).
  End-state conditions: V_k>0, all masses >=0, m_l>0, T_k>0, p_g>0, rho_l<get_rho_max; otherwise outcome 3.
- `rec_cap(x,in,dt,HFrec) -> Hrec`: beta_v=exp(-rBv*dt/m_g^0) (vf_beta); eq. vfc_FCI0; eq. vfc_reccap: Hrec=min(HFrec, beta_v*m_g^0*min(1,exp(F_CI0/(R_v T_g)))).
  Hrec=0 if V_g^0/V <= (p_l^0-p_j)/K_{s,l} (vfc_condlim as a sharp test, lead's choice; note it in one comment line). Optional logical argument to leave this last rule out.
- `get_UC(x or T_l,T_g,Y_v,p_g; Ul,Ug per unit area; kap=rho_g D_v/d_g; eps) -> mdot_I, UC, T_I`: eqs. cr_FCm, cr_pve, cr_dif, cr_kin, cr_UC in this order; bracket between mdot_I=0 and the
  flux at which F_CI=0; x_v=0 where Y_v^I<0; p_v^e as exp(ln p_v+F_CI/(R_v T_I)). For |F_CI at zero flux| <= 1e-7 R_v T_g use the limit cr_series with
  R_v*T_I in place of R_v*T_g (square root stays at T_g), written as 1/UC=R_v T_I[sqrt(2 pi R_v T_g)(2-eps)/(2 eps p_v)+(1-x_v)/(kap Y_v)]. One-line comment: "departure from cr_series: T_I (tex to be corrected)".

## Reference data (ref_states.py; run with cwd ../vfc_gas and PYTHONDONTWRITEBYTECODE=1; the scripts call signal.alarm and some run at import, so import only dbl, evap, capC, film
## and take the dictionaries of cmp.py and the state list of seed.py from their source text; write nothing into ../vfc_gas)
Every record holds the start state x, all inputs, dt, N_sub, and the results:
- dbl: 10 states of cmp.py: cell_step(..,endl=True): z=m_g', Y', T_l', T_g', p_g', dm, dB.
- evap: 7 states (keep the Bl factor 2e4 of 'hot liq faces', dt=1): dt', T_l', T_g', p', Y', dB; and part E of evap3.py (T9, pj, hot liq faces): T1, Y, p1 at the end of dt.
- capC: the 9 `line` states of its main block, plus 'gas would vanish' (rec_cap WITHOUT the condlim rule for this one, and separately report that the rule gives Hrec=0), n=1 and 8:
  hn, chi, beta, X end of step(X,C,1.,hn,n,True), nh. Also, with Hrec=0, the state for n=1 and 8 (columns 1 and 2 of capC follow from it).
- film: the 16 states of its table and the 6 of the continuity test: m, UC, TI.
- seed: its 12 states: survives / dt', p_l-p_j, accepted.

## Test program: tables with max relative difference per group, and pass/fail
- dbl, evap, seed: restore_M off, N_sub=1. capC: restore_M off for the comparison; then restore_M on, and print the difference to restore off for every state (no pass/fail).
- Limits (relative; masses relative to m_g^0): dbl T,Y 1e-12, m_g',p_g' 1e-10; evap 1e-10; capC masses 1e-10 and same nheld; film 1e-10; seed dt' 1e-10 and same outcome.
- Conservation at every run (restore on and off): m_l+m_v against dmBv, m_a against -dmBv, U_l+U_g+p_j V_l against dUBl+dUBg+hB*dmBv: 1e-13 relative to the total.
- Small-force limit: T_l/T_g = 340/360, 330/400, 350/900 K, p=1e5, Ul=6500, Ug=300, kap=0.3, eps=1: find Y_v at which F_CI(0)=0, perturb Y_v by -1e-5 and compare the limit with the solve
  (expected difference about 3e-6 to 5e-6).
- Build once more with -g -fcheck=all -ffpe-trap=invalid,zero,overflow and run (1e300 trials must not trap).

If a limit is missed: find out why and report the numbers and the cause; do not loosen the limit and do not change an equation.
Style: real(WP), 1.0_WP literals, 3 spaces, .eq./.ne., comments of 1 line, no semicolon packing. After the build:
`find ~/Repositories/NGA2/src -name '*.mod' -newer <exe>` must be empty, and `git -C ~/Repositories/NGA2 status --short` unchanged (clean).
