# Restructure proposal (2026-12-18, session 4) — APPLIED 2026-12-18 with the three recommendations

Applied, with these departures from the plan below: the entropy maximum comes right after the potentials, as
thermo 3.3 "Interface equilibrium as the entropy maximum" (user's derivation) + 3.4 "Surface tension" (inst_P11 now
here); then exchange, closures (all p_I closures + pI_imp), transfer coordinates, conjugate forces (F^ defined in
Fhat_vec), entropy production, rate law, instantaneous limit. New labels: sec_frac, relax_vol, relax_vol_g, sec_state,
S_cell, Fhat_vec, sec_concavity, K_sum, sec_Kforces, Kprime, sec_dilute. schur_1 now holds only F^'_a (Newton,
maxent); K'_ab is Kprime (stiffness). governing.tex -> transport.tex, linear.tex -> stiffness.tex (old files in
backups/relaxation_framework_pre_restructure_20261218.tgz). Build: 0 undefined, 0 multiply defined, 5 overfull.

Principle: one category per section, in the order physics -> thermodynamic structure -> response of the forces ->
the two relaxation problems and how each is solved -> algorithm. Each result is derived once, where its category lives.

## Diagnosis of the current text
- governing.tex sec_relax_sys holds thermo material: extensive state x_l, surface energy, closure of interface states,
  transfer coordinates, D.
- thermo.tex derives dS/dt twice (sec_entprod from the filtered terms, then sec_conj/sec_dSdt via F~ = D^T F = C F^),
  and introduces the rate law (rate_law, with F^) before the state/potential vectors and F exist.
- p_I is scattered over 5 places (governing state_I, thermo pI_w, sec_transfer "choice of directions", maxent p_I=p*
  and "closures of p_I", coupled sec_inst_limit).
- linear.tex mixes stiffness (thermodynamic linear algebra) with Newton (an instantaneous-solver tool); the
  stage stiffnesses S_T, S_C are derived there but used as "steps" in maxent.
- Dilute vapor appears twice (maxent ln m_v; coupled step rejection) with the singular stiffness in between.

## Proposed order

1 Introduction (unchanged here)

2 Transport equations                                   [from governing l.1-154]
  2.1 Volume-filtered equations (Lee et al.)            eq_filt, eq_cterms, eq_sterms, V^sf, sub-filter fluxes
  2.2 Interface balances and interface averages         aI_def, cterms_aI, jump, jump_filt
  2.3 One-velocity equations with phase change          the derivation Chase lacks: momentum (phase-change terms cancel),
                                                        Es_approx, eq_alpha, eq_ml, eq_mv, eq_mom, eq_El;
                                                        V^sf_l+V^sf_g = (v_g^I - v_l^I) R^c_l
  2.4 Fractional step and the relaxation step           transport dropped -> the relaxation-step equations per unit
                                                        volume (alpha, alpha rho, alpha rho e with V^sf, V^c, R^c, E^q,
                                                        p_k^I, v_k^I, e_k^I). Ends: "these terms are closed in Sec. 3".
  No extensive state, no D, no closures, no entropy.

3 Thermodynamics of interfacial exchanges               [thermo + governing sec_relax_sys]
  3.1 Entropy of the phases                             sec_entropy as is (first law ... dS_l, dS_g)
  3.2 State and potential vectors                       extensive_state, potentials; cell entropy S=S_l+S_g; surface
                                                        energy sigma*A (dsigmaA)
  3.3 Exchange in the relaxation step                   Sec. 2.4 times V -> relax_sys, relax_sys_g; conservation
                                                        dx_g = -A dx_l (A_sigma); force F = y_l - A^T y_g (F_sigma, F_comp),
                                                        dS = F.dx_l (dS_F_dx, dS_sigma)
  3.4 Closures of the interface states                  state_I (mass leaves at the liquid state) + p_I between p_g+p_j
                                                        and p_l (pI_w, w_M); literature (Pelanti g_I, Linga, Sirianni);
                                                        the ONE place p_I closures are listed (liquid, gas, mean,
                                                        impedance; p* only as an instantaneous end-state choice -> 5)
  3.5 Transfers and conjugate forces                    xt_terms, D (vec_sys, dirs, dx_comp), x_rot/dx_rot,
                                                        F~ = D^T F (dS_f, f_rows), F~ = C F^ (C_diag), mulg
  3.6 Entropy production and the rate law               dS/dt = F^T C x~dot (one derivation; dSdt_gov becomes this);
                                                        rate law x~dot = R F^ (rate_P10, rate_law) -> dSdt >= 0;
                                                        entropy of each phase (dSl_dt, dSg_dt -> dS_phase); units of
                                                        r_k; entropy constants
  3.7 Equilibrium                                       F^ = 0 <=> entropy maximum (equilibrium_condition, concavity,
                                                        uniqueness); Laplace, T, Kelvin (inst_P11). Roadmap: the
                                                        instantaneous problem (Sec. 5) and the finite-rate one (Sec. 6)

4 Response of the forces to the transfers               [linear sec_newton (stiffness part), sec_transfer_K,
                                                         sec_newton_hat (dFhat, K-script), sec_stiff, sec_entries]
  4.1 Stiffness of the phases and concavity             stiffness K_k, definiteness (no Newton here)
  4.2 Stiffness in the transfer coordinates             df_rot, dFhat, K-script = C^-1 K~ + O(F^), J_cols
  4.3 Entries of the stiffness                          sec_entries (dirs_lg ... dvs_phase)
  4.4 Stiffness with faster transfers held              elimination -> K_MM, S_T, S_C (Schur), the pivots
  4.5 Dilute vapor                                      singular R_v T_g (1-x_v)/m_v term; F^_C linear in ln m_v
                                                        (the fact; its treatment in 5 and 6)

5 Instantaneous relaxation                              [maxent + linear Newton]
  5.1 Problem: entropy maximum over a leading set       sets M, MT, MTC; nested spans; step_F
  5.2 Newton iteration                                  newton_X, newton_hat, definiteness -> convergence; ln m_v
                                                        unknown (from 4.5); update of p and T (3 options); iteration
  5.3 Sequential steps                                  mechanical, thermal, chemical (K_M, J_MT_block, S_C use),
                                                        summary, complete condensation
  5.4 Mechanical step with p_I = p*                     mech_path, mech_newton (general EOS)
  5.5 Relation to Pelanti and Pelanti-Shyue             sec_pelanti + the "choice of directions" remark
                                                        (BN direction [0,-mu_I,-1] gives the same sequential end states)

6 Finite-rate relaxation                                [coupled]
  6.1 Relaxation equation of the forces                 sec_force_ode
  6.2 Solution with frozen coefficients                 sec_frozen: M, MT, MTC
  6.3 Properties                                        sec_props (entropy, S_lin)
  6.4 Instantaneous transfers as a limit                sec_inst_limit + p_I consistency (start-state p_I -> Sec. 5
                                                        stage with the same p_I; p* differs at 2nd order)
  6.5 Dilute vapor                                      step rejection (from 4.5)

7 Numerical algorithm (algorithm.tex, unchanged order; fix OPEN 1 d_C there)
8 Verification, 9 Conclusions, appendices (unchanged)

## Effects
- Sec. 2 gains a short 2.4 written per unit volume; sec_relax_sys moves to 3.3/3.4/3.5.
- thermo loses one of its two dS/dt derivations; dSdt_gov and dSdt become one equation (keep both labels on it).
- linear.tex is split: stiffness -> Sec. 4, Newton -> Sec. 5.2.
- All labels kept; files: governing.tex -> transport.tex, thermo.tex, stiffness.tex (from linear), maxent.tex
  (renamed inst.tex?), coupled.tex.

## Questions for the user
1. 2.4 per unit volume (recommended) or no relaxation-step equations in Sec. 2 at all?
2. Sec. 4 as its own section (recommended: 5 and 6 both use K-script, S_T, S_C) or folded into Sec. 5?
3. Keep the direct per-phase derivation dSl_dt/dSg_dt (3.6, as the per-phase split) or drop it?
