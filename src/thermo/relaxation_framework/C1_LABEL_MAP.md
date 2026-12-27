# Old tex label -> new label (C1, 2026-12-17). For updating repo comments that cite relaxation_ent_max.tex / coupled_finite_rate.tex labels.

## from A_entmax_1_516.md
| old \label | new \label |
|---|---|
| first_thermo_law | first_thermo_law |
| hg | hg |
| dh | dh_dg |
| dg | dh_dg |
| dE | dE_mix |
| dS | dS |
| dS_l | dS_l |
| dS_g | dS_g |
| extensive_state | extensive_state |
| potentials | potentials |
| x_conservation | x_conservation |
| dS_F_dx | dS_F_dx |
| equilibrium_condition | equilibrium_condition |
| dS_sigma | dS_sigma |
| A_sigma | A_sigma |
| F_sigma | F_sigma |
| stiffness | stiffness |
| F_taylor | F_taylor |
| newton_x | newton_x |
| newton_D | NONE (stated in prose M:238) |
| x_rot | x_rot |
| dx_rot | dx_rot |
| dS_f | dS_f |
| dF_dx | NONE (merged into df_rot, M:223) |
| df_rot | df_rot |
| f_taylor | NONE (inline M:231) |
| newton_X | newton_X |
| update_X | NONE (inside newton_X, M:236) |
| F_comp | F_comp |
| DT | NONE (D at G:133 vec_sys) |
| f_rows | f_rows |
| fC_grouped | NONE (old d_C only) |
| f_conj | NONE (components inline M:253-275; old d_C F~_C absent) |
| F_seq | rate_law (G:113) |
| Fhat_def | Fhat_def |
| dz_dy | dz_dy |
| dFhat | dFhat |
| Fhat_taylor | NONE (inline M:322-323) |
| newton_hat | newton_hat |
| C_def | C_diag (diagonal, new d_C) |
| pI_w | pI_w |
| f_F | NONE (T_M, T_C and C_diag inline M:263, 273, 279) |
| J_rel | J_rel |
| newton_rows | newton_rows |
| elim_V | elim_V |
| rows_TC | rows_TC |
| schur_1 | schur_1 |
| elim_Q | elim_Q |
| row_C | row_C |
| dFhat_rows | dFhat_rows |
| dV_hold | dV_hold |
| stiffness_mech | stiffness_mech |
| stiffness_therm | stiffness_therm |
| stiffness_chem | stiffness_chem |
| pivots | NONE (s_M, s_T, s_C replaced by minors inside pivot_K) |
| pivot_K | pivot_K |
| step_F | step_F |

## from B_entmax_517_1000.md
| old \label | new \label or NONE |
|---|---|
| dirs_lg | dirs_lg (mx:505) |
| J_cols | J_cols (mx:521) |
| dz_fixed_m | dz_fixed_m (mx:540) |
| dz_mass_g | dz_mass_g (mx:562) |
| dgv | dgv (mx:571) |
| dM_phase | dM_phase (mx:576) |
| dT_phase | dT_phase (mx:583) |
| dC_phase | dC_phase (mx:587) |
| dg_phase | dg_phase (mx:594) |
| K_M | K_M (mx:605) |
| incr_M | incr_M (mx:610) |
| FM_end | FM_end (mx:624) |
| J_MT_block | J_MT_block (mx:661) |
| K_T | S_T (mx:668) |
| incr_T | incr_T (mx:679) |
| J_colC | J_colC (mx:699) |
| VE_C | VE_C (mx:709) |
| PiTh | PiTh (mx:718) |
| K_C | S_C (mx:732) |
| conv_tol | conv_tol (al:124) |
| complete_cond | complete_cond (mx:859) |
| FC_cond | FC_cond (mx:866) |
| mech_path | mech_path (mx:891) |
| mech_end | mech_end (mx:897) |
| mech_newton | mech_newton (mx:903) |
| mech_gas | nasg_mech_gas (ap:59) |
| mech_liq | nasg_mech_liq (ap:65) |
| mech_quad | nasg_mech_quad (ap:71) |
| pT_energy | nasg_pT_energy (ap:121) |
| pT_volume | nasg_pT_volume (ap:126) |
| pT_quad | nasg_pT_quad (ap:132) |
| dSdt | dSdt (co:12) |
| step_dir | NONE (carried by carry_I, co:271) |
| Ftilde_any | NONE (M,T entries = C_diag, mx:278; Phi_C part excluded) |
| dSdt_steps | NONE (split form; total in dSdt, co:12) |
| Phi_conj | NONE (excluded) |
| ref_shift | NONE (content unlabelled at co:351-357) |
| step_laws | rate_law (gv:113) and rate_P10 (gv:87) |
| dSdt_rates | dSdt (co:12) |
| rate_matrix | vec_sys (gv:131) |
| fn_sign | fn_sign (mx:919) |
| step_odes | force_ode_rows (co:38), schur (co:275) |
| dPhi | NONE (excluded) |
| J_Phi | NONE (excluded) |
| K_steps | schur (co:275), carry_I (co:271) |
| KC_pos | NONE |
| force_ode | force_ode (co:46) |
| force_exp | F_exp (co:85) |
| fin_M, fin_M_x, fin_T, fin_T_x, fin_C, fin_C_x | NONE (diagonal case unlabelled co:229-233; seq_M, seq_T, seq_C co:298-300) |
| simult | NONE (vec_sys gv:131 is the unsplit system) |
| pv_dalton | NONE |
| dilute_decay | NONE (content MISSING) |
| cell_state | NONE (content at gv:102-103) |
| alg_M, alg_T | NONE (update_frozen co:218 is the unsplit update) |
| alg_C_coef | NONE (content in VE_C, PiTh, S_C) |
| alg_C | NONE (update_frozen co:218) |
| alg_cons | NONE (stated in prose al:8-9, co:224) |

## from C_entmax_1001_end.md
| old \label | new \label or NONE |
|---|---|
| sec_nuc | app_nucleation (sections sec_nuc_seed ... sec_nuc_pelanti) |
| nuc_a | nuc_a |
| nuc_cond | nuc_cond |
| nuc_dS | nuc_dS |
| pvsat_def | pvsat_def |
| cav_crit | cav_crit |
| pvsat_nasg | pvsat_nasg |
| Tsat_def | Tsat_def |
| cond_crit | cond_crit |
| nuc_dS2 | nuc_dS2 |
| nuc_dA | nuc_dA |
| nuc_cap | nuc_cap |
| nuc_cap_cav | nuc_cap_cav |
| nuc_cons | nuc_cons |
| sec_phase | app_phase |
| work_M | ph_work_M |
| dS_M | ph_dS_M |
| dS_M_sum | ph_dS_M_sum |
| fM_steps | NONE (expansion in mx:256-263, unlabelled; ph:32 states result) |
| dp_M | ph_dp_M |
| dp_ds_v | NONE (inline, ph_dpdT) |
| dp_M_Ks | ph_dp_M (and dM_phase) |
| dp_W | NONE (W_eff dropped) |
| F_M | NONE (F-hat_M^0 inline) |
| phi_M | NONE |
| K_M_phase | K_M (mx:605), ph_dp_M |
| heat_def | ph_heat |
| dS_T_phases | ph_dS_T |
| dS_T_sum | ph_dS_T |
| fT_steps | ph_dS_T |
| T_constraint | NONE |
| dV_T | ph_dVdH |
| dH_T | ph_dVdH |
| sys_T_1 | ph_sys_T |
| sys_T_2 | ph_sys_T (sum of rows 2,3) |
| phi_T | NONE |
| heat_split | ph_sys_T (rows 2,3) |
| dp_dQ | ph_dp_T |
| dT_dQ | NONE |
| K_T_step | ph_S_T |
| F_C | NONE (F-hat_C inline) |
| dS_C_full | ph_dS_C |
| F12_zero | ph_F12 |
| dS_C_sum | ph_dS_C_sum |
| fC_steps | NONE (general form in mx:268-276, unlabelled) |
| dm_C | ph_S_C |
| K_C_phase | ph_S_C (and S_C, mx:732) |

## from E_frframework.md
| old label / tag | new label | note |
|---|---|---|
| P1 | mix_rule (G:13) | |
| P2, P3, P4, P5 | eq_alpha, eq_ml, eq_mg, eq_mv (G:18-27) | |
| P6 | eq_mom (G:30) | |
| P7, P8 | eq_El, eq_Eg (G:33, G:40) | |
| P9 | eq_stress (G:52) | |
| P10 | rate_P10 (G:87) | |
| P11 | inst_P11 (G:95) | |
| P12, P13, P14 | seq_M, seq_T, seq_C (C:298-300) | |
| relax_sys | relax_sys (G:106) | |
| rate_law | rate_law (G:113) | |
| gI | gI (G:119) | |
| vec_sys | vec_sys (G:131) | |
| b_def | NONE | b dropped by B1; identity inline at M:194-197 |
| C_coupled | C_diag (M:278) | |
| dSdt | dSdt (C:12) | |
| force_ode | force_ode (C:46) | |
| K_from_J | NONE | J-hat, B dropped by B1; content at M:446-447, J_cols M:521 |
| F_exp | F_exp (C:85) | |
| transfers | transfers (C:125) | |
| update | update_frozen (C:218) | |
| jump | jump (C:266) | |
| schur | schur (C:275) | |
