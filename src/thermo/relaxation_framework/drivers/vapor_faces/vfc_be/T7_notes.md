# T7 (lead, session 16): implicit cell step with C and face transfers (agreed by the user 2026-12-22, replaces the exponential when C is on)
IN THE TEX since session 17 (sec_vf_C), with other symbols: Y^1 = Y_v', S_sec = S_Xi(Y_v'), sigma_1 = (Delta mu_v/Delta Y_v), R = \mathcal{Y}. The tex wins.

"Implicit" = the 4x4 step of ONE cell, neighbours frozen at the start state. Not the global `Heat step : implicit` of NGA2 (which is not extended).
Symbols: vapor_faces.tex vfc_vars, vfc_ode, vfc_L (Xi=[T_l,T_g,-F_C,Y_v], xi = transfers of [B_l,B_g,C,B_v] over dt = dt*Jbar), S = V6 S_Xi.
sigma_1, S_sec, m_g^1 are working names; define them in the tex (sigma clashes: sbar_v - s_l in T6; choose with the user).

## 1. End state with the exact composition (derived; verified numerically)
m_g^0(Y^1-Y^0) = (1-Y^1) xi_C + xi_Bv  <=>  Y^1 = m_v^1/m_g^1,  with m_v^1=m_v^0+xi_C+xi_Bv, m_a^1=m_a^0-xi_Bv, m_g^1=m_g^0+xi_C.
So Xi^1 = Xi^0 + S_sec(Y^1) xi exactly, S_sec = S except
  row Y_v:   t = [0,0,1-Y^1,1]/m_g^0
  row -F_C:  S_3 - (dmu_v/dY_v)^0 S_4 + sigma_1 t,   sigma_1 = R_v T_g^0 [ln x_v(Y^1)-ln x_v(Y^0)]/(Y^1-Y^0).
Y^1 -> Y^0 gives V6 back. p_g, T_g parts of mu_v stay linearized. Consequence: m_v^1=Y^1 m_g^1, m_a^1=(1-Y^1) m_g^1: both positive iff m_g^1>0.

## 2. Step (derived)
xi = dt J(Xi^1) = dt (J^B - L Xi^1)  =>  [I + dt L S_sec(Y^1)] xi = dt (J^B - L Xi^0),  one scalar equation R(Y^1)=Y^0+t.xi-Y^1=0 on (0,1).
Exact here (only the end state enters); with the exponential the same S_sec is only an approximation (path inside the step).
Determinant: det(I + dt L S_sec) = 1+E_1+E_2+E_3+E_4 with the E_k of T6_notes.md sec. 2 (products of conductances x rate-free minors).
Existence: at Y^1=1 row t keeps only B_v, Y relaxes towards Y^B, R(1)<0 if max(Y^0,Y^B)<1; as Y^1->0 sigma_1->inf, t.xi->0 (r_C>0), R->Y^0>0;
 with det>0 on (0,1) R is continuous, so a root exists. Uniqueness: NOT proven. det>0 everywhere: hypothesis (not proven for T_l != T_g / Fick).
Faces: face heats and vapor use the END values T_k^1, Y_v^1 in place of the means <T_k>, <Y_v>; then vfc_update and the M restoration as in the tex.
Stiff limit: Xi^1 -> Xi_inf of vfc_inf. Second law: S concave => S(x^1)-S(x^0) >= y(x^1).(x^1-x^0) = dt F.CRF >= 0 for EOS end forces; with the
 linearized end forces only up to the linearization (same status for the face terms, B_v as after vf_dS).

## 3. Limits of the step (state them in the tex)
- First order: at dt = tau it relaxes 1/2 instead of 1-1/e. N_sub is the remedy. Changes standing decision B2b for C on only.
- C off keeps the closed forms (cf_closed2, vf_sol): the two time laws differ by O((dt/tau)^2), so C-on with r_C->0 does not reduce to the C-off form.
- Receiver cap vf_Hrec uses beta_v=e^{-x_3} (C off): redo with the implicit factor 1/(1+x_3) (open).
- m_g^1 <= 0 = complete condensation: needs the end-state rule (NEXT 2 of the handoff).

## 4. Evidence (chk_be.py, independent mpmath, 14 HARD draws of vfc_t5d; a sanity check, not a validation)
One root and min det > 0 (on the z grid) in all 14, incl. draws where the exponential secant had no root (E 2266), five roots (E 969) or was unstable
(E 542, 46780). xi = dt J(Xi^1) to <= 6e-16. Error vs V_CB: 3e-15 ... 0.19 (E 46780; secant exponential 0.039), 0.60 (E 18109; exponential 0.41).
Condensation flag not always that of V_CB: E 936 agrees (gas survives), D 12070 says vanished while V_CB keeps 0.6 % of the gas.
Run: python chk_be.py <this folder> (chk.py = secant exponential; secant_reduced.py = C + B_v only).
