# T9 start: complete evaporation in the implicit step (written at the end of session 18; nothing here is in the tex)

Goal: a rule that stops the step at m_l = 0, the counterpart of the complete condensation (vfc_cond to vfc_condT in sections/vapor_faces.tex).
Labels: only the first item is measured; the rest are the lead's first thoughts (hypothesis), to be derived.

1. Case (measured, last lines of seed.py): alpha_g = 0.9999, T_l = 350 K, T_g = 900 K. The residual of vfc_root (left minus right) tends to a finite negative
   value as m_l' -> 0 (-9.45 R_v T_g^0): no root with m_l' > 0, so the liquid is used up within the step.
2. Limit m_l' -> 0 of the equations. dm_l = m_l^0, m_g' = m_g^0 + m_l^0, and vfc_comp gives Y_v' directly. In vfc_vol, dV_l/(m_l' v_l) must stay finite, so
   dV_l -> 0 and V_g' = V, p_g' = (m_v' R_v + m_a' R_a) T_g'/V: no quadratic. In vfc_heat C_v,l' = 0, so the first line is algebraic in T_l'; it needs r_Bl + Ah > 0.
3. Stopped step dt': vfc_root at m_l' = 0 with dt' as the unknown. The left side m_l^0/(dt' r_C) -> +infinity as dt' -> 0 and is below the right side at dt, so a
   solution exists if the right side stays bounded. Unlike condensation, Y_v' is explicit and dm_Bv is not fixed by the masses.
4. End state (pure gas) from the conserved quantities: V_g = V, m_v = m_v^0 + m_l^0 + dm_Bv, m_a = m_a^0 - dm_Bv,
   U_g = U_l^0 + U_g^0 + p_j V_l^0 + dU_Bl + dU_Bg + h^B dm_Bv. Without faces this must reduce to complete_evap (app_nucleation.tex, sec_nuc_evap).
5. Acceptance: a liquid seed at (p_g + p_j, T_g) must not grow, g_l >= mu_v (FC_evap). The step stops with evaporation still driven at (T_l', T_g'), but the seed is taken at
   T_g: if T_l' > T_g' (hot liquid) this does not follow and has to be checked.
6. Rest of the step, dt - dt': the cell has gas faces only (B_g, B_v): closed forms with C off in one phase, at fixed V. Check vf_Y and the counterpart of vfc_condT.
7. To decide: what the liquid faces do. r_Bl is held at its start value while the liquid vanishes, so T_l' at m_l' = 0 is set by T_l^B and Ah.
8. Existence statement of sec_vf_C ("two exceptions") and algorithm.tex step 6 then need the second exception closed.
Code: dbl.py returns 1e300 for m_l' <= 0 (endl=True); the limit of item 2 has to be added there for a check on a few states.
