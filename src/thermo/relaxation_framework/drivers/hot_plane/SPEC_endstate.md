# Plane solved at the END state of the coupled face step (replaces the frozen block of get_plane), 2026-12-25
**Why.** The frozen block (Ah, f, invrC fitted to the fluxes at the start state) FAILS with face rates: 80 steps with negative entropy production, T_l down to 146 K, extra failures with many sub-steps. F_C is not linear in T_g, so a secant f fitted at 1800 K is wrong once T_g' has fallen. [hypothesis; this spec tests it]
**Idea.** vfc_solve already iterates on one scalar (dm). For a given dm the heat balance of the plane is linear in T_l', T_g'. So the plane is evaluated with T_l', T_g', p_g', Y_v' of the trial; only the conductances A*U_l, A*U_g, A*kap are fixed over the step. No rate matrix, no U_C.

## Equations (per cell volume; m = dm/dt; cpv, qv = cp, q of the vapor; h0 = e + (p_g0+p_j) v)
b = AUg z/(e^z-1), z = m cpv/AUg (plane_bern); den = AUl + b + m cpv = AUl + AUg*bern(-z) (plane_cond)
al = AUl b/den;  alp = AUl (b + m cpv)/den = AUl AUg bern(-z)/den;  Lam = AUl (cpv T_g0 + qv - h0)/den.   al, alp >= 0 always.
With x_k = T_k' - T_g0:  **Q_l = alp x_l - al x_g + Lam m**
**1. vfc_end_state**, heat system (a = dt al, ap = dt alp): 
  [A1+ap, -a; -ap, A2+a] [x_l; x_g] = [r1 + s1 dV; r2 + s2 dV]
  r1 = Cvl(T_l0-T_g0) + bl(TBl-T_g0) - Lam dm;  r2 = bg(TBg-T_g0) + (Lam + e + p_j v - ev) dm + epsB dB;  s1, s2 unchanged
  det = A1 A2 + a A1 + ap A2;  x_l = [(A2+a) r1 + a r2]/det;  x_g = [ap r1 + (A1+ap) r2]/det
  x_l - x_g = [(A2 - (ap-a)) r1 - (A1 + (ap-a)) r2]/det, with ap-a = dt AUl m cpv/den. Same with s for the parts per dV. Rest of the routine (volume, p_g', T') unchanged.
**2. Residual** (replaces G = dm invrC/dt - FC - f dTlg):
  T_I = (AUl T_l' + b T_g' - m (qv - h0))/den
  Y_I = 1 - (1-Y_v') exp(-m/(A kap)) (expm1 form; Y_I = 1 for pure vapor; Y_I < 0 -> x_I = 0);  p_I = x_v(Y_I) p_g'
  **G = R_v T_I ln(p_I + m sqrt(T_I)/(A K)) - { T_I [cpv ln T_I + qp_v - s_l] - [cpv T_I + qv - e - (p_g'+p_j) v] }**,  K = plane_K
  (p_v' cancels, so no singularity at Y_v' -> 0. At m = 0, G = -A_I.)
  Argument of ln <= 0: G = -big. T_I <= 0 or den <= 0: G = big for dm > 0, -big for dm < 0.
**3. vfc_evap_state** (m_l' = 0, m = ml/dt), Dl = rBl + alp, y = TBl - T_g0:
  x_g = [dt rBg (TBg-T_g0) + epsB dB + (e + p_j v - ev) ml + dt rBl (alp y + Lam m)/Dl] / (Cv + dt (rBg + rBl al/Dl))
  x_l = (rBl y + al x_g - Lam m)/Dl;  p_g' as now;  F = G of step 2 at this state. Dl = 0 (AUl = 0, rBl = 0): Q_l = 0, x_l = x_g.
  Gate in vfc_solve before the call: rBl + AUg > 0 or AUl = 0.
**4. Heat given by the liquid** (vfc_accumulate, dUT): h Q_l of the trial (new field of vfc_trial), Q_l from the formula above.
**5. Without chemical rate** (no air diffusion, kap <= 0 with Y_v < 1; or AUl+AUg = 0): dm = 0, al = alp = AUl AUg/(AUl+AUg).
**Inputs** of face_C_input: `plane=.true.` with AUl, AUg, A (interface area per volume), kap. Remove block, Ah, f, invrC and the rate part of get_plane; get_plane keeps mdot, TI, Ql, AI0. The present model (plane=.false.) must stay bit-identical.

## Entropy [derived]
Removing dm at the start state (e, v) of the liquid changes S_l by exactly -dm s_l; the heat and volume work then add at least their value at T_l' (S concave), likewise the gas. What is left is the identity of RESULTS.md with all states primed, whose terms are >= 0. The balance uses h0 with p_g0, the force p_g': error m v (p_g'-p_g0)(1/T_I-1/T_g), third order.

## Pass rule (written before any run)
Same matrix as test_f.f90 (items 1 to 4) plus sub-steps 4, 16, 64, 256 of item 4a:
1. plane=.false. bit-identical to the repository class.
2. dt -> 0: dm/dt and Q_l equal get_plane to 1e-6 relative at the 5 table states.
3. Near equilibrium (|T_g-T_l| = 1e-2 K and 1e-3 K): dm differs from the present model by an amount that falls with the temperature difference.
4. No failure that the present model does not have.
5. Mass and energy, faces included: 1e-12 relative.
6. Entropy production >= -1e-10 of |S| in every step.
7. One-step T_l' not more than 5 K below the lowest T_l of the same case with 64 sub-steps.
8. One step against 64 sub-steps: median and largest difference of dm not larger than those of the present model in the same test.
Any FAIL is reported with the full state, not repaired by a limiter.
