# T2 (lead, session 14): fixed-direction stiffness and stability of the frozen 4x4 system

Notation: x = [V_l,U_l,m_l,V_g,U_g,m_v,m_a] extensive cell state; S(x) cell entropy (concave, H = d2S/dx2 NSD);
D = frozen transfer directions (columns d_a, start state); y_a = d_a . grad S (+ constant reservoir part) = entropy affinity.

1. Fixed directions (derived). The update (vfc_update) moves the state along start-state directions (e_l, v_l of the start),
   so x = x0 + D x~ exactly and dy/dx~ = D^T H D =: -G, G symmetric PSD (M eliminated: Schur complement, still sym PSD).
   The actual force F_C = e_l + p_g v_l - T_g s_l - mu_v (current liquid state) differs from the fixed-direction force
   F_C^fd = (p_g v_l0 + e_l0 - mu_v) - T_g sigma_l(x_l), sigma_l = (p_l v_l0 + e_l0 - mu_l)/T_l, only in the liquid
   derivatives: by Gibbs-Duhem d(mu/T) = e d(1/T) + v d(p/T), sigma_l is stationary at the start, so
   d_b F_C^fd = 0 for liquid-only b, while d_b F_C = -F_T d_b s_l (+ F_M d_b v_l). Gas derivatives are identical.
   => V1 (K_CBl = 0, the -F_T d_T s_l part of K_CT removed) is the exact Jacobian of the actual forces along the
   directions the update uses. Not an ad-hoc drop. Applies also to the local coupled step of relax_igmix_max_ent_finite
   (coupled_coefs uses get_jac with these terms).

2. Affinity (Onsager) form (derived; classical, de Groot & Mazur): with L = R C^{-1} frozen (C R sym PSD by cr_block,
   faces L_Bk = r_Bk T_k T^B_k), y' = -G L y; G, L sym PSD => eigenvalues real >= 0 at EVERY state; linear-model entropy
   rate y^T L y >= 0. B_v (Fick in Y) is not of this form (vf_dS sign); fits only with L_v = r_Bv/(dy_Bv/dY)|_{T,p}, which
   adds a barodiffusion response (the Soret part vanishes when h^B is at T_g).

3. Temperature (Xi) form, the one the MT code uses (derived). Rows of S_Xi (cols Bl,Bg,C,Bv):
   T_l: T_l^2 G_Bl. ;  T_g: T_g^2 G_Bg. ;  -F_C: T_g G_C. - F_C T_g G_Bg.  (fixed directions) ;  Y_v: g^T (mass balance, not Hessian).
   L_Xi (Bl,Bg,C) is symmetrized by V = diag(1,1,T_l). With the F_C term dropped, M = W G L, W = diag(T_l^2,T_g^2,T_g),
   is similar to G Lam' N, Lam' = V^-1 (V L) V^-1 sym PSD, N = V W = diag(T_l^2, T_g^2, T_l T_g).
   N is scalar only at T_l = T_g. No conservative T-linear exchange can make L W symmetric when T_l != T_g
   (alpha T_l^2 = beta T_g^2 with alpha = beta). So the T-form has no stability guarantee for n >= 3 away from T_l = T_g:
   stability then rests on D-stability of G Lam' (which holds for 2x2: tr, det > 0, hence the MT closed form is safe).
   Sources of instability in V0: (i) -F_T d s_l term (removed by V1, fixed directions), (ii) weight mismatch (T_l/T_g)^2,
   (iii) F_C T_g G_Bg term in row C, (iv) B_v (Fick, row Y not Hessian). T1: V1 tests (i); V5 (T_l = T_g) removes (i),(ii);
   V3/V13 remove (iv) coupling; V4 removes all C.

4. True nonlinear frozen-rate dynamics: entropy (cell + reservoirs) is a Lyapunov function for T, C, B_l, B_g at every
   state (CR sym PSD; face heats). An unstable linearization is an artifact of linearizing T-linear laws in T far from
   equilibrium, not physics. Candidate if (ii) dominates: affinity form for the temperatures (frozen r T_a T_b), which
   changes the MT frozen dynamics: steady state = Fourier steady state with conductances scaled by T0_k/T_k per phase and
   T_l0 T_g0/(T_l T_g) for the plane -> O(dT_step/T) departure from the T-form (exact for constant C_v).

## T1/T1b results (verified: drivers/vapor_faces/vfc_stab/results_t1.txt; lead spot-checked T1b counts in the file)
Unstable % (Hurwitz, real(16), zero tol), set E: V0 4.23, V1 4.19, V5 (Tl=Tg) 3.61, V3 (rBv=0) 1.70, V4 (C off) 0.
Op3 = row C in affinity form, K(3,b) += (F_C/T_g) K(5,b), i.e. mdot = r_CT F_T + r_C T_g0 y_C (T_g factor of the force frozen):
V6 = V1+Op3: 0 in E, N, K; 3/50000 in D. V6z (rBv=0): 0 in all sets. V7 (+B_v affinity form): no gain (5 in D).
Theorem checks (Tl=Tg, V1+Op3, rBv=0 or B_v affinity): 0 in all sets -> derivation of item 3 verified.
Conclusion: cause = term (iii) F_C dT_g/T_g in row C (|F_C| ~ T_g (sbar_v-s_l) dT/T, comparable to the Hessian term).
Residual (3 draws, set D, Tl != Tg, B_v on): (ii) weights x dry composition stiffness, hypothesis; not dumped yet.
