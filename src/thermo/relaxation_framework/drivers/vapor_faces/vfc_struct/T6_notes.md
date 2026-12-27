# T6 (lead, session 15): structured evaluator of the stiff 4x4 frozen step (NEXT 2)

System (vapor_faces.tex vfc_ode, vfc_L): dXi/dt = S J, J = J^B - L Xi, Xi = [T_l, T_g, -F_C, Y_v], S = S_Xi (V6, Schur on M),
M = dt S L. Plane rates from the conductances (chemical_rate.tex cr_R): Delta = U_l+U_g+T_l U_C sigma^2, sigma = sbar_v - s_l.

## 1. Rates factored out of L (derived; verified)
L = Dg B^T Gam B, Dg = diag(1,1,1/T_l,1), Gam = diag(g_lg, g_lc, g_gc, r_Bl, r_Bg, r_Bv),
  g_lg = A U_l U_g/Delta,  g_lc = A T_l U_l U_C/Delta,  g_gc = A T_l U_g U_C/Delta   (all >= 0, products only),
  B (6x4, rows = edges, cols = Xi):  lg [1,-1,0,0] (force F_T);  lc [sigma,-sigma,-1,0] (sigma F_T + F_C);
  gc [0,0,-1,0] (F_C);  Bl [1,0,0,0];  Bg [0,1,0,0];  Bv [0,0,0,1].
Reading: star network l--I--g plus a branch I--c of conductance T_l U_C sigma^2 (latent heat), interface node I eliminated by
the star-triangle transform; the triangle conductances are the three g's (no subtraction). Check: r_T = g_lg + sigma^2 g_lc,
r_CT = sigma g_lc/T_l, r_C = (g_lc+g_gc)/T_l, r_TC = T_l r_CT.
Consequence: the evaluator must take (A U_l, A U_g, A U_C, sigma, T_l), not (r_T, r_C, r_CT): recovering g_lg, g_gc from the
r's subtracts (r_T - sigma^2 g_lc, T_l r_C - g_lc).

## 2. Invariants (derived; verified)
E_k(M) = dt^k sum_{|E|=k, E subset of the 6 edges} (prod_{e in E} gam_e) det P[E,E],   P = B S Dg B^T (6x6, rate-free).
(Cauchy-Binet / push-through: E_k(S Dg B^T Gam B) = E_k(Gam P).) det P[E,E] = 0 unless the rows of B in E are independent
(dependent sets: {lg,lc,gc}, {lg,Bl,Bg}): matrix-tree form, E_4 = dt^4 det S det L with det L = r_Bv r_C [r_Bl r_Bg + Ah (r_Bl+r_Bg)].
Verified: drivers/vapor_faces/vfc_struct/fact_mp.py, random S and conductances (sigma of both signs), 40 digits: 1.5e-33.
Reduction (derived): C, B_v off -> E_1 = dt(a r_Bl + d r_Bg + S_T r_T) = 2 sig, E_2 = dt^2 det S (r_Bl r_Bg + r_T(r_Bl+r_Bg)):
exactly the sig and det of cf_closed2.
No stiff subtraction is left in E_k: each term = product of rates x one rate-free minor. Cancellation can only come from
minors of P of opposite sign.

## 3. Signs of the minors of P (derived in part; rest hypothesis to measure)
- det P[E,E] = det Kb(E)/K_MM, Kb(E) = bordered matrix [[K_MM, v Dg B_E^T],[B_E u, B_E K_FF Dg B_E^T]] of the pre-Schur K
  (order M, Bl, Bg, C, Bv; Schur determinant formula). V6: row and column Bl of K_FF hold only 1/C_vl, so K_FF = (1/C_vl) + gas 3x3.
- T_l = T_g, B_v affinity: P = T^2 B D1 G D1 B^T with G sym PSD (T2_notes item 3) -> every minor >= 0, every term of E_k >= 0,
  E_k to relative round-off at any spread.
- T_l != T_g or B_v Fick: off-diagonal node pairs enter with weights T_l^2 vs T_g^2 and row Y_v is not Hessian; minors may be
  negative. Hypothesis: the cancellation is bounded by thermodynamic ratios (C_v/C_p, (T_l/T_g)^2, Y_v-composition terms),
  never by rates and not by VF (thin-phase capacities scale whole rows; the l-g cross terms drop as V_thin, cf_cl_S).
  To measure: cancellation index kappa_k = sum|terms|/|E_k| and the double-vs-real(16) error of E_k, per decade of VF and Y_v.

## 4. Roots (design, derived)
Newton polygon of log E_k (k=0..4, E_0=1) splits the roots into scale groups; groups separated by a ratio >= rho_g (take 1e2)
are decoupled: the roots of group [j..j+m] are those of E_{j-1}..E_{j+m} normalised (relative error O(1/rho_g)), then refined
by Newton on the full quartic evaluated in the scaled form sum_k (-1)^k E_k lambda^{4-k} / (largest term) (only O(1) terms
comparable at a root -> relative accuracy kappa_k eps). Complex pairs only inside a group (2x2 closed form as cf_coefs).

## 5. Matrix function (design; hypothesis until tested)
Xi(dt)-Xi0 = (I - e^{-M}) w, <Xi>-Xi0 = (I - phi_1(-M)) w, w = Xi_inf - Xi0 (vfc_inf, closed form as in vfc_mod winf).
Push-through: f(M) w = f(0) w + X g(H) Y w with X = S Dg B^T Gam^{1/2}, Y = Gam^{1/2} B, H = Y X = Gam^{1/2} P Gam^{1/2}
(graded; rates only as the outer diagonal). Scaled form: D_e = (dt gam_e P_ee)^{1/2}, Ptil = unit-diagonal P; the grading is all
in D_e (capacity grading absorbed in P_ee).
Groups from 4: (a) groups with lambda dt >= 40 are relaxed: their contribution is the projection; (b) slow group: leading order
H_ss - H_sf H_ff^{-1} H_fs = D_s (Ptil/Ptil_ff) D_s, a rate-free Schur complement, no stiff subtraction; (c) the O(slow/fast)
correction by the block-decoupling (Riccati) iteration in the scaled variables, ratio <= 1/rho_g per sweep; (d) inside a
group (spread <= rho_g^3) the formed-matrix exponential (AX type) is accurate to ~eps rho_g^3 = 1e-10.
Open: fast group not aligned with an edge subset (mixed edges); choice of the edge basis on the cycles {lg,lc,gc}, {lg,Bl,Bg}.

## Next (after N1)
N2e stage 1 (driver): E_k from section 2 in double (P minors from double S^B, gam from conductances) vs real(16); kappa_k;
roots of section 4 vs real(16) eigenvalues, per decade of spread, VF, Y_v. Stage 2: section 5 after stage 1 passes.
