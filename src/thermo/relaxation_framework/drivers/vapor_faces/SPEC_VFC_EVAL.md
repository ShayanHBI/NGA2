# SPEC_VFC_EVAL — evaluation of the 4x4 frozen step of sec_vf_C (lead, 2026-12-21, session 13)

Goal: measure two candidate evaluations of the frozen step of vapor_faces.tex sec_vf_C (eqs. vfc_ode, vfc_L, vfc_inf,
"Frozen step and update") against real(16) references, on EOS states, and report numbers only. Protocol follows
`drivers/coupled_faces/SPEC_CF3.md` R3a (test_cf_closed3: real(16) references built from the rates, w-form, scaled error).

## Rules
- Sources, Makefile, this spec, `results_vfc.txt`, `notes_vfc.txt`: `~/Desktop/relaxation_framework/drivers/vapor_faces/vfc_eval/`.
  The Bash sandbox cannot write in ~/Desktop: create files there with the Write tool; copy the final output into
  `results_vfc.txt` with the Write tool.
- Objects, .mod, executables, output ONLY in `BUILD=/private/tmp/claude-501/s/465480184844/scratchpad/vfc_build`
  (absolute `-J$(BUILD)/mod`, never `-J.`). Do NOT edit anything under ~/Repositories/NGA2 or other driver folders.
- NGA2 Fortran style (real(WP), 1.0_WP, 3-space indent, .eq./.ne., no spaces around operators, 1-line comments).
  real(16) for references: `integer, parameter :: QP=selected_real_kind(30)`.
- Foreground runs only, each run under 10 min (reduce draws if needed, minimum 1e4 per set; say so in notes).
- Reuse (copy, cite source in one comment line): Makefile THERMO list and EOS setup of `vf2/Makefile`, `vf2/test_vf2.f90`
  (EOS setup, state generator, `kan` = analytic 6x6 K^B in order M,T,C,Bl,Bg,Bv, `auxt` fields); `cf_closed2` from
  `../coupled_faces/cf_tools.f90` (compile that file from its place, read-only, or copy it).
- Scope: phase temperatures < 647.096 K; skip and count states outside. Near-pure cells ARE in scope (VF down to 1e-5).

## 1. Data per draw (common to every method)
State as vf2 but at pressure equilibrium: p_g=p_l-p_j, p_I=p_l, h^B as vf2. `kan` gives K (6x6, double).
- S^B (5x5, order T,C,Bl,Bg,Bv): Schur on M, S_ab=K_ab-K_aM*K_Mb/K_MM, computed in real(16) from the double K, then
  rounded to double. This double S^B is THE data. S_Xi = its block in rows/cols (Bl,Bg,C,Bv), in this order.
- Side report (implementation info only): max over draws of |S^B(double Schur in double) - S^B| / |S^B| per entry.
- Xi0=[T_l,T_g,-F_C,Y_v] (F_C = st%glg-st%gv at the state, as vf2), T^B_k=T_k+U(-50,50) K, Y^B=10^U(-4,log10 0.95).
- Plane rates (eq. cr_block of chemical_rate.tex): sigma=sbar_v-s_l (axx%sbar-axx%sl), D=Ul+Ug+T_l*UC*sigma^2,
  r_T=A*Ul*(Ug+T_l*UC*sigma^2)/D, r_C=A*UC*(Ul+Ug)/D, r_CT=A*Ul*UC*sigma/D, r_TC=T_l*r_CT,
  det_TC=r_T*r_C-r_TC*r_CT=A^2*Ul*Ug*UC/D (use this closed form), Ah=A*Ul*Ug/(Ul+Ug).
  Draw Ul/Ug=10^U(-6,6), kappa=T_l*UC*sigma^2/(Ul+Ug)=10^U(-6,6); then scale A so that mu_T=dt*S^B_TT*r_T hits its target.
- Face rates: r_Bk from mu_Bk=dt*S^B_{BkBk}*r_Bk (k=l,g,v). dt=1.
- Switches: plane off (A=0, all four plane rates 0) with prob 0.1; C off (UC=0) with prob 0.15; each face off with prob 0.15.
- R^B (5x5, order T,C,Bl,Bg,Bv): block [[r_T,r_TC],[r_CT,r_C]] in (T,C), diag(r_Bl,r_Bg,r_Bv).

## 2. References (real(16))
- R2 (truth): Xi-form. L_Xi of eq. vfc_L built in real(16) FROM THE RATES (r_Bl+r_T summed in real(16)), J^B of vfc_L,
  S_Xi converted to real(16). B=[[-dt*S_Xi*L_Xi, dt*S_Xi*J^B],[0,0]] (5x5). Xi(dt)=top of exp(B)[Xi0;1];
  <Xi> = top of the 6x6 exp([[B,z0],[0,0]]) last column, z0=[Xi0;1]. No w needed.
- R1 (floor): transfer form with the double S^B as given. X=dt*S^B*R^B formed in real(16), F0=[T_l-T_g,F_C,T^B_l-T_l,
  T^B_g-T_g,Y^B-Y_v] in real(16); F(dt)=exp(-X)F0, <F> = augmented 6x6 exp([[-X,F0],[0,0]]) last column;
  read Xi: T_l=T^B_l-F_Bl, T_g=T^B_g-F_Bg, Xi3=-F_C, Y_v=Y^B-F_Bv.
- real(16) expm: scaling and squaring, Taylor order 30, ||.||_1 scaled to <=1/2. Self-check on 1 % of draws with s+3 and
  order 40: report max difference.
- Floor of a draw = scaled |R1-R2| (scale below).

## 3. Candidates (double precision; all receive only the data of section 1)
**A (expm1 form, transfer space).** X (5x5) with columns X(:,T)=dt*(S(:,T)*r_T+S(:,C)*r_CT),
X(:,C)=dt*(S(:,T)*r_TC+S(:,C)*r_C), X(:,Bk)=dt*S(:,Bk)*r_Bk (rates never added to each other). s=max(0,ceiling(log2(||X||_1/0.5))),
Y=X*2^-s (exact). Phi=sum_{k=1..14}(-1)^{k+1}Y^k/k!, Gb=sum_{k=1..14}(-1)^{k+1}Y^k/(k+1)! (Horner). Then s times:
Gb<-Gb+0.5*(Phi-Gb*Phi) (with the old Phi), Phi<-2*Phi-Phi*Phi. Then Phi=I-exp(-X), Gb=I-int_0^1 exp(-tX)dt.
Delta Xi(dt) = [(Phi F0)_Bl,(Phi F0)_Bg,(Phi F0)_C,(Phi F0)_Bv]; <Xi>-Xi0 the same with Gb. F0 as in R1.
**A-T:** as A, with row T and column T of S^B replaced by fl(row Bg-row Bl), fl(col Bg-col Bl) (relations formed in double).
**B (CRAM-16, IPF form, w-form, Woodbury in transfer space).** Coefficients (Pusa 2016 IPF, verbatim from OpenMC v0.13.0
`openmc/deplete/cram.py`; lead checked: max|r(-x)-e^-x| = 4.5e-16 on x in [0,1e16], 9e-16 at arg 0.1 rad, 5.5e-14 at 0.3):
```
alpha (8): 5.464930576870210e+3-3.797983575308356e+4i, 9.045112476907548e+1-1.115537522430261e+3i,
           2.344818070467641e+2-4.228020157070496e+2i, 9.453304067358312e+1-2.951294291446048e+2i,
           7.283792954673409e+2-1.205646080220011e+5i, 3.648229059594851e+1-1.155509621409682e+2i,
           2.547321630156819e+1-2.639500283021502e+1i, 2.394538338734709e+1-5.650522971778156e+0i
theta (8): 3.509103608414918+8.436198985884374i, 5.948152268951177+3.587457362018322i,
          -5.264971343442647+16.22022147316793i, 1.419375897185666+10.92536348449672i,
           6.416177699099435+1.194122393370139i, 4.993174737717997+5.996881713603942i,
          -1.413928462488886+13.49772569889275i, -10.84391707869699+19.27744616718165i
alpha0 = 2.124853710495224e-16
IPF for exp(A)v: y=v; for j: y=y+2*Re(alpha_j*(A-theta_j I)^{-1} y); result alpha0*y.   Here A=-M, so
y=y-2*Re(alpha_j*(M+theta_j I)^{-1} y).
```
- w=Xi_inf-Xi0 with Xi_inf of eq. vfc_inf in double, cancellation-free: detLT=r_Bl*r_Bg+Ah*(r_Bl+r_Bg),
  T_inf from cf_cl_Tinf with Ah in place of r_T, T_inf_l-T_inf_g=r_Bl*r_Bg*(T^B_l-T^B_g)/detLT,
  Xi3_inf=(Ul*sigma/(Ul+Ug))*(T_inf_l-T_inf_g) (=-F_C_inf), Y_inf=Y^B. Degenerate: r_Bv=0 -> Y_inf=Y_v0; r_C=0 -> Xi3_inf=Xi3_0;
  detLT=0 -> rules of cf_cl_Tinf (Ah in place of r_T): Ah>0 and both faces off -> T_inf_l=T_inf_g=T_l0 (then Xi3_inf=0);
  plane off -> T_inf_k=T^B_k if r_Bk>0 else T_k0.
- (M+theta I)^{-1}v with M=dt*S_Xi*L_Xi NEVER formed: active set Ac of transfers with nonzero rate (plane off drops T,C;
  C off drops C). Solve (theta*(dt*R_Ac)^{-1}+S^B_{Ac,Ac}) z=(G v)_Ac, G v=[v2-v1,v3,v1,v2,v4] (order T,C,Bl,Bg,Bv);
  (M+theta I)^{-1}v=(v-P*S^B(:,Ac)*z)/theta, P = rows (Bl,Bg,C,Bv). (dt R)^{-1} of the (T,C) block from det_TC closed form.
  Complex 5x5 LU with partial pivoting, one LU per pole, shared by the two sequences below.
- End: IPF on v=w gives E=exp(-M)w; Delta Xi(dt)=w-E.
- Mean: augmented IPF (Maug=[[M,-w],[0,0]]) starting from (v,s)=(0,1): per pole b=s/theta, a=(M+theta I)^{-1}(v+w*b),
  (v,s)<-(v,s)-2*Re(alpha_j*(a,b)); W w=alpha0*v; <Xi>-Xi0=w-W w.
**B-T:** as B with the T row/col of S^B formed by differences as in A-T.
**G (baseline, current generic step):** formed M=dt*S_Xi*L_Xi and L_Xi in double, Xi(dt), <Xi> by the augmented
double expm of `cf_tools.f90` (cf_expm/cf_phi1_mean style) on [[-M, dt*S_Xi*J^B],[0,0]].
**Faults (show the tests catch the two mechanisms):** FA = A with Phi=I-E, E by plain Taylor+squaring of exp(-Y) (mechanism i);
FB = B with (M+theta I) formed from L_Xi in double and solved directly in 4x4 (mechanism ii).

## 4. Error measures (per draw, per method)
- Scale s_i=max(|DXi_ref,i(dt)|,|<DXi>_ref,i|,|w_ref,i|,1e-300), DXi_ref=Xi_R2(dt)-Xi0, w_ref from R2 data (real(16) solve
  of L_Xi, or the degenerate rules in real(16)).
- e_Xi = max over i=1..4 and over {end, mean} of |Xi_method,i-Xi_R2,i|/s_i.
- e_J: net transfers dtJ=S_Xi^{-1}*DXi(dt) (double LU) vs real(16) S_Xi^{-1}*DXi_R2; scaled by (|S_Xi^{-1}| s)_i, max over i.
- Bins: decade of mu_max=||X||_1 (dt=1) from 1e-6 to 1e14; also, for A and B, decade of C_vl/C_vg and of Ul/Ug.

## 5. Sets (target 5e4 draws each)
- E general: VF=10^U(-5,0) mirrored (half the draws use 1-VF), vf2 ranges otherwise (p_l [1e5,5e6], T 280-450 K,
  Y_v=10^U(-4,log10 0.95)); mu_T,mu_Bk=10^U(-6,14) each.
- N near-pure: VF or 1-VF = 10^U(-5,-3); rates as E.
- D dry cell: Y_v=10^U(-4,-3), Y^B=10^U(-2,-0.3), mu_Bv=10^U(0,14), others as E.
- K stiff bimodal: each mu independently 10^U(-6,-2) or 10^U(10,14).
- X reduction: C off and r_Bv=0 forced: T rows of A, B, R2 vs `cf_closed2` (a,b,c,d = S_Xi(1:2,1:2), detS real(16) det
  of that block rounded, ST=S^B_TT): max |diff|/range (range of T_l0,T_g0,T^B_l,T^B_g), end and mean.
- Count of draws where M has complex eigenvalues: LAPACK dgeev via `-framework Accelerate` on M (rounded from real(16));
  if linking fails, skip and say so.

## 6. Report
results_vfc.txt: per set and method (A, A-T, B, B-T, G, FA, FB): max e_Xi, 99.9th percentile, max e_J, NaN count;
max e_Xi per mu decade; floor max and 99.9th percentile per set; worst-3 draws of A and of B (mu_T, mu_Bl, mu_Bg, mu_Bv,
r_C on/off, VF, Y_v, Ul/Ug, kappa, floor); worst bins of A by C_vl/C_vg and Ul/Ug; X-set diffs; reference self-check;
complex-eigenvalue count; side report of section 1; time per call (ns) of A, B, G, cf_closed2 (loop of 1e5 calls, -O2).
Pass for a method: max e_Xi <= max(1e-12, 10*floor of that draw) in every set and decade, no NaN, X-set diff <= 1e-12.
notes_vfc.txt: departures from this spec, run times. Final reply <= 40 lines: pass/fail per method and set, key numbers.
