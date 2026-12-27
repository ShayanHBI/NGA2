# P2: secant composition law of the frozen 4x4 step, compared with V_CB (real(16))

All in the notation of ~/Desktop/relaxation_framework/drivers/vapor_faces/vfc_t5d/vfc_t5d.f90 (types prob, seld, prm; xifun at 768,
build_prob 743, radau5 903, run_t5 1209, stab 382, make_draw 710, get_rates 292; refs and qp_expm in vfc_mod.f90 672, 586).
Order of the 4 variables Xi=[T_l,T_g,-F_C,Y_v], of the transfers xi=[Bl,Bg,C,Bv]. dt=1. Everything in real(16).

## Model
Common: d xi/dt = JB - L Xi, xi(0)=0; m_v=m_v0+xi_3+xi_4, m_a=m_a0-xi_4, m_g=m_g0+xi_3; Y0=m_v0/m_g0 (=pb%Yq0).
x(Y)=Y Rv/(Y Rv+(1-Y) Ra); RT=Rv*Tg0; dmuY=pb%dmuY; S=pb%S (V6, sel%Sx).
S3h = S(3,:) - dmuY*S(4,:)      (row 3 without its composition part; constant during the step)
V_CB (existing reference): Xi_3 = Xi0_3 + S3h.xi + RT[ln x(Y)-ln x(Y0)],  Xi_4 = Y0 + (Y-Y0),  Y=m_v/m_g; rows 1,2 linear.
V_sec (new, one unknown Y1 in (0,1)): linear constant-coefficient system Xi = Xi0 + Ssec(Y1) xi with rows 1,2 of S and
  t4      = [0, 0, 1-Y1, 1]/m_g0
  Ssec(4,:) = t4
  sig1    = RT*[ln x(Y1)-ln x(Y0)]/(Y1-Y0)   (limit dmuY as Y1->Y0; use a log1p form or a series so there is no cancellation)
  Ssec(3,:) = S3h + sig1*t4
 solved by the exponential (R2 form of refs: dXi = [exp(-Ssec L)-I]..., 5x5 augmented qp_expm). Residual of the unknown:
  R(Y1) = Y0 + dXi_4(Y1) - Y1 = 0.
 Then xi = Ssec^-1 dXi (cross-check on some draws by the 5x5 augmented exponential of d xi/dt = (JB-L Xi0) - L Ssec xi).
 Algebra (lead): m_g0(Y1-Y0)=(1-Y1)xi_3+xi_4 <=> Y1=m_v1/m_g1, so at the root Xi(dt) must equal xifun of V_CB at the same xi,
 m_v1=Y1 m_g1, m_a1=(1-Y1) m_g1, both positive iff m_g1>0. R(1)<0 when max(Y0,YB)<1.
V_sec with N equal sub-steps: L, JB, rows 1,2, S3h, RT frozen; at the start of sub-step n use the current Xi^n (Xi_4^n=m_v^n/m_g^n),
 m_g^n, Y^n, t4=[0,0,1-Y^{n+1},1]/m_g^n, sig1 between Y^n and Y^{n+1}, time dt/N; stop and flag if m_g<=0.
V_r (measures the error V_CB makes by freezing the plane rates): kinematics of V_CB, but the plane rates in L follow the state:
  Tl=Xi_1, Tg=Xi_2, FC=-Xi_3, hls = hls0 + xi_1/m_l0 with hls0 = h_v(Tg0) - Tg0*sigma0 - FC0, h_v(T)=cp_v*T+q_v (gas%cp(1), gas%q(1)),
  sigma = [h_v(Tg) - hls - FC]/Tg;   w=Tl*UC*sigma^2; Delta=Ul+Ug+w;
  rT=A*Ul*(Ug+w)/Delta; rC=A*UC*(Ul+Ug)/Delta; rCT=A*Ul*UC*sigma/Delta; rTC=Tl*rCT.   A, Ul, Ug, UC and all r_B constant.
  (v_l dp_g neglected in hls.) A, UC, m_l0=x0(3) are not in the bin files: rebuild them by rerunning only the serial make_draw sequence
  (same seed, set, 50000 draws; no refs), match by draw number and require d% of the bin to be identical. At t=0 the rates must equal the stored
  ones to 1e-12 relative and sigma must equal d%sigma. Integrate with the radau5 of the driver (Jacobian: add the rate derivatives, finite
  difference in real(16) is fine; or keep the frozen-rate Jacobian if the simplified Newton still converges).

## Data
Results of the last session (V_lin,V_C,V_B,V_CB end transfers, ierr) for every selected draw: ../t5d_bins/res_E_{1,2}.bin, res_D_{1..5}.bin
(read as run_t5 does with chunk<0; same type seld and compiler flags). Do not rerun V_CB. xi(:,4), ierr(4) are V_CB.
grp=1: R2 violates a bound; grp=2: every 100th bound-keeping draw. ALWAYS report grp 1 and grp 2, sets E and D, separately.

## Checks and what to report
C0 implementation: (a) Ssec(Y0)=S to double rounding; (b) at the root |Xi0+dXi - xifun_VCB(xi)| relative, max; (c) draws with rC=rCT=0:
   V_sec = V_CB to integrator tolerance; (d) convergence of N sub-steps to V_CB, N=1,2,4,...,64, ~300 draws spread over mu_C (ierr(4)=0):
   median and max error per N and observed order. If (d) does not converge to V_CB, stop and report: the implementation or the law is wrong.
C1 roots: robust bracketed solve in z=ln(Y1/(1-Y1)). No bracket found = report the draw numbers. On ~1500 draws per set scan R on ~180
   points of z (dense around z(Y0) and z(YB)), histogram of the number of sign changes. Also: number of R evaluations of a safeguarded Newton/secant
   iteration started from Y0 to reach |dY1|<=1e-10*min(Y1,1-Y1): median, 99 %, max.
C2 bounds: among V_CB ierr=0 draws: count m_v1<0, m_a1<0, m_g1<=0 of V_sec. Among V_CB ierr=4 (gas vanishes): how many have m_g1<=0.
   List every draw where the two disagree (draw, VF, S, mu_C, mu_Bv, m_g1/m_g0, V_CB m_g/m_g0).
C3 stability of Ssec(Y1) L at the root with stab: number of unstable draws; sign of det Ssec.
C4 draws with ||exp(-Ssec L)||_1<=1e-16 and no zero rate: max |Xi(dt)-Xi_inf|/s (wq of refs), limit 1e-10.
C5 law error on ierr(4)=0 draws: e_sec = max_k |xi_sec-xi_VCB|_k/sc_k, the same in Xi with s_k; the same for R2 (V_lin) and for V_r
   (e_r = V_r vs V_CB). V_r only on all grp 2 and every 10th grp 1 draw. Tables: median, 90, 99 %, max per decade of mu_C (= rC*|S(C,C)|*dt),
   and over all: fraction of draws with e_sec <= max(e_r,1e-8), median and 99 % of e_sec/e_r. List the 20 worst e_sec/e_r with their parameters.
   sc, s: as stored in seld.
