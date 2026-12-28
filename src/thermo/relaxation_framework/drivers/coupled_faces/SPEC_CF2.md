# SPEC_CF2 — driver round 2: closed form of the frozen step, CF-0 held-back heat, N_sub (lead, 2026-12-21)

Round-1 files in this folder stay as they are (SPEC_CF.md rules apply: NGA2 style, real(WP), no edits under
~/Repositories/NGA2 or ~/Repositories/NGA2/src/thermo/relaxation_framework/refs/local_rates, Write/Edit tools for files in ~/Desktop, foreground runs only, report numbers).
BUILD dir (objects, .mod, exes, output): `/private/tmp/claude-501/s/804938502396/scratchpad/cf_build` (absolute -J; never -J.).
Theory: `sections/coupled_faces.tex`, labels cf_cl_ode, cf_cl_S, cf_cl_mean, cf_cl_phi, cf_cl_mu (subsection sec_cf_closed);
also cf_step, cf_dQ, cf_SB_entries. Python prototype of the closed form: `/private/tmp/claude-501/s/804938502396/scratchpad/cf_closed_mp.py`
(read it; port to Fortran). Add new files; do not overwrite round-1 sources except where stated.

## 0. New module procedures in `cf_tools.f90` (append; keep old ones)
`cf_closed(a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)`, pure, real(WP):
- Ŝ=[[a,b],[c,d]] (S^B entries B_l,B_g), detS = det Ŝ supplied by the caller (for fixed volume: a=1/Cvl, d=1/Cvg, b=c=0,
  detS=a*d). L=[[rBl+rT,-rT],[-rT,rBg+rT]], g=[rBl*TBl, rBg*TBg], q0=g−L T0, u=dt*Ŝ q0, M=dt*Ŝ L.
- detM=dt^2*detS*(rBl*rBg+rT*(rBl+rBg)); mu1=(trM+sqrt(max((M11−M22)^2+4 M12 M21,0)))/2; mu2=detM/mu1 (mu2=0 if mu1=0).
- phi1m(mu)=−expm1(−mu)/mu, phi2m(mu)=(expm1(−mu)+mu)/mu^2 for mu>1; Taylor sum_n (−mu)^n/(n+n0)!, n=0..24 (n0=1,2) for mu<=1; mu=0 → 1, 1/2.
- If mu1==mu2 (or mu1<=0): P_n=phi_n(−mu1) I. Else D_n=(phi_n(−mu2)−phi_n(−mu1))/(mu1−mu2); P_n=phi_n(−mu2) I − D_n (M−mu2 I).
- Tlm,Tgm=T0+P_2 u (means); Tl1,Tg1=T0+P_1 u (ends); transfers from the means: dUBk=dt*rBk*(TBk−Tkm), dUT=dt*rT*(Tlm−Tgm).
`cf_ref16(a,b,c,d,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tlm,Tgm)`: independent reference in real(16): augmented 4x4 matrix
[[−dt Ŝ L, dt Ŝ q0, 0],[0,0,1],[0,0,0]] (as the python prototype, Mx), exponential by scaling-and-squaring with Taylor order 30
(squarings chosen so the scaled norm <0.5), means = T0 + E(1:2,4). Returns real(WP) means.

## 1. R2a — closed form vs real(16) (new program `test_cf_closed.f90`; units only, no EOS; seed fixed)
Cases, 2e5 each unless noted; error = max|T_m(closed or old) − T_m(ref16)| / max(range{T0,TB},1e-300), binned by
s=max(mu1) in decades 1e-8..1e14 (report the max per bin):
(A) fixed volume: C_v 10^U(−8,4), rates*dt/C_v 10^U(−8,14) independent for rT,rBl,rBg (each switched off with prob 0.1),
    T0,TB U(280,400). Methods: closed form; round-1 `cf_fixedV_step` with class scaling (expm/phi1 as in round 1)
    and uniform scaling (round-1 diagnostic cf_uscale); report all three.
(B) coupled Ŝ: κ_l,κ_g=10^U(2,10) with κ_g/κ_l ∈ 10^U(−5,5), ε_k=U(0,0.99) or 1−10^U(−6,−1); C_v 10^U(−2,3); Γ_k=U(0.3,3);
    a,d from cf_cl_S, b=Γ_lT_lΓ_g/(V_lV_g K_MM), c=b T_g/T_l (build V_k from ε_k,κ_k,C_v,Γ,T: V_k=Γ_k^2 C_vk T_k/(ε_k Ks_k) with Ks_k=κ_k V_k →
    simply choose V_k=10^U(−4,0) and derive Ks_k=κ_kV_k, then set Γ_k^2=ε_k V_k Ks_k/(C_vk T_k)); detS from cf_cl_S; rates as in (A).
    Also report the max relative difference of detS vs a*d−b*c.
(C) near-degenerate: Ŝ=diag(1/C,1/C)(1+δ1, 1+δ2) with δ 10^U(−14,−2) random sign, plus b=c=δ3*(1/C) with δ3 10^U(−14,−2);
    rBl*dt/C=rBg*dt/C=x 10^U(−3,6), rT=0 or x; and the exact repeated case δ=0. Report max error and number of NaN/negative-mu results (must be 0).
(D) exotic: rBl=rBg=0 (exchange only); rT=0; all rates 0 (means = T0); report max error.
Pass: (A)-(D) closed form error < 1e-10 for s<=1e14 (report where it first exceeds 1e-12); no NaN; mu2>=0.
Also report the P1 comparison: old class-scaling error in the same bins (round-1 numbers: 2e-9, 1e-6, 3.5e-2, 2.9).

## 2. R2b — closed form inside CF (EOS and networks)
- `cf_eos.f90`: add `cf_cell_step_cl` = `cf_cell_step` with the 3x3 phi1 step replaced by cf_closed (a,b,c,d from cf_SB / cf_cl_S,
  detS from cf_cl_S formula using κ,ε at the restored state; means as in cf_step/cf_dQ; same update and M restore). Keep the old routine.
- Rerun V1(a) (pass <1e-12 vs class), V3 and V4(a),(b) (same seeds/draws as round 1, class and uniform scaling rows replaced by one closed-form row) in a new
  program `test_cf_eos2.f90`; report: max |closed − old uniform| of end T_l,T_g,V_l on the states where both are healthy; ierr counts; energy error;
  excess; the V3 cases that failed with class scaling (a=1e-2,1e-4 at x_g=1e4,y=1e4) and the state with F_T~1e-14 (T_l=T_g): ierr and deviation from the reference.
- `cf_net.f90`: add method CF with part A = cf_closed (a=1/Cvl,d=1/Cvg,b=c=0, fixed volume); new program `test_cf_net2.f90` rerunning V2 T1–T5 for
  M5, CF(closed), CF-0(closed); table of E[%] as round 1 and |CF(closed) − CF(round-1)| max over cells (expect <1e-9 of range).

## 3. R2c — CF-0 held-back heat (networks, fixed volume, closed form) — `test_cf_net2.f90`
On SPEC_S3 T2 (tilted 1:2), T3 and T4 (random networks, the round-1 seeds), for CF (cap tr_beta) and CF-0 (cap exp(−(R_T+r_Bk)Δt/C_vk)):
(i) bound violations of the "Conservation and boundedness" statement (count of cell-phases, max excess/range) — round 1: CF 45 cell-phases, max 2.4e-2;
(ii) over interfacial–interfacial faces: fraction of faces where the cap binds (H<H^F) for CF and CF-0; the heat held back
    HB = sum over those faces of (H^F−H)|T_nb−<T_k>| divided by sum of H^F|T_nb−<T_k>| (<T_k> from the run), per method;
(iii) accuracy: E[%] (as round 1) of M5, CF, CF-0 vs the network exact solution, for N∈{2,4,8}, D∈{1e-3,1e-2,0.1}; energy ≤1e-12 relative in every run (pass).
Report per test the three numbers per method; no interpretation.

## 4. R2d — N_sub and volume-by-restore on the ierr=5 states — `test_cf_eos2.f90`
Take from V4(b) (round-1 draws, closed form) the states with ierr/=0 for CF (closed). Variants, each reported as: count still ierr/=0, max range excess,
max relative energy error, max |p_l−p_g|/p:
(a) CF with N_sub=1,2,4,8,16,32 equal sub-steps (dt/N each; T^B_k, r fixed; the cell keeps its updated state between sub-steps; neighbours' heat = sum of
    sub-step face heats using each sub-step's <T_k>).
(b) CF-nov: heats applied (U_l+=dU_Bl, U_g+=dU_Bg, exchange dU_T moved from liquid to gas) with the volume change δV_l of cf_step NOT applied; the M restore
    (class) then sets the volumes. Report also |ΔT_k(fixed V) − ΔT_k(CF)| on the healthy states, and the fixed-V temperature change of each phase divided by
    the heat/C_vk (the "up to γ×" check).
(c) CF-nov with N_sub=1,4.
Also run (a),(b) on the 56 V3 cases with metzler false.

## 5. Planted faults on the closed form (a new switch in cf_closed via a module integer `cf_fault`, 0 = off)
G1 mu2 and mu1 swapped in the Newton formula (D_n sign); G2 phi2 replaced by phi1 in the mean; G3 detS taken as a*d (no −bc); G4 Taylor threshold at mu<=1
replaced by direct formula for all mu. Table: which of R2a (A–D), R2b, R2c catches each (use quick sizes).

## 6. Deliverables
Makefile targets `closed`, `eos2`, `net2`, `faults2`, `results2` (append to the round-1 Makefile; do not break `all`). Files: `results_cf2.txt` (all tables),
`notes_cf2.txt` (departures, one line each; run times). Final reply ≤ 40 lines: pass/fail per item, the key numbers, file paths. No physics discussion.
