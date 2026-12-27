# SPEC_CF3 — driver round 3: unified 2x2 closed form, net-heat cell update (lead, 2026-12-21)

Standing rules of SPEC_CF.md / SPEC_CF2.md apply (NGA2 style, real(WP), Write/Edit for ~/Desktop files, BUILD
`/private/tmp/claude-501/s/804938502396/scratchpad/cf_build`, absolute -J, foreground, numbers only, no repo edits).
Keep every round-1/2 routine; add new ones.

## Reference prototype (port literally)
`/private/tmp/claude-501/s/804938502396/scratchpad/cf_unified.py`: functions `g`, `phi1`, `phi2`, `coefs`, `closed`.
Math (all real except the complex branch):
- M=dt*Ŝ*L, N=M−σI, σ=tr/2 with tr=dt*(a*rBl+d*rBg+rT*S_T), S_T=a+d−b−c (take S_T=S^B_TT from cf_SB for EOS states);
  det=dt^2*detS*detL, detL=rBl*rBg+rT*(rBl+rBg); d2=N11^2+M12*M21 (any sign).
- T∞: detL>0 → adj(L)g/detL (positive weights); detL=0 and rT>0 → (Tl0,Tl0); rT=0 → T∞_k=TB_k if rBk>0 else Tk0. w=T∞−T0.
- e^{-M}: d2>1: m1=σ+sqrt(d2), m2=det/m1, δ=(m1−m2)/2, b0=(e^{-m2}−e^{-m1})/(2δ), c0=−(expm1(−m1)+expm1(−m2))/2;
  else ch=cosh(δ) or cos(ω), sh=sinh(δ)/δ or sin(ω)/ω (series 1+d2/6+d2²/120 below 1e-4), chm1=2sinh²(δ/2) or −2sin²(ω/2),
  b0=e^{-σ}sh, c0=−expm1(−σ)ch−chm1.
- φ1: dmin=1e-3*max(1,σ). d2>dmin²: real m1,m2 as above, b1=(φ1(−m2)−φ1(−m1))/(2δ), c1=(m1φ2(−m1)+m2φ2(−m2))/2.
  d2<−dmin²: z=(−σ,−ω) complex, b1=−Im φ1(z)/ω, c1=Re(−zφ2(z)). Else: G_j=g_j(σ)=∫0^1 t^j e^{−σt}dt (σ<=1 series 30 terms;
  σ>1 upward recursion from −expm1(−σ)/σ), b1=G1+d2G3/6+d2²G5/120+d2³G7/5040, c1=σφ2(−σ)−(d2G2/2+d2²G4/24+d2³G6/720).
  φ1,φ2 complex: series (25 terms) for |z|<1, closed form otherwise.
- Means ⟨T⟩=T0+c1 w+b1 N w; ends T(dt)=T0+c0 w+b0 N w; net heats Q=Ŝ^{-1}(T(dt)−T0) (adj/detS).

## R3a `test_cf_closed3.f90` (units)
`cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt, Tlm,Tgm,Tl1,Tg1,Ql,Qg)` pure.
Reference `cf_ref16b`: real(16) augmented 4x4 exponential as cf_ref16, BUT with L built from the rates in real(16)
(L11=real(rBl,16)+real(rT,16), …) and q0=g−L T0 in real(16): the round-2 cf_ref16 must be checked for this; report
whether it did. Return means and ends.
Sets (2e5 each, error = max over means AND ends of |Δ|/range, binned by decade of max|μ|, also report max of
err/max(1,‖N‖max/σ)):
 A fixed volume (as R2a A); B coupled (cf_unified.py generator: κ_k 10^U(2,12), ε_k U(0,0.99), C 10^U(−6,4),
 b=sqrt(ε_lκ_lε_gκ_g T_l/T_g)/(K sqrt(C_lC_g)), c=bT_g/T_l, detS from cf_cl_S); C near-degenerate (R2a C);
 D exotic (R2a D); J function level (cf_unified_fn.py: σ 10^U(−4,13), kinds gen/cplx/jordan/switch, N=[[x,y],[z,−x]],
 x²+yz=d2; check (I−φ1(−M))w and (I−e^{−M})w against real(16), scaled error as in the prototype).
 For B also report the number of draws with d2<0.
Pass: scaled error < 1e-12 in every set and bin up to |μ|=1e14; no NaN.
Faults: H1 b1 sign; H2 Jordan series dropped (use divided difference at all d2); H3 c0 via 1−a0 (no expm1); report which set catches each.

## R3b `test_cf_eos3.f90`, `test_cf_net3.f90`
- `cf_cell_step_cl3` (EOS): as cf_cell_step_cl but with cf_closed2; cell update U_l+=Q_l, U_g+=Q_g, with the conservation
  residual r=(δŨ_Bl+δŨ_Bg)−(Q_l+Q_g) added to the phase with the smaller S^B_kk; δṼ_l=−(K_{M,Bl}Q_l+K_{M,Bg}Q_g)/K_MM;
  δŨ_Bk=dt*rBk*(TBk−⟨T_k⟩); face heats δQ=H(T_nb−⟨T_k⟩); then the class M restore. No exchange heat is computed.
- Rerun V1(a) (pass <1e-12 vs class at every dt/τ incl. 1e8), V3 (60 cases: ierr, |CF−ref|, excess, metzler, d2 sign),
  V4(a),(b) same draws (ierr by code, energy, excess>1e-3 K count/max, cap-consistent subset), V0 states: count d2<0
  with the V4(a) random rates.
- Networks: method CF3 (fixed volume, cf_closed2 with b=c=0, same net-heat update) and CF0-3 on T1–T5: E[%], energy,
  T4 bound violations (count, max excess/range), |CF3 − CF round 1| max. Expected: T4 ≈ CF round 1 (25 / 20), CF0-3 0.

## Deliverables
Makefile targets `closed3`, `eos3`, `net3`, `faults3`; `results_cf3.txt`, `notes_cf3.txt` (departures, run times).
Final reply ≤ 40 lines: pass/fail per item, key numbers, d2<0 counts, file paths.
