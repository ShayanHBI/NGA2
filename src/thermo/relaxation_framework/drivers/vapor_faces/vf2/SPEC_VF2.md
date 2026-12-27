Write, build and run a standalone Fortran verification driver `vf2` (no AMReX/MPI) that checks analytic stiffness entries against central finite differences of NGA2's own EOS. Report numbers and pass flags only, no physics discussion.

## Locations and rules
- Sources, Makefile, SPEC_VF2.md (copy this spec verbatim into it), results_vf2.txt: `~/Desktop/relaxation_framework/drivers/vapor_faces/vf2/`. The Bash sandbox cannot write in ~/Desktop: create files there with the Write tool; copy the final program output into results_vf2.txt with the Write tool.
- Build objects, .mod files, executables, output ONLY in `/private/tmp/claude-501/s/233958719909/scratchpad/vf2_build` (absolute `-J` path to a mod dir there; never `-J.`).
- Do NOT edit anything under ~/Repositories/NGA2. Read/copy only.
- Fortran NGA2 style: real(WP), 1.0_WP literals, 3-space indent, .eq./.ne., no spaces around operators, 1-line comments. Foreground runs only.
- Reuse: the Makefile THERMO source list and the EOS setup of the validation case (NASG water with brhomax=1e10, igmix vapor(1)/air(2)) from `~/Desktop/relaxation_framework/drivers/coupled_faces/Makefile` and `cf_eos.f90` (cf_setup). Cite the source in one comment line. Existing gas-only analogue for reference: `drivers/vapor_faces/vf1/test_vf1.f90`.
- Scope: every phase temperature below 647.096 K; skip and count states outside.

## State and directions
Cell state: liquid x_l=[V_l,U_l,m_l], gas x_g=[V_g,U_g,m_v,m_a]. Intensive: v_l=V_l/m_l, e_l=U_l/m_l; gas rho_g=(m_v+m_a)/V_g, e_g=U_g/m_g, Y_v=m_v/m_g, Y_a=1-Y_v, m_g=m_v+m_a.
Constants: p_j (pressure jump, random in [0,1e4] Pa), p_I (random: p_I=w*p_l+(1-w)*(p_g+p_j), w in [0,1]), h^B (random value = (h_v-h_a) evaluated at T_g+dT, dT in [-20,20] K, partial enthalpies of the igmix species). All frozen at the start state x^0.
Directions per unit transfer (liquid; gas):
- M:  [1,-p_I,0] ; [-1, p_I-p_j, 0, 0]
- T:  [0,-1,0] ; [0,1,0,0]
- C:  [-v_l,-e_l,-1] ; [v_l, e_l+p_j*v_l, 1, 0]
- Bl: [0,1,0] ; [0,0,0,0]
- Bg: [0,0,0] ; [0,1,0,0]
- Bv: [0,0,0] ; [0,h^B,1,-1]
(v_l, e_l, p_I, h^B at x^0, held fixed along the path x^0+eps*d_b.)

## Forces (functions of the state; constants T^B, Y^B dropped)
F_M=p_l-p_g-p_j; F_T=T_l-T_g; F_C=e_l+(p_g+p_j)*v_l-T_g*s_l-mu_v; F_Bl=-T_l; F_Bg=-T_g; F_Bv=-Y_v.
s_l = liquid specific entropy from the material API at (p_l,T_l). mu_v = partial specific Gibbs energy of the vapor in the gas = g_v(p_v,T_g), p_v=x_v*p_g, x_v=m_v*R_v/(m_v*R_v+m_a*R_a). Use exactly the routine/formula that `relax_igmix_max_ent_inst_class.f90` uses for `st%gv` and `st%glg` in `get_state` (grep them in ~/Repositories/NGA2/src/thermo/); if private, copy the formulas verbatim citing the line. Check at x^0 that your F_C equals st%glg-st%gv of the class to 1e-10 relative (report).

## FD
K_ab^FD = -(F_a(x^0+eps*d_b)-F_a(x^0-eps*d_b))/(2*eps) for a,b in {M,T,C,Bl,Bg,Bv}. Pick eps per direction as 1e-5 of the smallest affected extensive quantity (e.g. for C: 1e-5*min(m_l,m_v); for Bv: 1e-5*min(m_v,m_a)); also run with eps/10 and report the smaller-error of the two only if they agree to 1e-4 relative (else flag).

## Analytic entries (all at x^0)
Notation: Gamma_k, C_vk=m_k*c_vk, K_sk from the EOS of each phase (gas at fixed composition, mixture values); R_v,R_a species gas constants; vbar_v=R_v*T_g/p_g; sbar_v=(h_v-mu_v)/T_g with h_v the vapor partial specific enthalpy; e_v=h_v-R_v*T_g; x_v as above; eps_B = h^B-(e_v-e_a) with e_a=h_a-R_a*T_g (both at T_g); dmu_dY = R_v*T_g*(1-x_v)/(Y_v*Y_a).
Rows M,T,C in columns M,T,C: the class get_jac (or equations J_cols/dM_phase/dT_phase/dC_phase/dg_phase/dvs_phase of ~/Desktop/relaxation_framework/sections/stiffness.tex, grep the labels) — use the class jacobian if callable with the same p_I, else transcribe the tex.
Rows Bl,Bg,Bv: K_{Bl,b}=d_b T_l, K_{Bg,b}=d_b T_g, K_{Bv,b}=d_b Y_v, i.e.
- K_{Bl,M}=(p_l-p_I)/C_vl-Gamma_l*T_l/V_l; K_{Bg,M}=(p_I-p_j-p_g)/C_vg+Gamma_g*T_g/V_g; K_{Bv,M}=0
- K_{Bl,T}=-1/C_vl; K_{Bg,T}=1/C_vg; K_{Bv,T}=0
- K_{Bl,C}=0; K_{Bg,C}=(e_l+(p_g+p_j)*v_l-e_v)/C_vg-Gamma_g*T_g*v_l/V_g; K_{Bv,C}=Y_a/m_g
- K_{Bl,Bl}=1/C_vl; K_{Bg,Bl}=0; K_{Bv,Bl}=0
- K_{Bl,Bg}=0; K_{Bg,Bg}=1/C_vg; K_{Bv,Bg}=0
- K_{Bl,Bv}=0; K_{Bg,Bv}=eps_B/C_vg; K_{Bv,Bv}=1/m_g
Columns Bl,Bg,Bv in rows M,T,C:
- K_{M,Bl}=-Gamma_l/V_l; K_{T,Bl}=-1/C_vl; K_{C,Bl}=-F_T/(m_l*T_l)
- K_{M,Bg}=Gamma_g/V_g; K_{T,Bg}=1/C_vg; K_{C,Bg}=(vbar_v-v_l)*Gamma_g/V_g-(sbar_v-s_l)/C_vg
- K_{M,Bv}=((R_v-R_a)*T_g+Gamma_g*eps_B)/V_g; K_{T,Bv}=eps_B/C_vg; K_{C,Bv}=(vbar_v-v_l)*K_{M,Bv}-(sbar_v-s_l)*eps_B/C_vg+dmu_dY/m_g

## Checks to report
1. Max relative error |K^an-K^FD|/max(|K^an|,|K^FD|,tiny) per entry (36 entries), over N=10^4 random states: VF (liquid volume fraction) log-uniform in [1e-4,1-1e-4], p_l in [1e5,5e6] Pa, p_g=p_l-p_j+dp with dp in [-0.05,0.05]*p_l, T_l,T_g in [280,450] K, Y_v log-uniform in [1e-4,0.95]. Cell volume 1. PASS if every entry <=1e-6 (flag entries where |K| is below 1e-12 of the row max as "tiny" and report absolute error instead).
2. Exact relations, analytic, max abs error relative to row scale: column T = column Bg - column Bl (all 6 rows); row T = row Bg - row Bl (all 6 columns). Also on the Schur complement S_ab=K_ab-K_aM*K_Mb/K_MM (a,b in {T,C,Bl,Bg,Bv}) at states where you first set p_I=p_l (no restore needed; just evaluate with p_I=p_l): the same two relations, and S_{Bv,b}=K_{Bv,b}.
3. Composition block: the part of row C coming from the composition, K_{C,C}-[(vbar_v-v_l)*d_C p_g-(sbar_v-s_l)*d_C T_g] and K_{C,Bv}-[(vbar_v-v_l)*K_{M,Bv}-(sbar_v-s_l)*eps_B/C_vg], equals dmu_dY times K_{Bv,C} and K_{Bv,Bv} respectively (relative error).
4. dmu_dY against a central FD of mu_v in Y_v at fixed p_g,T_g (relative error).
Write results_vf2.txt with these numbers, one line per check plus the per-entry table, and the count of skipped states. Return to me a summary of at most 25 lines: pass/fail per check, worst entries with their errors, any flags.
