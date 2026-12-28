# SPEC_CF — standalone driver: face conduction inside the coupled step (lead, 2026-12-21)

Theory (read by label only: `grep -n` the label, then 40–80 lines around it):
- `~/Desktop/relaxation_framework/sections/coupled_faces.tex`: all labels `cf_*` (the scheme under test).
- `sections/thermal_rate.tex`, sec_tr_heat: tr_HF, tr_H_IP, tr_H_II, tr_beta_exact, tr_beta, tr_heat, tr_heat_ab,
  tr_heat_sol, tr_receive, paragraphs "Pure cells" and "Conservation and boundedness" (the reference heat step M5).
- `sections/coupled.tex`: schur, W_series; `sections/algorithm.tex`: alg_step, sec_alg_W; `sections/maxent.tex`: S_T.

## Rules
- Fortran in NGA2 style: real(WP), 1.0_WP, 3-space indent, .eq./.ne., no spaces around operators, comments 1–2 lines.
- Do NOT edit anything under ~/Repositories/NGA2 or ~/Repositories/NGA2/src/thermo/relaxation_framework/refs/local_rates (read and copy only).
- Build objects, .mod files, executables and program output ONLY in
  `BUILD=/private/tmp/claude-501/s/148261005707/scratchpad/cf_build` (absolute `-J$(BUILD)/mod`; never `-J.`).
- Sources, Makefile, `results_cf.txt`, `notes_cf.txt` go in `~/Desktop/relaxation_framework/drivers/coupled_faces/`.
  The Bash sandbox cannot write in ~/Desktop: create/edit those files with the Write/Edit tools, run from BUILD, and
  copy the final output text into `results_cf.txt` with the Write tool.
- Foreground runs only; no background processes. Report numbers and the pass flags defined here; no physics discussion.
- Scope: every phase temperature below 647.096 K (skip and count states outside). Whole-cell relaxation: nearly pure
  cells ARE in scope here (gas or liquid fraction down to 1e-5).
- Reuse by copying into this folder (cite the source in one comment line): from `~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/thermal_rate/s3_drivers/`
  the Makefile THERMO list, `test_eos.f90` setup() (EOS of gas_over_liq_drop: igmix vapor/air, NASG water,
  brhomax=1e10), the grid model and geometry of `test_grids.f90` (build_1d, build_2d, geom2d, cell2d, wcell, Qexact,
  run_net structure), `heat_net.f90` network data, `SPEC_S3.md` §1–2 test definitions (T1–T5).
  Note: SPEC_S3 test names: T1 aligned slab, T2 tilted 1:2, T3 nearly empty phase, T4 random networks, T5 budget.

## 0. Module `cf_tools.f90` (pure procedures, no I/O)
1. `cf_expm`, `cf_phi1`: verbatim copies of `expm` and `phi1_step` of
   `src/thermo/relax_igmix_max_ent_finite_class.f90` (private there). Add `cf_phi1_mean`, identical but returning
   `E(1:n,n+1)*sf` = W·F⁰ (mean force over the step, eq. transfers), so ⟨T_k⟩ needs no division by a rate.
2. `cf_KB(...)`: the 4×4 K^B of eq. cf_KB from (p_l,p_g,p_I,p_j,T_l,T_g,V_l,V_g,Γ_l,Γ_g,C_vl,C_vg,K_sl,K_sg) with
   K_MM, K_MT, K_TM, K_TT as in maxent.tex (equations just above S_T, general p_I); and `cf_SB`: the 3×3 S^B of eq.
   cf_SB (F order T, B_l, B_g).
3. `cf_fixedV_step(Cl,Cg,Tl,Tg,rT,rBl,rBg,TBl,TBg,dt, Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)`: eq. cf_fixedV (r_M=0) by
   cf_phi1/cf_phi1_mean on S = K^B_FF with the fixed-volume entries (±1/C_v, zero cross terms), R=[rT,rBl,rBg],
   F=[Tl−Tg, TBl−Tl, TBg−Tg]. Outputs end temperatures T_k(Δt)=T_k⁰+(dU received)/C_vk, means ⟨T_k⟩=T^B_k−[W F]_{B_k},
   transfers dUT (heat given by liquid), dUBl, dUBg. Any rate may be 0 (transfer off).

## 1. Network methods (nondimensional grid model of SPEC_S3 §1, fixed phase volumes, resolved R_T)
- **M5 (reference = current NGA2 heat step)**, literally from sec_tr_heat: transport conduction explicit on faces between
  pure cells of the same phase; interfacial–pure faces implicit in the interfacial cell, explicit in the pure cell, cap
  tr_H_IP; interfacial–interfacial faces: owner = smaller C_v,k (tie: lower index along e_f), implicit in the owner with
  the receiver at its start temperature, cap tr_H_II with β̲ of tr_beta (uncapped owned H^F, exchanged before part A);
  part A closed form tr_heat_sol (H_I = R_T Δt); part B tr_receive; pure cells sum −(owner face heat).
- **CF (scheme under test, fixed volumes)**: same faces, caps, owners and β̲ as M5; part A replaced by cf_fixedV_step with
  r_{B_k}=Σ_f H_{k,f}/Δt and T^B_k of eq. cf_rate; face heats δQ_{k,f}=H_{k,f}(T⁰_{k,i_f}−⟨T_k⟩) (eq. cf_dQ); the pure
  neighbour and the receiver get −δQ_{k,f}; receiver end T = T(Δt) + ΔU^B/C_v.
- **CF-0**: CF with β̲_k = exp(−(R_T+r_{B_k})Δt/C_v,k) in the receiver cap (open item 1 of sec_cf_open).

## 2. Tests
**V0 entries (EOS).** 20 000 random in-scope states: VF U(0.05,0.95), plus 2 000 each with gas fraction and with liquid
fraction 10^U(−5,−1); p 10^U(log 3e4, log 3e6) Pa; T_l U(280,400) K, T_g U(280,600) K; Y_v U(0,0.2); Pjump=0. Restore M
with `relax_igmix_nasg_max_ent_finite` (R_M=huge, R_T=R_C=0, relax_near_pure=.true., as test_eos.f90 t6/t7 call it). At
the restored state, with Γ, C_v=m c_v, K_s=ρc² from the material API:
(i) every entry of K^B (cf_KB, general p_I) vs central finite differences of the EOS along d_M, and along U_l, U_g at
fixed V, m (relative step 1e-6): max rel. error, pass < 1e-5;
(ii) column T − (column B_g − column B_l) and row T − (row B_g − row B_l): max rel., pass < 1e-12;
(iii) S^B_TT vs S_T (maxent.tex eq. S_T) and vs the class's `KT` after one class coupled_step with R_T finite: pass < 1e-10;
(iv) 1/C_p,k ≤ S^B_{B_kB_k} ≤ 1/C_v,k (eq. cf_cap; NASG c_p=γc_v, igmix c_p=Σ Y_s γ_s c_v,s): violations, pass 0.

**V1 isolated cell.** (a) EOS, r_B=0, I={M}, F={T}: CF step (restore M with the class, cf_SB block, cf_phi1, update per
eq. update_frozen + B terms, restore M) vs the class `apply` with R_T=r_T, R_C=0, R_M=huge, at Δt/τ_T^V ∈
{1e-2,1,1e2,1e4,1e8} (T6 state): max relative state difference, pass < 1e-12. (b) cf_fixedV_step vs the exact 2×2
solution in real(16) (eigen-decomposition), 1e5 random cases C ∈ 10^U(−8,4), rates·Δt ∈ 10^U(−8,14): max |ΔT|/range.

**V2 networks (nondimensional).** SPEC_S3 T1, T2, T3, T4, T5 with M5, CF and CF-0 (CF-0 only T3, T4). Tables of E [%] for
every N ∈ {2,4,8}, D ∈ {1e-3,1e-2,0.1} and fraction of SPEC_S3; CF−M5 differences; T3 range violations; T4: bound
violations of the "Conservation and boundedness" statement (count, max excess), energy; T5 budget. Pass: energy
≤ 1e-12 relative in every run; T4 CF 0 violations (otherwise report count and max excess: it tests whether β̲ of tr_beta
suffices for the exponential).

**V3 small gas volume next to liquid (EOS, M instantaneous).** One interfacial cell, gas fraction a ∈
{1e-1,1e-2,1e-3,1e-4,1e-5}, p=1e5 Pa, T_l=T_g=300 K, Y_v=0.02, Pjump=0; T^B_g=350 K with r_{B_g}Δt/C_v,g ∈ {1e-2,1,1e2,1e4};
T^B_l=300 K, r_{B_l}Δt/C_v,l=1e-2; R_T with Δt/τ_T^V ∈ {1e-2,1,1e4}. Methods: CF (eq. cf_step, restore M) and FV+M
(cf_fixedV_step, then class M restore = heat-step order). Reference: the non-frozen system with M held, integrated with
10^4 and 10^5 equal substeps (each: explicit face and exchange heats at the current T, then class M restore); report the
difference between the two reference resolutions. Report per case: T_l, T_g at the end, ⟨T_k⟩, excess over
[min,max] of {T_l⁰,T_g⁰,T^B_l,T^B_g}, cf_metzler true/false, |cell energy change − (δU_Bl+δU_Bg)|/|E|, ierr,
|p_l−p_g|/p, and the deviation of CF and FV+M from the reference.

**V4 stiffness and random states (EOS).** (a) V1(a) state with faces: r_{B_k}Δt/C_v,k 10^U(−2,4), T^B_k U(280,400),
Δt/τ_T^V 1e-2..1e8. (b) 240 000 random states as SPEC_S3 T7 (its ranges) with random faces as in (a). For CF and for M5
part A + class M restore on the same inputs: ierr counts by code, non-admissible end states, max relative energy error,
fraction with cf_metzler true, range-excess statistics (count > 1e-3 K, max).

**Planted faults (on CF; one at a time):** F1 S^B replaced by K^B_FF (no elimination, M still restored after);
F2 sign of K_{M,B_g} flipped; F3 neighbours get H(T⁰_nb − T_k(Δt)) while the cell keeps its δŨ_B; F4 T^B_k as the
unweighted mean; F5 −δQ given to the neighbour with the cell's sign. Table: which of V0–V4 catches each.

## 3. Report
`results_cf.txt`: all tables. `notes_cf.txt`: departures from this spec, one line each, and run times.
Final reply to the lead: ≤ 40 lines: pass/fail per item, the key numbers, file paths.
