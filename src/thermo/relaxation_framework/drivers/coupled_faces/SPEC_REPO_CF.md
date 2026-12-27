# SPEC_REPO_CF — `Heat step : coupled` in NGA2 (lead, 2026-12-21; the user said implement)

Theory: `~/Desktop/relaxation_framework/sections/coupled_faces.tex`, labels sec_cf_step, cf_cl_update, cf_beta, cf_Hrec,
cf_metzler (grep the label, read 40–80 lines). Reference implementation (verified, rounds 3–4):
`~/Desktop/relaxation_framework/drivers/coupled_faces/` cf_tools.f90 (cf_KB, cf_SB, cf_metzler, cf_closed2 and its helpers
cf_rphi, cf_cphi, cf_gj, cf_coefs, the expm1 interface) and cf_eos.f90 (cell_coefs, cf_cell_step_cl3). Do NOT edit that
folder (another agent works there); read only.

Rules: CLAUDE.md of the repo (NGA2 style, real(WP), 3-space indent, .eq./.ne., comments 1–2 lines citing `tex: <label>`,
never delete existing comments, no doc files). Existing behaviour (`Heat step : off/implicit`) must be bit-for-bit unchanged.
No commits. `src/amrmpsolvers/amrmpcompstag_class.f90` has the user's uncommitted edits: do not revert anything.

## 1. Class `src/thermo/relax_igmix_max_ent_finite_class.f90` (inherited by relax_igmix_nasg_max_ent_finite)
Private module procedures, ported verbatim from cf_tools.f90: cf_closed2 + helpers, cf_KB, cf_SB, cf_metzler (rename
only if a name clashes). New public type-bound procedures:
- `coupled_face_step(this,VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,Tlm,Tgm,dUT,ierr)`: literal port of cf_cell_step_cl3 (relax_M,
  coefficients as cell_coefs from get_state and the material API of this%liq/this%gas — no NASG/igmix-specific fields,
  drop the debug Cvg check, cf_KB/cf_SB, closed form cf_closed2, net-heat update with the residual to the phase of smaller
  S^B_kk and dV=−(K13 Q_l+K14 Q_g)/K11, relax_M, admissible; on any failure return the start VF,Q and the ierr).
  Outputs the means ⟨T_l⟩,⟨T_g⟩ and dUT=dt·rT·(⟨T_l⟩−⟨T_g⟩) (exchange heat, liquid to gas). All inputs per unit volume
  (Q per volume, rates W/m³K): check how get_state/relax_M use `this%vol`; if they scale with it, set this%vol=1 inside
  and restore it on every return.
- `coupled_face_beta(this,VF,Q,Pjump,rT,rBl,rBg,dt,beta,ierr)`: on a copy of the state, relax_M and the same coefficients,
  then beta(1:2)=[e^{-M̂}]_kk literally from eq. cf_beta (second form for ϖ²>1 with the cancellation-free factor
  M̂12M̂21/[ϖ(ϖ±N_kk)]; first form for ϖ²≤1, cos/sin for ϖ²<0; σ, N, d2, thresholds as cf_closed2). Raw value returned.

## 2. `src/amrmpsolvers/interface_heat_rate.f90` apply_heat_step: optional `logical, intent(in) :: coupled` (default false)
Face code (gather_faces, face_H, wet_liq, IP caps, ownership) unchanged. With coupled=.true.:
- Wk gets 2 more comps (9:10 = S_rec,k). Block `weights`: for each interfacial cell, rB_k·dt = Σ_{role 1} Hf + Σ_{role 3} Hf
  (owned uncapped, IP as face_H returns it); beta via fs%relax (select type → class(relax_igmix_max_ent_finite), else die)
  coupled_face_beta on the cell state built as apply_relax_splitremix builds qc (kinetic share removed, species at 8:,
  Pjump=sigma·curv as there); Wk(7:8)=max(beta,0) (0 on ierr≠0); Wk(9:10)=Σ_{role 2} Hf. fill_boundary.
- II faces both sides (owner role 1 in the interfacial pass, receiver role 2 in receive_II), identical expression:
  H = Hf·min(1, Wk_r(6+kk)·C_r(kk)/Wk_r(8+kk)) with r the receiver (factor 1 if Wk_r(8+kk)≤0) — eq. cf_Hrec.
- Interfacial pass: sH, sHT as now; rBk=sH/dt, TBk=sHT/sH (rBk=0, TBk=T0 if sH=0); coupled_face_step on qc; store the
  new VF and qc in a work multifab (do NOT write fs%Q/fs%VF before the last pass: neighbours' interfacial() and wet_liq must
  see the start state); Tp=⟨T_k⟩; dE(1:2) of the cell = 0 (its own state is updated by the class), dE(3)=dUT, st(2)+=dUT·vol.
  On ierr≠0: start state kept, Tp=T0, dE(kk)=Σ_{own∪IP} H(T_nb−T0_k) (explicit, conservative), dE(3)=0, st(4)+=1.
- receive_II and pass_pure as now (with the capped H above). In pass_pure, interfacial cells: write back the stored VF and
  qc the way apply_relax_splitremix writes back after relax%apply, then add dE(1:2) (received heats) to Q(3:4); pure cells
  as now. st(3) = Σ over all cells of the change of Q(3)+Q(4), times vol.
- stats becomes dimension(4) (st(4)=failed cells; 0 in the other modes); update the caller.
## 3. Case `examples/gas_over_liq_drop/src/simulation.f90`
- `Heat step` accepts `coupled` (logical heat_coupled); same requirements and setup as implicit (heat_rate≠0, Conduction
  into mixed cells false, conduct_band, R_T=R_C=0, tau keys off), plus fs%relax_whole_cell=.true.; allow it in 3D; log line.
- Time loop: the implicit branch sequence (relax, get_primitive, set_heat_rate, heat step, get_primitive, relax) with
  apply_heat_step(...,coupled=heat_coupled) for both modes.
- Heat-step monitor: new column 'Failed cells' = hs(4).

## 4. Build and smoke test
- Build the case (`make -j8` in examples/gas_over_liq_drop, redirect to a scratch log). Also build eos_relax `make coupled`
  in a scratch copy only if it links the edited class (check its Makefile; absolute -J scratch path, no .mod in src).
- Input: copy `input_Re0_cpd10_res_imp` to `input_Re0_cpd10_res_cf` with `Heat step : coupled` and the case tag giving the label
  `Re0_cpd10_res_cf` (see how simulation.f90 l.705 builds case_name; change only the tag key). Nothing else changes.
- Smoke test from a scratch run dir (copy exe + an input_test made from input_Re0_cpd10_res_cf with Max time = 40 steps of
  Max dt, output periods larger than Max time), never inside the example folder outputs: `mpiexec -n 8`, foreground.
  Same 40 steps with `Heat step : implicit` (input_test copy of input_Re0_cpd10_res_imp). Report per mode: completes y/n,
  wall time per step, heatstep monitor last row (interfacial cells, Sum QV, residual, failed cells), nusselt monitor last
  row, conservation monitor last row, min/max TL, TG from the simulation monitor.

## Deliverables
Final reply ≤ 40 lines: files changed with one line each, the input file and the lines that differ from
input_Re0_cpd10_res_imp, the smoke-test numbers of both modes, departures (literal readings) with one line each.
