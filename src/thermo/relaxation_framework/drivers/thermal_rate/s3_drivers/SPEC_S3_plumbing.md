# S3.2 + S4 spec — heat step in the repo (lead, 2026-12-17; user said "implement")

Method: tex ~/Repositories/NGA2/src/thermo/relaxation_framework/refs/local_rates/sections/lr_coupling.tex sec. "Heat step" (eqs lr_Hf, lr_Econd, lr_heat, lr_heat_ab,
lr_heat_sol) = method M4 of s3_drivers (`net_heat_b4` in heat_net.f90, verified). NGA2 coding rules (CLAUDE.md): real(WP),
3-space indent, .eq./.ne., no spaces around operators, comments 1–2 lines, named blocks, local `use`, never delete
existing comments, no commits. Build/run only as below.

## 1. src/amrmpsolvers/heat_rate_tools.f90 — append (pure)
- `lr_kface`, `lr_Hface`, `lr_exchange`: copy verbatim from ~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/thermal_rate/s3_drivers/heat_step_tools.f90.
- `pure real(WP) function lr_face_frac(g0,g1,g2)`: fraction of the unit square (u,v) ∈ [0,1]² where g0+g1·u+g2·v < 0.
  Reflect: if g1<0 then g0=g0+g1, g1=−g1; same for g2. s=g1+g2. If s ≤ 1e-12·|g0| (or s=0): return 1 if g0<0 else 0.
  e=−g0. If min(g1,g2) ≤ 1e-6·s: return clamp((e−0.5·min(g1,g2))/max(g1,g2),0,1). Else R(x)=max(x,0)²,
  A=(R(e)−R(e−g1)−R(e−g2)+R(e−g1−g2))/(2·g1·g2), return clamp(A,0,1).
  Add a quick standalone check in s3_drivers (test_face_frac.f90, built with -J scratch): vs Monte-Carlo/fine-grid
  area on 1e4 random (g0,g1,g2) incl. degenerate (g1 or g2 = 0, both 0), max error; report.

## 2. src/amrmpsolvers/interface_heat_rate.f90 — new `subroutine apply_heat_step(fs,dt,R_T,heat,stats)`
`class(amrmpcompstag) fs; real(WP) dt; type(amrdata) R_T` (from get_heat_rate, valid cells, finest level);
optional `type(amrdata) heat` (1 comp: heat given by the liquid Q per unit volume in the step, 0 elsewhere);
optional `real(WP) stats(3)` = MPI sums over valid finest cells of [number of interfacial cells, Σ Q·cell_vol,
Σ (ΔE_l+ΔE_g)·cell_vol] (the last is the conservation residual, must be round-off).
Finest level only (lvl=maxlvl, as get_heat_rate). Preconditions (die): 2D or 3D, cubic cells (as get_heat_rate).
Inputs from fs on the finest level, ghosts valid (the caller ensures: relaxation → restrict_Q/fill → get_primitive):
VF, PLIC (n=1:3, dist=4; LIQUID where n·x−dist < 0; pure cells carry [0,0,0,±1e10]), CL, CG (pure cells: centre),
TL, TG, RHOL, RHOG, diffL, diffG (conductivities), Yg (gas, ncomp=gas%ns−1, carrier = 1−Σ; liquid ns=1),
fs%liq / fs%gas `get_cv_from_rho_T`. Periodic ghosts of CL/CG/PLIC are already coordinate-shifted by the VOF fill.
Definitions per cell c (valid or ghost):
- interfacial: VFlo ≤ VF ≤ VFhi (amrvof VFlo/VFhi); otherwise pure.
- C_l = VF·RHOL·cv_l(RHOL,TL) if VF>0 and RHOL>0 and TL>0 else 0; C_g = (1−VF)·RHOG·cv_g(RHOG,TG,y) likewise.
- face neighbour across each of the 2·dim faces of active directions; SKIP the face if the neighbour index is outside
  the domain in a non-periodic direction (adiabatic in the heat step).
Per face between cells i and j, phase k (same function called from both sides with arguments ordered
(interfacial cell, other cell) for I faces and (lower index cell, upper index cell) for E faces, so both sides get
bit-identical H):
- w_k: wetted fraction of the face from cell c's plane: face lower corner x0 (absolute coords, from c's index),
  tangential axes t1,t2 (the two other axes): g0 = n·x0 − dist, g1 = n(t1)·dx if t1 active else 0, g2 likewise;
  w_l(c) = lr_face_frac(g0,g1,g2), w_g(c) = 1 − w_l(c). w_k = min(w_k(i), w_k(j)) (decision lr_dec_w).
- d_k = |CK_j(e) − CK_i(e)| (CK = CL or CG, e = face direction), floored at 1e-12·dx.
- kf = lr_kface(diffK_i, diffK_j).
- E face (both interfacial): H = lr_Hface(dt,kf,w,d,dx,C_k,i,C_k,j,dim).
- I face (one interfacial a, one pure p): H = 0 if w≤0 or C_k,p ≤ 0 else min(dt·kf·w/(d·dx), C_k,p/(2·dim)).
- Pure–pure faces: nothing (transport handles them).
Pass 1 (valid interfacial cells i, both phases present; if a phase has C=0 it is skipped and there is no exchange):
  ΔE_k^E = Σ_E H(T_k,j − T_k,i); a_k = C_k + Σ_I H; b_k = C_k·T_k + ΔE_k^E + Σ_I H·T_k,j;
  Q = lr_exchange(a_l,a_g,b_l/a_l,b_g/a_g,R_T(i)·dt) (0 if R_T≤0); T_l+ = (b_l−Q)/a_l, T_g+ = (b_g+Q)/a_g.
  Store T+ (2 comps) in a temporary multifab Tp (ghost 1; pure cells: Tp = T), and dE_k(i) = ΔE_k^E + Σ_I F ∓ Q
  (liquid −Q, gas +Q) in a temporary multifab dE (2 comps), where F = H·(T_k,j − T_k+,i) on each I face.
  Tp%fill_boundary(geom(lvl)) (periodic + inter-box).
Pass 2 (valid pure cells p): for each I face with an interfacial neighbour a, recompute H with the same arguments
  order (a,p) and F = H·(T_k,p − Tp_k,a) (the identical expression as pass 1, operands identical), dE_k(p) −= F.
Apply: Q(3) += dE_l, Q(4) += dE_g on valid finest cells (energy transfers, decision lr_dec_energy; the kinetic shares
inside Q(3:4) are untouched). heat(i)=Q if present. Then `call fs%restrict_Q(time)`-equivalent: whatever
apply_relax_splitremix does at its end for Q (check: `this%restrict_Q(time)` and fills) so ghosts/coarse levels are
consistent — needs `time` argument: add `time` to the signature.
Destroy temporaries.

## 3. Case examples/gas_over_liq_drop/src/simulation.f90
- New key `Heat step : off | implicit` (default off), read in the heat_rate_mode block; module logical
  `heat_implicit`. With implicit: die unless Heat rate is resolved or modeled; die if `Conduction into mixed cells`
  is true (transport must leave faces touching interfacial cells to the heat step: with conduct_mixed false only
  pure–pure faces conduct); set relax_model%R_T=0, R_C=0, tau_T=−1, tauC=−1 and log one line saying the relaxation is
  mechanical only and R_T goes to the heat step (the rate keys are overridden). Check where rates/tau keys are read
  (select_relax_model block ~l.497, tauC/tauT_is_dt ~l.804) so nothing re-sets them later; R_C field = 0.
- Time loop (~l.1086–1098), implicit mode replaces the single relaxation call by:
  `call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C)` (no R_T, no tau_T) →
  `call fs%get_primitive(...)` → `call set_heat_rate()` → `call apply_heat_step(fs=fs,dt=time%dt,time=time%t,
  R_T=R_T,heat=HQ,stats=hs)` → `call fs%get_primitive(...)` → `call fs%apply_relax_splitremix(dt=time%dt,
  time=time%t,R_C=R_C)`; the existing get_primitive after it stays. Keep the old path byte-identical when off.
  dump_cells / film_diag paths: in implicit mode pass film_diag=FD to the first relaxation call only if dump_cells
  (keep behaviour simple; diag_before/after unchanged).
- Initial relaxation (~l.1026): unchanged except no R_T/tau_T in implicit mode (M only, no heat step at init).
- New amrdata `HQ` (1 comp, interp_none, registered for amrviz like HR) when implicit.
- Monitor file `heatstep` (like the case's other monitor files): time, step, n interfacial, Σ Q·V of the step,
  residual Σ ΔE·V, residual/max(|ΣQV|,tiny). Written every step.
- `input`: add `Heat step : off` after `Heat rate` (user's current run unchanged). Make NO other change to `input`.

## 4. Build and smoke (S3.2) — runner-style, you do it
- Build in the case dir: `make -j8 > <scratch>/build.log 2>&1` (the case build is the normal place; it must compile
  with no new warnings in the two touched modules). Then copy the case dir minus outputs to
  /private/tmp/claude-501/s/490330723468/scratchpad/glod_smoke (GNUmakefile, src, exe, input only; NOT amrviz/monitor/
  restart) and create input_test there from input with: Film model off, Heat rate modeled, Heat step implicit,
  Conduction into mixed cells false, Max steps 400 (key name: see `Max steps` in simulation.f90), any restart key
  pointing at a fresh start, output intervals large enough to avoid big dumps. Run foreground:
  `mpiexec -n 8 ./nga2...exe -i input_test > run.log 2>&1` (timeout 20 min; if slower, reduce Max steps and say so).
  Check for orphaned nga2 processes after.
- Report: completes without NaN/die; from monitor/heatstep: n interfacial (median), ΣQV range, max relative residual;
  TL/TG min/max over the run if a monitor has them; HR fallback fraction as in S2 if available.
- Same 400 steps with `Heat step : off` (Heat rate modeled, Conduction into mixed cells false) and with the original
  input settings (Heat rate fixed, conduct_mixed true, film bl) for TIMING (S4.2): wall time per step of each, and
  the share of get_heat_rate + apply_heat_step if the case/solver timers expose it (else total wall difference).

## 5. Return (≤40 lines)
Diff summary (files, routines, line counts), test_face_frac result, build status, smoke numbers, timing table, any
deviation from this spec and why.
