# SPEC_CF5 — driver round 5: receiver cap with M on EOS states; real interfacial cells (lead, 2026-12-21)

Standing rules of SPEC_CF.md / SPEC_CF3.md apply (NGA2 style, real(WP), 3-space indent, comments 1–2 lines; sources,
Makefile, results, notes in this folder via Write/Edit; NO edits under ~/Repositories/NGA2; foreground only; numbers only).
BUILD=`/private/tmp/claude-501/s/242410495400/scratchpad/cf5_build` (absolute -J$(BUILD)/mod, never -J.). The Makefile
still points at older scratch paths: add a BUILD5 variable for the new targets, keep old targets unchanged.
Keep every round 1–4 routine; add new ones. Python: `source ~/venv/combustion/bin/activate`, `export MPLCONFIGDIR=$TMPDIR`, yt is installed.

Theory by label in `sections/coupled_faces.tex` (grep the label, read 40–80 lines): cf_beta, cf_Hrec, cf_metzler,
cf_cl_eval, cf_cl_sol, cf_cl_Tinf, sec_cf_step (steps 1–4), cf_cl_update.

## R5a `cf_beta2` (cf_tools.f90) + units
`pure subroutine cf_beta2(a,b,c,d,detS,ST,rT,rBl,rBg,dt,beta)`: beta(1:2)=[e^{-M̂}]_kk literally from eq. cf_beta (second form
for ϖ²>1 with the cancellation-free factor M̂12 M̂21/[ϖ(ϖ±N_kk)] as written; first form for ϖ²≤1, cos/sin for ϖ²<0;
same σ, N, d2 and series thresholds as cf_closed2). Return beta=max(beta,0) only in the caller (store the raw value).
Check on the R3a sets A, B, C, D (generators of test_cf_closed3, 2e5 each) against the real(16) reference (cf_ref16b-type
augmented exponential, or its 2x2 part): error |β−β_ref|/max(β_ref,1e-280); pass < 1e-10 where β_ref>1e-280, and both
< 1e-280 elsewhere; report max per set and per decade of max|μ|. Also: β from cf_beta2 = diagonal of the unit-vector
weights of cf_closed2 (T0=e_k, TB=0) to 1e-13 absolute.

## R5b synthetic EOS states with M (V4(b) generator of test_cf_eos3, same seed, 2.4e5 draws, in-scope rule as round 3)
At the start M state of each draw (after relax_M; S^B, detS, ST from cell_coefs as cf_cell_step_cl3 does):
1. Weights: T(dt) of cf_closed2 is linear in (T0_l,T0_g,TB_l,TB_g) at fixed S, rates: get the 2x4 weight matrix by
   unit inputs. Count draws with any weight < −1e-12, and β_k<0, β_k>1, split by cf_metzler true/false.
2. Monotonicity: β_k(rBk·u) ≥ β_k(rBk) for u in {0, 0.1, 0.5, 0.9} (other rate fixed). Count violations > 1e-12, max
   violation, split by cf_metzler (evaluated at the full rates).
3. Receiver bound. Redraw T_l, T_g U(300,350) for the state (mkstate); own faces: the draw's rBl, rBg, TB_k; n_k received
   faces per phase, n_k uniform in 1..6, H^F_f = C_vk·10^U(−3,2) each, owner means ⟨T_k⟩_o. Temperatures T0_l,T0_g,TB_k,⟨T⟩_o:
   half the draws at random ends of [300,350] (each independently), half uniform inside. Steps: cf_cell_step_cl3 with the
   own faces → state; add Σ_f H_f(⟨T_k⟩_o − T0_k) to U_k (Q(3) or Q(4)); rl%relax_M; T^+_k from the state.
   Methods: BASE (no received faces), NOCAP (H=H^F), CAP (eq. cf_Hrec, β_low = max(cf_beta2 at the own rates,0)).
   Report per method and cf_metzler true/false: ierr by code, count of T^+_k outside [300,350] by >1e-3 K, max excess (K);
   CAP also: binding fraction, held-back heat fraction. Energy: |ΔE_total−received heat|/Σ C|T0| max.
4. ierr=5 origin: for every ierr≠0 of steps 1–3 record which call returned it (start relax_M / cell_coefs / end relax_M /
   admissible) and histogram by VF decade (bins below), by rBk dt/C_vk decade and by dt/τ_T^V decade.

## R5c real interfacial cells of gas_over_liq_drop (read only from ~/Repositories/NGA2/examples/gas_over_liq_drop)
Extraction (Python, `extract_cells.py` in this folder, output to BUILD): plotfiles `amrviz/Re0_cpd10_res_imp/plt.nga2.cell.*`
(4 snapshots evenly spaced, incl. the last) and `amrviz/Re1000_cpd25_mod_imp/plt.nga2.cell.*` (3 snapshots incl. the last).
Finest level only (covering grid of the finest level over the box of interfacial cells ±3 cells; report how many needed
cells are not covered by the finest level and drop those cells). Interfacial: 1e-12 ≤ VF ≤ 1−1e-12 (VFlo of
amrmpcompstag). For each interfacial cell and every cell within two faces of it: i,j,k, VF, PL, PG, TL, TG, RHOL, RHOG,
R_T. Y_v from R_mix=PG/(RHOG·TG): Y_v=(R_mix−R_a)/(R_v−R_a), R=(γ−1)c_v of the case input (input_<case>); clip to [0,1],
report max clip. dt: the step size in monitor/<case>_simulation at the snapshot time; dx from the Header.
Conductivities k_g, k_l: compute as simulation.f90 lines 795–835 do from the case input; cross-check with a "[Drop]"
line in run_<case>.log if present.
Fortran (`test_cf_real5.f90`), per snapshot, all quantities per unit volume (as interface_heat_rate.f90 apply_heat_step):
- Q from mkstate(VF,PL,PG,TL,TG,Y_v); report max |ρ_l(mkstate)/RHOL−1|, |ρ_g/RHOG−1|. C_vk from cell_coefs at the
  start M state; pure neighbour C_vk = ρ_k c_vk of its state. r_T = R_T field (W/m³K; H_I = R_T·dt).
- Faces as apply_heat_step gather_faces/face_H, with ONE departure (no PLIC in the plotfile): w_kf = min(α_k,a, α_k,b)
  (α_l=VF, α_g=1−VF), dd=dx; H^F=dt·k_k·w/(dd·dx); a face is used in phase k only if both cells hold phase k.
  IP faces: min(H^F, C_vk,j/(2·dim)), dim=3. II faces: owner = smaller C_vk (tie: lower index along e_f).
- Step (sec_cf_step + cf_Hrec): (1) each interfacial cell: β_low,k = max(cf_beta2 with dt·r_Bk = Σ_own H^F + Σ_IP H, 0),
  S_rec,k = Σ_rec H^F; (2) H_f = H^F·min(1, β_low,r C_vk,r / S_rec,r) on II faces; (3) each interfacial cell:
  T^B_k = H-weighted mean of the start T of its own∪IP neighbours, r_Bk = Σ H/dt, cf_cell_step_cl3 → ⟨T_k⟩, ierr
  (on ierr≠0 the start state, ⟨T_k⟩=T0_k); (4) receivers: Σ H_f(⟨T_k⟩_o − T0_k,r) into U_k, rl%relax_M.
- Methods CAP and NOCAP; dt factors 1, 10, 100 (H^F, H_I scale with dt; information on the margin to ierr=5).
- Report per snapshot, method, dt factor: interfacial cells; ierr by code and origin (as R5b.4), by VF bin
  [1e-12,1e-9), [1e-9,1e-6), [1e-6,1e-3), [1e-3,0.5), [0.5,1−1e-3), [1−1e-3,1−1e-6), [1−1e-6,1−1e-12]; cf_metzler true
  fraction (per VF bin); II faces: count, cap binding fraction, held-back heat fraction; β_low ≤ β_final violations;
  bound: final T_k of every interfacial cell outside the range of the start temperatures of both phases in the cell and
  the cells within two faces, count and max excess (K), by cf_metzler; energy (sum of all transfers incl. −dQ of pure
  neighbours: exact).

## Deliverables
Makefile targets `beta5`, `eos5`, `real5`; `results_cf5.txt`, `notes_cf5.txt` (departures, ambiguity readings, run times).
Final reply ≤ 40 lines: pass/fail of R5a, the R5b tables (by cf_metzler), the R5c ierr and bound counts per snapshot at
dt factor 1, the ierr=5 origin, file paths.
