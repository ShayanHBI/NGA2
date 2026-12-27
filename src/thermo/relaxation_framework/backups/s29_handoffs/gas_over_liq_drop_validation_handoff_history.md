# gas_over_liq_drop — validation handoff history (newest first; read by section on demand)

## 2026-12-21 (day): Fig. 3d Re 1000 cpd 25 net Nu = 18.00 (his 17.9); outlet BC fixed (former START HERE)
Read: this block only. His note: ~/Desktop/relaxation_framework/refs/advisor_note_extract.md is the ONLY source from him;
never draft questions to him (user, firm); anything the note lacks is ours to pick and state in one line.
He subtracts viscous heating in all stream runs (note p4: second run with the drop at the gas temperature).
Previous block (2026-12-20 night, Re 1000 run setup): validation_handoff_history.md.
User rule (2026-12-21): keep only the final results in the case; no leftover run folders, backups or
old/new/fix-labelled copies.

### Fig. 3d point, Re 1000 cpd 25 modeled flux (3D quarter) — DONE
- Runs: input_Re1000_cpd25_mod_imp and input_Re1000_cpd25_mod_imp_iso, 0-2.0e-4 s (10.5 D/U, 10,000 steps), with
  `Outlet face velocity : interior` from 1.5e-4 s (restart from the 1.5e-4 checkpoint; the outlet bug starts at
  ~1.6e-4, so the part before is unaffected). Outputs: monitor/Re1000_cpd25_mod_imp{,_iso}_*, amrviz/<case>/ (21 frames,
  000001 = 0 s ... 000021 = 2.0e-4 s, every 1e-5 s, plic.pvd), restart/<case>/ (5e-5 ... 2.0e-4).
- Cost (8 ranks, laptop): 0.5-0.6 s/step with the fix (1.2-1.3e5 cells over 8-10.5 D/U); the 1.5-2.0e-4 restart
  took ~23 min per run. A full 0-2.0e-4 run from scratch: ~1 h 30 min.
- Result (t 1.6-2.0e-4 s, heated and iso matched by step): viscous share 4.92 % (his 4-8 %), Nu exch 18.93
  (18.71-19.17), Nu Ts 19.11, net Nu 18.00 (+0.6 % vs his axisym. cpd 25 17.9); t 1.8-2.0e-4: 17.93.
  RM 18.9, Whitaker 18.3.
- Outlet at 2.0e-4: p max +0.01 %, no backflow, warm gas only at the drop front (+0.9 K = stagnation rise U^2/2cp),
  cold wake leaves at x = 7.6 D (U >= 0.87 Uinf); gas mass flat (1.25033e-6); 1.3e5 cells.
- overlay/fig3d.pdf: (a) his Fig. 3d (p5-table points, overlay/advisor_fig3d.csv; Whitaker plain formula, 0.5-0.7 %
  below his) + our net 18.00; (b) net and raw Nu(t), window shaded.
- Fig. 2a (overlay/fig2a.pdf): his 4 meshes (gray lines) + our cpd 10 / 25 (open markers); mean error t* 0.1-2 in the
  legend: ours -2.56 / -0.48 %, his -2.0 / -0.4 / -0.2 / -0.3 %. Ours start at t* 0.075 (first plotfile frame =
  first Ts value; Nu referenced to Ts).

### Outlet BC: cause and fix (verified 2026-12-21; case exe built 2026-12-21 09:48 includes it; all uncommitted)
- Symptom with foextrap U at x-hi: from ~1.6e-4 s (wake reaches x-hi = 7.68 D) gas compressed at the outlet (rho +5.9 %,
  T +7.7 K, p +8.4 %), backflow, hot gas spreading to y ~ 4.7 D and upstream to x = 2 D, temperature tag refining it
  (cells 1.4e5 -> 5.3e5), Nu rising to 21.3 by 13 D/U. Same in the iso run.
- Cause: amrmpflow velocity_fillbc treats the boundary face of a foextrap normal component as a solver DOF "set by
  correct_outflow/projection" (amrmpflow_class.f90:709); amrmpcompstag calls neither, so the face was advanced by its
  own boundary momentum update and stalled when the slow wake arrived (U 0.74 -> 0.03-0.28 Uinf in the last 0.3 D,
  p +4.1 % = 2.6x the dynamic pressure).
- Fix in the case (src/simulation.f90): key `Outlet face velocity : foextrap | interior` (default foextrap);
  interior sets fs%U%hi_bc(1,:) = ext_dir and inlet_state (face 2, comp U) copies the face one cell inside to the
  boundary and ghost faces. In input_Re1000_cpd25_mod_imp and _iso; add it to every future stream input (Re0 has no
  outlet flow). Relaxing the outlet pressure instead was tried and did nothing (the velocity was the fault).
- The quarter-domain lateral sponge acts at r > 2 D at ALL x (sponge_dist = max(r, x_c - x)), downstream too,
  despite the "not downstream" comment. Not changed.


## 2026-12-20 (night): Fig. 3d run Re 1000 cpd 25 modeled flux started (former START HERE)
Read: this block only. His note: ~/Desktop/local_rates/notes/advisor_note_extract.md is the ONLY source from him;
never draft questions to him (user, firm); anything the note lacks is ours to pick and state in one line.
Previous block (2026-12-20 evening, cpd 10 residual parked; Nu oscillation, user's thermal method, doc items open):
validation_handoff_history.md.

### Status
- His sub-grid model IS implemented: `Heat rate : modeled` = Eqs. (4)-(6) (d_eff lr_deff, Froessling delta lr_inv_ell,
  LSQ fit of gas face velocities lr_fit, 5 unknowns in 3D) in src/amrmpsolvers/{interface_heat_rate,heat_rate_tools}.f90.
- First stream run of it: input_Re1000_cpd25_mod_imp (his Fig. 3d, Re 1e3, cpd 25), started by the user ~15:40 on 8 ranks
  (laptop). At step 927, t = 1.85e-5 s (~1 D/U): dt 2e-8 steady, CFLa 0.43, CFLst 0.46, Nu exch 27.9 (start transient).
  ~10,000 steps x 0.92 s/step = 2.6 h (3-4 h as the wake fills). Max time 2e-4 s = 10.5 D/U (D/U = 1.9102e-5 s).

### Input input_Re1000_cpd25_mod_imp (choices agreed with the user this session)
- Quarter, Domain length 10.24 D, Base nx 16, Max level 4 (cpd 25): x -2.56..7.68 D, lateral 10.24 D. Smallest cube
  without code change (L = 7.68 leaves < 2 D upstream). User keeps the cube (a lateral-width key would save ~5 % cells:
  cost sits in the finest cells at the drop/layer/wake; halving the total cells did not change s/step).
- Sponge radius 2.0, length 0.5 (must fit the 2.56 D upstream), rate 1: potential flow differs from U by 1.6 %
  upstream / 0.8 % laterally at 2 D.
- We 1.0, Max dt 2e-8 (user). CFLst ~ dt/sqrt(We); CFLa set by c_l = 854 m/s (Re 0 liquid). Lowering c_l at fixed
  rho, cp, cv: floor 762 m/s (covolume b = 0), not worth it.
- Rest as input_Re0_cpd25_res_imp (air gamma 1.4; NASG liquid pinf 4.5e8, b 1.0617e-4; Pr 0.7; mu ratio 55; k ratio 24;
  Ma 0.15; dT 10 K; constant properties Sutherland 1/0). Initial layer 2.055e-5 = 0.65 D/sqrt(Re) (user kept it,
  see finding 3). Isothermal companion false (viscous heating NOT subtracted).
- Solver CFL facts: dt control uses max(CFLc, CFLv, CFLa, CFLst) vs Max CFL (CFLp only reported). CFLv = 4 nu_eff
  dt/dx^2 per direction (explicit 3D bound ~2/3, not checked for the midpoint sub-iterations). CFLst =
  dt sqrt(4 pi sigma/(rho_cell dx^3)) with the interfacial cell's mixture density: its max comes from near-gas cells
  (rho ~ 1.15), ~1 % of the Brackbill limit with (rho_l+rho_g)/2; bounded by rho_g,min (<= +12 %).

### Bug fixed this session (repo case code, not committed): NaN gas conductivity
- Symptom: "[amrmpcompstag get_dQdt] donor outside halo: reduce dt" at step 29 (dt 2e-8) and at the same physical
  time with dt 1e-8: neither dt nor a BC.
- Trace (scratch mirror debug build): get_viscosities evaluated Sutherland on TG = 0 (the no-gas marker); with
  Sutherland temperature 0 this is 0*Tinf/0 = NaN in diffG of pure-liquid cells. Cell lvl 4 (61,11,0) (x -0.10 D,
  y 0.46 D, z 0.02 D, next to the z = 0 plane; mirror (61,0,11)) was pure liquid with kG NaN at the end of steps 80-83
  (verified), took in trace gas by transport in step 84; get_heat_rate read the stale NaN (its kg.le.0 guard misses
  NaN), the heat step spread it, a flux vertex became NaN -> donor check. Properties are only computed at init and at
  the end of each step (simulation.f90 get_viscosities calls l. 1045, 1421).
- Fix (user's choice): get_viscosities applies the gas law only where TG > 0; else visc = mu_l, diffG = 0 (what the
  Sutherland-110 runs already had there). Built; the user's run is its test.
- Open (user's choice, not done): a cell that gains gas within a step has kg = 0, so the heat rate skips it for that
  step. Structural fix: call get_viscosities again after the first relaxation, before set_heat_rate.

### Findings (scratch tests, We 1, dt 2e-8; scratch dirs may be wiped)
1. Before the fix: half-cell layer aborts at step 29; 2-cell layer (8e-5 m) at step 84 (the NaN). Resolved flux,
   isothermal drop and We 0.5 / dt 1.3e-8 abort at ~5.6e-7 s too (half-cell layer).
2. With the fix (mirror, equivalent variant): 300 steps (6 us) clean with both layers; 0.92 s/step.
3. Initial layer: the half-cell layer starts liquid-rich interfacial cells at up to 16 m/s; gas pressure rings 64-178 kPa
   at 6 us (88-131 kPa with the 2-cell layer); liquid speed in the drop at 0.5 us 0.25 m/s inside, 0.75 m/s next to
   the symmetry planes. Nu at 6 us 49 (half cell) vs 35 (2 cells), both still transient. Recommended the 2-cell layer
   (he: gas slowed over 2-3 cells anyway); the user kept the half-cell layer.

### Next
1. When the run ends: mean Nu over the last 2 D/U (t 1.6e-4 to 2.0e-4 s) and its drift, from
   monitor/Re1000_cpd25_mod_imp_nusselt (1-based awk columns: 14 Nu exch, 17 Ts, 18 Nu Ts; Nu is referenced to Ts by the
   user's earlier decision, report both). Compare with his Fig. 3d cpd 25: modeled 17.9 (axisym.), Ranz-Marshall 18.9,
   Whitaker 18.3, his resolved 17.4. Our value includes viscous heating (his 4-8 %). Overlay on his Fig. 3d
   (VALIDATION_PLAN.md sec. 4; overlay/advisor_fig3d.csv may not exist yet).
2. User decides: _iso companion run, a 2-cell initial-layer run, the properties-before-heat-step fix.
3. examples/gas_over_liq_drop/input (2D) shows deleted in git (not by Claude): git checkout -- examples/gas_over_liq_drop/input.

## 2026-12-20 (evening): cpd 10 residual vs the advisor is dt-confounded — PARKED by the user (former START HERE)
Read: this block only. His note: ~/Desktop/local_rates/notes/advisor_note_extract.md is the ONLY source from him;
never draft questions to him (user, firm); anything the note lacks is ours to pick and state in one line.
Previous block (2026-12-20 afternoon, Nu referenced to Ts): validation_handoff_history.md.

### Status (user, end of session)
- "I don't want to spend more time on this": the cpd 10 residual is parked. M5 stays in the repo, no code changed this
  session. Pick the next item from "Next" below.
- His heat step is local (no global solve) and he reports -2.0 % at cpd 10: never present our coupled (Jacobi) run as the
  explanation or the remedy; the question is always what our local scheme does worse than his.

### Findings this session (cpd 10 Re 0, Nu referenced to Ts, error = Nu/exact - 1, mean linear in t*)
1. Same metric as his: his digitized cpd 10 curve (overlay/advisor_fig2a.csv) averages -2.06 % over t* 0.1-2 (text: -2.0).
   | t* bins | 0.1-0.2 | 0.2-0.5 | 0.5-1 | 1-2 | mean 0.1-2 |
   |---|---|---|---|---|---|
   | his | -1.61 | -1.81 | -2.14 | -2.14 | -2.06 |
   | M5 (repo run, dt 5e-8) | -1.82 | -2.42 | -2.85 | -2.54 | -2.56 |
   | coupled II faces, Jacobi (2026-12-19 scratch run, now deleted) | -0.91 | -1.64 | -2.20 | -1.91 | -1.89 |
2. The M5 caps bind on 0 faces (offline, 4 frames t* 0.075-1.95, liquid/gas, II/IP; gas receiver beta median 0.79,
   min 0.19). The cap value is not the cause.
3. Derived and checked on a toy chain: at a steady state M5 = exact network + a series resistance 1/C_r between each
   receiver and its receiver faces (error ~ G/C_r, first order in dt, lowers Nu). A 3-pass local fix (M7) is written
   in ~/Desktop/local_rates/SPEC_M7_heat_step.md, toy ~/Desktop/local_rates/s3_drivers/toy_m5_series.py.
   NOT pursued: test N0 below shows this term is not the dominant one (in the toy it is only 0.003 %).
4. dt sweep, M5, restarts from restart/Re0_cpd10_res_imp/1.00000E-04, t* 0.8-1.5 (overlay/dt_sweep.py):
   | Max dt | 5e-8 (repo) | 5e-8 (control restart) | 2.5e-8 | 1.25e-8 | -> 0 (extrapolated) |
   |---|---|---|---|---|---|
   | error | -2.575 % | -2.575 % | -2.811 % | -2.924 % | ~ -3.04 % |
   Differences halve with dt: a clean first-order time error that RAISES Nu by +0.47 pt at our dt. The control matches
   the repo run (pointwise Nu within 7.5e-4). Liquid energy budget closes to -0.008 % at every dt; the grid changes
   once in the window in every run (not regrid).
5. Consequence [inference]: as dt -> 0 the M5 lag vanishes, so the coupled run should reach the same ~ -3.0 %; its
   -1.89 % at 5e-8 is then mostly time error. His Delta t is not stated in his note, so a comparison with him at one
   dt is confounded. Our time-converged spatial error at cpd 10 is ~ -3.0 %.
6. Open, not identified: the source of the positive O(dt) error; the source of the ~ -3.0 % spatial error (candidate:
   first-order curvature error of Eq. (1), 0.936 of the exact flux at cpd 10, see side findings).
7. One heat step from an M5 plotfile state: M5 exchanges 2 % more than the coupled step (offline), opposite in sign to
   the long-run deficit.

### Data (new this session)
- monitor/n0_halfdt/ (Max dt 2.5e-8), monitor/dt_sweep/ctrl_dt5e-8/, monitor/dt_sweep/quarter_dt1.25e-8/: restarts from
  1e-4 to 2e-4 (t* 0.75-1.50), each with its input copy (only Max dt, Max time, Restart from differ from
  input_Re0_cpd10_res_imp). These monitors have the 'Ts' and 'Nu Ts' columns (0-based 16, 17).
- overlay/dt_sweep.py: prints the table of finding 4.
- Lost (session scratchpads wiped at restart): the coupled Jacobi run (monitor, plotfiles, exe), its Ts file, the offline
  cap-count script. Only the numbers above remain.

### Side findings (not acted on; from the afternoon block)
- Heat-step exchange HQ/dt exceeds R_T(TL - TG) of the output state by 3 % (cpd 10) / 7 % (cpd 25), up to x1.12 in
  gas-rich cells: output TG drops after the exchange. R_T(TG-TL) from plotfiles is not the delivered heat; use HQ.
- Eq. (1) closure with the exact gas-part mean T and exact d_g gives 0.936 (cpd 10) / 0.971 (cpd 25) of the exact flux:
  first-order curvature error ~ -d_g/R. Sigma within 0.4 %, PLIC d_g = exact.

### Next (user picks)
1. PARKED: cpd 10 residual. If resumed: dt -> 0 limit at cpd 25 with the same restart procedure (the full cpd 25 run took
   ~2 h on 8 ranks: estimate the window cost first), then the source of the +O(dt) error.
2. Nu oscillation t* 0.05-1 (period 1.5e-5 s at cpd 10, rms ~4 %, much smaller at cpd 25); cause open.
3. User's own thermal method (morning item 2) still open.
4. Pending on command only: framework tex ~/Desktop/local_rates/sections/lr_coupling.tex still describes the old cap;
   VALIDATION_PLAN.md sec. 1/3 still list cpd 50 and the 25.6 D octant.
5. Unused inputs input_Re0_cpd50_res_imp / input_Re0_cpd100_res_imp (old setup); monitor/Re0_cpd50_res_imp_*, amrviz/Re0_cpd50_res_imp
   are not from these sessions: untouched.

## 2026-12-20 (afternoon): Fig. 2a (Re 0), Nu referenced to Ts (former START HERE)
Read: this block only. His note: ~/Desktop/local_rates/notes/advisor_note_extract.md is the ONLY source from him;
never draft questions to him (user, firm); anything the note lacks is ours to pick and state in one line.
Previous block (2026-12-20 morning, M5 cap + cpd 25 run): validation_handoff_history.md.

### Decision (user, this session): Nu is referenced to Ts, not TL_mean
- Exact Nu = 2 + 1/sqrt(pi t*) assumes a uniform sphere surface temperature; our liquid (k_l = 24 k_g, small alpha_l) has
  its surface 0.7-0.9 % of (Tinf - TL_mean) above TL_mean, mesh-independent (0.94 % cpd 10, 0.89 % cpd 25 at t* 2).
  His note gives no Delta T definition: Ts is our choice.
- Ts per interfacial cell = plane value of the two series resistances of Eq. (1): T_l + (T_g - T_l) d_l h / k_l
  (h = R_T/Sigma = HR_h), end-of-step TL, TG (transport + relaxation); Ts = Sigma-weighted mean over the surface.
  Cell spread 0.014 K (cpd 10), 0.007 K (cpd 25). Liquid-side form T_l + q d_l/k_l with q from HQ agrees to 5e-5 of Delta T.
- Rejected: cell volume average VF TL + (1-VF) TG as Ts. It sits 4.7 % (cpd 10) / 2.6 % (cpd 25) of Delta T above
  TL_mean (first order in dx, it averages the gas layer inside the cell) and gives Nu +1.65 / +1.43 % (Sigma-weighted),
  +5.6 / +2.2 % (plain mean).

### Results (fit over t* 0.3-2; exact a = 2, b = 1; mean err over t* 0.1-2)
| run | ref TL_mean | ref Ts | his |
|---|---|---|---|
| cpd 10 M5 | 1.940 / 0.95 / -3.39 % | 1.962 / 0.95 / -2.56 % | 1.966 / 0.96 / -2.0 % |
| cpd 25 M5 | 1.964 / 1.00 / -1.27 % | 1.987 / 1.00 / -0.48 % | 1.980 / 1.02 / -0.48 % |
- cpd 25 now matches him. cpd 10: 0.56 pt left, about the M5 cap cost (implicit uncapped scratch run was -2.7 % vs
  TL_mean, i.e. about -1.9 % vs Ts).
- overlay/fig2a.png: both runs referenced to Ts (from overlay/Ts_Re0_cpd*_res_imp.txt; curves start at t* 0.075 = first frame),
  third panel = zoom t* 0.1-2.

### Code changed (no input key changed)
- src/simulation.f90: Nusselt monitor has two new last columns 'Ts' and 'Nu Ts' (block interface_temperature in
  diag_after, uses HR, fs%TL, fs%TG, fs%diffL of the finest level; Nu Ts = Qexch/(pi D k_g (Tinf - Ts))). Columns of the
  existing runs' monitors are unchanged; old monitors lack the two columns. Built. Checked: 4-step restart of cpd 10 from
  2.5e-4 in a scratch copy: Ts 293.325 = offline 293.3247, Nu Ts/Nu exch = 1.0095.
- overlay/fig2a.py: arg "label=<monitor>,<Ts file>" re-references Nu to Ts; plain "label=<monitor>" uses the 'Nu Ts'
  column when the monitor has it (0-based col 17, 3D layout), else Nu exch.
- overlay/ts_interface.py (new): Ts per frame from the plotfiles (k_l, k_g fitted from HR_h).

### Side findings (not acted on)
- Heat-step exchange HQ/dt exceeds R_T(TL - TG) of the output state by 3 % (cpd 10) / 7 % (cpd 25), up to x1.12 in
  gas-rich cells: output TG drops after the exchange (step B / final mechanical relaxation). R_T(TG-TL) from plotfiles is
  not the delivered heat; use HQ.
- Eq. (1) closure with the exact gas-part mean T and exact d_g gives 0.936 (cpd 10) / 0.971 (cpd 25) of the exact flux:
  first-order curvature error ~ -d_g/R. Sigma within 0.4 %, PLIC d_g = exact. Scripts: session scratchpad (rt_compare.py,
  hq_check.py; may be gone).

### Next
1. cpd 10 residual 0.56 pt vs him (M5 cap cost?).
2. Nu oscillation t* 0.05-1 (period 1.5e-5 s at cpd 10, rms ~4 %, much smaller at cpd 25); cause open.
3. User's own thermal method (morning item 2) still open.
4. Pending on command only: framework tex ~/Desktop/local_rates/sections/lr_coupling.tex still describes the old cap;
   VALIDATION_PLAN.md sec. 1/3 still list cpd 50 and the 25.6 D octant.
5. Unused inputs input_Re0_cpd50_res_imp / input_Re0_cpd100_res_imp (old setup); monitor/Re0_cpd50_res_imp_*, amrviz/Re0_cpd50_res_imp
   are not from these sessions: untouched.

### Tools
- overlay/fig2a.py "label=<nusselt monitor>[,<Ts file>]" ... -> overlay/fig2a.png (label must not contain "=" or ",").
  Current figure: python overlay/fig2a.py "cpd 10 M5=monitor/Re0_cpd10_res_imp_nusselt,overlay/Ts_Re0_cpd10_res_imp.txt"
  "cpd 25 M5=monitor/Re0_cpd25_res_imp_nusselt,overlay/Ts_Re0_cpd25_res_imp.txt"
- overlay/ts_interface.py <amrviz dir> <out.txt>: Ts(t) per frame (yt; venv combustion).
- overlay/nu_interface.py <nusselt monitor> <amrviz dir>: Nu from interfacial T, T_L, T_G per frame.
- overlay/theta_profile.py <plotfile> <D^2/alpha_g>: shell theta vs exact.
- Background run with dt watchdog (zsh): mpiexec -n 8 ./nga2... -i input_X > run_X.log 2>&1 &, then a loop every
  60 s reading column 3 of monitor/X_cfl and killing the run if dt < Max dt/2. mpiexec needs the sandbox off.
- Run tips: from the case dir; input file name must equal input_<case name>; -i value cut at '/'. Restart check copies:
  copy the checkpoint dir itself (not a symlink to restart/<case>), the final checkpoint is written there.

## 2026-12-20 (morning): M5 cap, cpd 10 + cpd 25 done (former START HERE)
Read: this block only. His note: ~/Desktop/local_rates/notes/advisor_note_extract.md is the ONLY source from him;
never draft questions to him (user, firm); anything the note lacks is ours to pick and state in one line.
Previous block (2026-12-19 evening, cause located in the interfacial cells): validation_handoff_history.md.

### cpd 25 run (2026-12-19, M5 cap, done)
- input_Re0_cpd25_res_imp unchanged (Base nx 40, Max level 2, Max dt 1.75e-8, Max time 2.7e-4 = t* 2.02). dt probe (scratch,
  Max CFL 0.5 only): dt 1.903e-8 at CFLv 0.500 (binds), so Max dt 1.75e-8 kept. 15429 steps, ~2 h on 8 ranks, dt
  constant (last step 1e-8 to hit Max time); max CFLv 0.46, CFLa 0.37, CFLst 0.28, CFLp 0.04, CFLc 7e-4.
- Outputs: monitor/Re0_cpd25_res_imp_*, amrviz/Re0_cpd25_res_imp, restart/Re0_cpd25_res_imp; run_Re0_cpd25_res_imp.log,
  watchdog_Re0_cpd25_res_imp.log in the case dir.
- Result (table below): a 1.964, b 1.00, −1.3 % (his −0.48 %; old-setup cpd 25 with old cap −1.9 %). Gap to him
  shrinks only from 1.4 pt (cpd 10) to 0.8 pt (cpd 25): we converge more slowly than he does.
- overlay/fig2a.png now = M5 cpd 10 + cpd 25 vs his curves. cpd 25 tracks his cpd 25 for t* < 0.05 (incl. the +8 % bump
  at t* 0.015); the Nu oscillation (t* 0.05–1) is much smaller at cpd 25 than at cpd 10. His digitized cpd 10 also shows
  wiggles at t* 0.08–0.3 (possibly digitizing error).

### What changed this session (decided by the user: "we'll stick to the new cap")
- Cause of the steady deficit = the face cap min(C_i,C_j)/(2 dim) on faces between two interfacial cells (old tex eq.
  lr_Hf). Offline on the cpd 10 plotfile: capped on 39 of 117 gas faces, up to 18x, 25 % of their heat held back; it binds
  where one cell is nearly all liquid (tiny gas capacity), independent of dt (half dt still caps 30 faces).
- Replaced in src/amrmpsolvers/interface_heat_rate.f90 (apply_heat_step; file untracked) by M5: on a face between two
  interfacial cells the cell with the smaller phase capacity C_k owns it (implicit, receiver at its start T; tie: lower
  index along the face direction); the receiver adds G(T_owner^A − T_start) explicitly, G = min(H, β̲_r C_r/(2 dim)).
  β̲ = C_k x/(Ā_k x + 1), x = 1/(R_T Δt) + 1/Ā_k', Ā = C + owned conductances (uncapped H on owned II faces, capped on IP
  faces) — a lower bound of the receiver's own weight in its closed-form solve, so no chain, no global solve. New blocks:
  `weights` (β̲ in Wk(7:8), fill_boundary), step A in pass_interfacial, `receive_II`, contained `gather_faces`. IP faces
  and pass_pure unchanged (M5 = old scheme there, β̲ = 1 for pure cells). No input key changed.
- Derivation + driver checks: scratchpad specs SPEC_M5_owner_cap.md (session scratchpad, may be gone). Drivers (copy of
  ~/Desktop/local_rates/s3_drivers, deleted): T4 random networks 0 range violations (2-ring), energy 4e-18; planted
  faults (receiver cap removed; β̲=1) caught; T1/T3 M5 = M4 exactly; T2 tilted slab M5 − M6 (fully implicit): ~0.03 pt
  at D 1e-3, 0.1–0.5 at 1e-2, 1.1–5.4 at 1e-1 (M5 can exceed exact there).
- Rejected by the user: an implicit uncapped point-Jacobi solve over the interfacial cells ("the advisor doesn't do an
  implicit solve"). Do not re-propose.
- Pending, only on the user's command: framework tex ~/Desktop/local_rates/sections/lr_coupling.tex (eq. lr_Hf, the
  explicit-face sentence, the Boundedness proof) still describes the old cap.

### Results (new setup, full runs t* 0–2.02; fit over t* 0.3–2; exact a = 2, b = 1)
| run | a | b | mean err t* 0.1–2 |
|---|---|---|---|
| cpd 10 old cap (deleted) | 1.919 | 0.92 | −5.0 % |
| **cpd 10 M5 cap (repo; monitor/Re0_cpd10_res_imp_*)** | 1.940 | 0.95 | −3.4 % |
| cpd 10 implicit uncapped (scratch only) | 1.948 | 0.96 | −2.7 % |
| **cpd 25 M5 cap (repo; monitor/Re0_cpd25_res_imp_*)** | 1.964 | 1.00 | −1.3 % |
| his cpd 10 / 25 / 50 | 1.966 / 1.980 / 1.988 | 0.96 / 1.02 / 1.01 | −2.0 / −0.48 / −0.11 % |
- The remaining ~0.7 pt to his cpd 10 is not from capping (uncapped implicit stays below him). Earlier ruled out:
  domain/sponge, energy budget, cut cells off the finest level, k_g, interface area (history, evening block).
- Nu oscillation t* 0.05–1 (period 1.5e-5 s at cpd 10, rms ~4 %): unchanged by the cap, much smaller at cpd 25.
  Cause open (mesh-scale, not boundary reflections).

### Next
1. Remaining steady gap (1.4 pt at cpd 10, 0.8 pt at cpd 25 to him): per-cell R_T = Sigma/(d_l/k_l + d_g/k_g) and face
   terms in the interfacial cells vs the exact profile (HR_Sigma, HR_dl, HR_dg are in amrviz; overlay/theta_profile.py).
2. Nu oscillation.
3. User's own thermal method (morning item 2) still open.
4. VALIDATION_PLAN.md sec. 1/3 still list cpd 50 and the 25.6 D octant (update only on command).
5. Unused inputs input_Re0_cpd50_res_imp / input_Re0_cpd100_res_imp (old setup); monitor/Re0_cpd50_res_imp_*, amrviz/Re0_cpd50_res_imp
   are not from these sessions: untouched.

### Tools
- overlay/fig2a.py `"label=<nusselt monitor>" ...` → overlay/fig2a.png (label must not contain "=").
- overlay/nu_interface.py `<nusselt monitor> <amrviz dir>`: Nu from interfacial T, T_L, T_G per frame.
- overlay/theta_profile.py `<plotfile> <D²/alpha_g>`: shell theta vs exact (yt; venv combustion).
- Background run with dt watchdog (zsh): `mpiexec -n 8 ./nga2... -i input_X > run_X.log 2>&1 &`, then a loop every
  60 s reading column 3 of monitor/X_cfl and killing the run if dt < Max dt/2. mpiexec needs the sandbox off.
- Run tips: from the case dir; input file name must equal input_<case name>; -i value cut at '/'.


## 2026-12-19 (evening): steady Nu deficit located in the interfacial cells (former START HERE)
Read: this block only. His note: ~/Desktop/local_rates/notes/advisor_note_extract.md is the ONLY source from him;
never draft questions to him (user, firm); anything the note lacks is ours to pick and state in one line.
Previous block (2026-12-19 morning): validation_handoff_history.md.

### NEXT STEP (do this first): cpd 10 at half dt — tests whether the face cap causes the Nu deficit
- One change from input_Re0_cpd10_res_imp: `Max dt : 2.5e-8` (was 5.0e-8). Halves the gas diffusion number 0.037 → 0.019.
- Run from a scratch folder in the case dir, e.g. halfdt_Re0_cpd10/ (copy nga2.dp.gnu.opt.mpi.exe + input_Re0_cpd10_res_imp,
  edit Max dt only there; input file name must stay input_Re0_cpd10_res_imp), so monitor/Re0_cpd10_res_imp_* stay untouched.
- 10800 steps, ~30 min on 8 ranks, background with dt watchdog (kill if dt < 1.25e-8); keep this session open.
- Check: CFLs (expect CFLa ~0.21), then fit a, b over t* 0.3–2 as in Results. Compare with a = 1.919 (dt 5e-8) and
  his 1.966. a rises toward 1.966 → the cap C/(2·dim) is the cause (see Next 1); a unchanged → cap ruled out, go to Next 2.

### User rules restated this session (user was angry at repeated mistakes)
- dt: probe every input from a scratch copy, read ALL CFLs, choose case parameters so diffusion (CFLv) binds, set
  Max dt so the adaptive dt never acts, Max CFL 0.5 (memory feedback-monitor-cfl). Never a placeholder Max dt.
- Size each case's domain/sponge from its own physics (memory feedback-case-setup-from-physics): the Re 0 octant had
  inherited the 25.6 D stream cube.
- NGA2 has no axisymmetric solver (amrmpcompstag is Cartesian only). User rejects "3D vs his axisymmetric" as the
  reason for the gap; do not argue it again without new evidence.
- Background runs die when the Claude session ends (first cpd 10 attempt was killed at step 1343).

### Re 0 inputs changed (input_Re0_cpd10_res_imp, input_Re0_cpd25_res_imp; they differ only in Base nx and dt)
- Fig. 2a uses cpd 10 and 25 (user: cpd 25 instead of 50). input_Re0_cpd50/100_res untouched (old setup, unused).
- Property Reynolds number 100 → 10 (sets mu_g = rho_g U_ref D/Re_p, U_ref = 0.15 c_g; alpha_g ×10, t* curve
  unchanged: only k and rho c ratios enter). D²/alpha_g = 1.3371e-4 s; Max time 2.7e-4 (t* 2.02);
  Output/Checkpoint/Diagnostic 1.0e-5/5.0e-5/1.0e-6.
- Domain length 25.6 → 6.4 D; cpd 10: Base nx 16, Max level 2; cpd 25: Base nx 40, Max level 2 (checked in the
  plotfile: finest level 160 cells over 6.4 D). Sponge radius 4.5, length 1.9 (1D spherical check: fixed T at
  r ≥ 4.5 D changes Nu ≤ 0.01 % up to t* 2).
- Liquid NASG pinf 8.11310e8 → 4.5e8, covolume 5.0e-4 → 1.06170e-4: same rho_l(1 atm, 293.15 K) = 1009.475, gamma, cv,
  cp; c_l 1539 → 854 m/s (c ∝ p+pinf; b > 0 limits pinf to ≳ half). Weber 0.5 → 2 (sigma/4, no flow at Re 0).
- Max dt (probes probe2_Re0_cpd10/25, CFLs flat): cpd 25 1.75e-8 (CFLv 0.46 binds, CFLa 0.37, CFLst 0.27);
  cpd 10 5.0e-8 (CFLa 0.43 binds, CFLv 0.21, CFLst 0.21; diffusion cannot bind at cpd 10).
- Gas diffusion number alpha dt/dx²: new cpd 10 0.037, new cpd 25 0.082, old cpd 25 0.056.

### Runs
- OLD cpd 25 (25.6 D, real NASG, We 0.5, Property Re 10, dt 1.2e-8): t* 2.02, 22.5k steps, 3.4 h, 8 ranks.
  Outputs moved to monitor|amrviz|restart/old_L25.6/ (with the user's 28-step cpd 10 run of 2026-12-18).
- NEW cpd 10: t* 2.02, 5400 steps, ~15 min; monitor/Re0_cpd10_res_imp_*, amrviz/Re0_cpd10_res_imp, run_Re0_cpd10_res_imp.log.
- NEW cpd 25: not run (user declined for now). monitor/Re0_cpd50_res_imp_* + amrviz/Re0_cpd50_res_imp (11:14, not ours
  this session): untouched.

### Results (fit Nu = a + b/sqrt(pi t*) over t* 0.3–2; exact a = 2, b = 1; his curves from overlay/advisor_fig2a.csv)
| run | a | b | mean err t* 0.1–2 |
|---|---|---|---|
| ours cpd 10 new | 1.919 | 0.92 | −5.0 % |
| ours cpd 25 old | 1.954 | 0.994 | −1.9 % |
| his cpd 10 / 25 / 50 | 1.966 / 1.980 / 1.988 | 0.96 / 1.02 / 1.01 | −2.0 / −0.48 / −0.11 % |
- Ours cpd 25 has the shape of his cpd 25 (max gap 3.1 %), sitting a steady 1.5 % below. Gap is all in a (steady
  conductance); b ≈ 1 → alpha_g, t*, initial state fine. Steady-error ratio cpd 10/25: ours 1.76, his 1.70.
- Ruled out (on data): domain/sponge; energy budget (dEliq/dt = Q to 2e-4); all cut cells on the finest level and
  no pure-liquid/pure-gas faces (VFlo = 1e-12, all mixed cells are interfacial); k_g constant (Sutherland n 1, T 0,
  simulation.f90:248); sum Sigma·V = exact area × 1.0003.
- Nu with an interface T instead of T_L,mean (T_L,mean rises 0.09 K by t* 2): T_L of interfacial cells → −1.2 %;
  mixture T → +1.2..1.8 %; T_G → +2 %.
- LOCATED (old cpd 25, t* 0.37 and 2.0; overlay/theta_profile.py): theta = (Tinf−TG)/(Tinf−Ts) in every pure-gas
  shell is 0.008–0.012 below exact, decaying outward; the T_L→T_G jump inside the interfacial cells is 0.035 vs
  exact 0.029 at R + mean d_g (0.3 dx) → interfacial-cell resistance ≈ 20 % too high.
- "Conduction into mixed cells : false" is by design: with Heat step implicit the heat step owns every face of an
  interfacial cell (interface_heat_rate.f90 pass 1); true would conduct them twice (die at simulation.f90:927).
  S3.1 slab drivers (~/Desktop/local_rates/RESUME.md): conduct_mixed path −22 % (half-filled slab) / −99 % (nearly
  empty gas); heat step −1.54/−0.29/−0.03 % at 2/4/8 cells (his −1.6/−0.40/−0.06). User suspected conduct_mixed;
  explanation given, not yet confirmed by the user.
- Nu oscillation: period 1.5e-5 s at cpd 10 (old and new setups alike), 6.7e-6 s at cpd 25; rms 4.3 % / 0.7 %;
  unchanged by a 4× smaller domain and 1.8× slower liquid → mesh-scale, not boundary reflections. Cause open.

### Next (after the NEXT STEP above)
1. Hypothesis behind the NEXT STEP: the face cap C/(2·dim) (heat_rate_tools.f90:317 lr_Hface; face_H in interface_heat_rate.f90, the
   min(..., Cb/(2 dim)) branch) binds at our diffusion numbers: uncapped/cap ≈ 6·gamma·(alpha dt/dx²)·w/(dd/dx)
   = 0.47 w/(dd/dx) at 0.056 → binds where dd < ~0.5 dx. Test = the NEXT STEP above. An instrumented count of capped faces needs a code
   change (spec → "implement" → driver-dev).
2. If the cap is not it: per-cell check of R_T = Sigma/(d_l/k_l + d_g/k_g) and the face terms in the interfacial
   cells against the exact profile (HR_Sigma, HR_dl, HR_dg are in amrviz).
3. New-setup cpd 25 run (~1.5–2.5 h), then overlay both on his curves.
4. Nu oscillation; user's own thermal method (morning item 2) still open.
5. Plan text is stale: VALIDATION_PLAN.md sec. 1/3 still list cpd 50 and the 25.6 D octant (update only on command).
6. Delete when done (case dir): check_Re0_cpd10/, probe_Re0_cpd25/, probe_Re0_cpd50/, probe2_Re0_cpd10/,
   probe2_Re0_cpd25/.


## 2026-12-19 (morning): band-conduction bug fixed; Fig. 2a cpd 10 checked; cpd 50 waits on 2 decisions (former START HERE)
Read: this block, then sec. 3 (run matrix, rearranged by his figures) and sec. 5 of VALIDATION_PLAN.md.
Previous block (2026-12-18, V0 steps 0–2): validation_handoff_history.md.

### Done 2026-12-19
- Plan rearranged (VALIDATION_PLAN.md sec. 3): order Fig. 2a → 2b → 3d → 3c → 3b → 3a → tables p3, p4, p5;
  33 runs (iso once per Re; cpd 100 and Fig. 3 cpd 50 dropped). Sessions: V1 = 2a, V2 = 2b, V3 = Fig. 3 + tables.
- 20 new inputs written (45 `input_Re*` total). All inputs: `Max CFL : 0.5`; rounded times: stream Max time
  4.0e-4 (Re ≤ 100) / 2.0e-4 (Re ≥ 1e3), Output/Checkpoint/Diagnostic 1.0e-5/1.0e-4/5.0e-6; Re0 Max time 2.7e-3,
  1.0e-4/5.0e-4/1.0e-5. Initial layer = 0.65 D/√Re. `tau` inputs (3) die until the tau mode exists.
  `Max dt` is a placeholder (comment "set from a probe run") in all except input_Re0_cpd10_res_imp (3.0e-8, CFLa 0.46).
  dt rule (user, firm): probe a few steps per case, set Max dt so the adaptive dt never acts, Max CFL 0.5.
- BUG FIXED (code, not committed): with `Conduction into mixed cells : false` (required by Heat step implicit),
  get_dQdt skipped conduction on EVERY band face (band = interfacial cells + 1 ring), and apply_heat_step only
  covers the faces of interfacial cells → insulating shell; Re0 cpd10 Nu fell to −92 % of exact at t* 0.1.
  Fix: new field `conduct_band` (amrmpcompstag_class.f90:134, default .false.; used at the x/y/z branches
  l. 2001/2060/2119: pure–pure same-phase band faces conduct); simulation.f90 sets fs%conduct_band=.true. in the
  implicit_heat_step block. Old cases unchanged. Backup of the old solver: scratchpad (may be gone).
- Re0 cpd10 check after the fix (to t* 0.09, examples/gas_over_liq_drop/check_Re0_cpd10/, 8 min, 8 ranks):
  mean error −4.0 % over t* 0.05–0.09; budget err −8e-5; Umax 0.06 m/s (Pe 0.08, parasitic currents OK);
  CFLa 0.46, CFLv 0.013. Nu oscillates around exact: ±24 % at t* 0.01 → ±5 % at 0.08, fixed period ≈ 1.5e-5 s
  in time (acoustic: PG swings 101.3–101.9 kPa, PGmin ≈ 2 % below ambient). His cpd10 curve wiggles ±5–8 % at
  log-even spacing (front crossing cells, different cause); early t* < 3e-3: −20 % in both codes.
- Overlay: overlay/fig2a.py (args `label=<nusselt monitor>`), overlay/advisor_fig2a.csv (his 4 curves from the PDF
  vectors, tick-calibrated; exact curve to 1e-3, his mean errors reproduced to 0.1 %), overlay/fig2a.png.
- Re0 cpd50 probe (probe_Re0_cpd50/, dt 1e-9, 20 steps, 154k cells, 6 levels): CFLst 0.083→0.093 (rising, binds),
  CFLa 0.077, CFLv 0.0105, CFLp 0.007 → dt ≤ ~4.5e-9. Cost to t* 2: Property Re 100 ≈ 600k steps (~80+ h);
  Property Re 10 ≈ 60k steps (~10–25 h; finest level grows with the thermal layer, maybe to ~1e6 cells).
  t* unchanged by Property Re (only k and ρc ratios enter; ours = real water/air: α_l/α_g 6.4e-3, effusivity 0.33 %).

### Open / next (ask the user first)
1. cpd 50 run of his method: user to approve `Property Reynolds number : 10` + `Max dt : 4.5e-9` in
   input_Re0_cpd50_res_imp (re-round periods for the 10× shorter physical time: D²/α_g = 1.337e-4 s → Max time 2.7e-4),
   then a 50-step probe (CFLst must stay < 0.5; real s/step), then laptop background (ask; watchdog on dt) or Mac
   Studio. Cost cuts offered: stop at t* 1; refine only near the drop; Mac Studio. If Property Re 10 is adopted,
   apply it to all Re0 inputs and re-probe cpd10 (its dt was set at Property Re 100).
2. User's thermal method at cpd 50 (user asked for it next to his): 3D dies unless `Heat step : implicit`; need the
   user's keys (presumably Heat step off + Heat rate resolved → R_T into relax_igmix_nasg_max_ent_finite, Conduction
   into mixed cells true?) and a case-name tag so outputs do not collide. Spec → "implement" → driver-dev.
3. Acoustic oscillation of Nu (V0 step 3, open since 2026-12-14): suspects = initial state (sharp T jump + Laplace
   jump; σ = 6.4 N/m from We 0.5 at U = 52 m/s) and slow wave exit from the octant (sponge 12–18 D). Not started.
4. Folders to delete when done: check_Re0_cpd10/, probe_Re0_cpd50/ (case dir). monitor/Re0_cpd10_res_imp_* and
   amrviz/Re0_cpd10_res_imp are the user's 28-step run of 2026-12-18 (untouched).
- Run tips: run from the case dir or a subfolder holding exe + input; the -i value is cut at '/', so the input must
  be in the working dir; the input file name must equal input_<case name>. mpiexec needs the sandbox off (socket bind).

## 2026-12-18: V0 steps 0–2 DONE — 3D case set up, compiled, NOT run (former START HERE)
Read: this block, SPEC_V0.md (the 3D spec as implemented), then sec. 0 and V0 of VALIDATION_PLAN.md.
PLAN 1 background: ~/Desktop/local_rates/RESUME.md START HERE; tex ~/Desktop/local_rates/local_rates.pdf.
User said: "don't run the case yet. just set it up. i'll check it and run it." → the user runs the cases; do not
launch runs unless asked in that message.

### Done this session
- V0 step 0 (TL 336 K / rhoL 892 open check): NOT a bug. Rerun 140 steps (scratch copy, temporary `hot_cells` dump):
  all 161 finest-level hot cells have VF 1e-12 – 1.7e-6, next to VF ≥ 0.995 cells; rhoL = NASG ρ(p,T) and
  TL = T(p,ρ) exactly; max(TL−TG) = 0.016 K → trace liquid reaching the gas temperature, as a whole-cell exchange does.
  Steps 277–400 not rerun. User: keep the monitor as it is (no VF filter on TL max / rhoL min).
- Decisions (user, 2026-12-18): V-D1 = sec. 1 defaults of VALIDATION_PLAN.md accepted; V-D2 = Tier A only for now;
  V-D3 = keep 2D (`Dimension : 2` path unchanged, old `input` untouched). V-D4 (laptop vs Mac Studio) still open.
- V0 steps 1–2: Explore + amrex-ref surveys, SPEC_V0.md written by the lead, driver-dev implemented it in
  src/simulation.f90 (3D path; lead fixed the drop-axis formula to the equivalent ellipsoid L = 2√(5·I/V));
  build: COMPILATION SUCCESSFUL, no warnings from simulation.f90. Nothing run in 3D yet.
- New keys (3D): Dimension, Domain (octant | quarter), Domain length (25.6 D), Mach number, Reynolds number (≥ 0),
  Property Reynolds number (Re0 only, sets μ_g; default 100), Weber number, Isothermal companion, `Heat rate : inst`
  (R_T = huge; requires Heat step implicit). 3D dies unless `Heat step : implicit` and Heat rate inst/resolved/modeled.
- Case name = Re<Re>_cpd<cpd>_<inst|res|mod>[_iso]; the code dies unless the -i file is named `input_`<case name>.
  Tags: res = resolved (advisor's resolved flux, no sub-grid layer), mod = modeled (+ sub-grid d_eff from the LSQ
  outer-flow fit), inst = R_T huge (T_l = T_g per interfacial cell, upper bound); _iso = drop at T_g, viscous heating
  only, net heat = heated − iso.
- Geometry: octant [0,L]³, drop at the origin, symmetry on x,y,z = 0 (Re0, still gas); quarter x ∈ [−L/4, 3L/4],
  y,z ∈ [0,L], symmetry y,z = 0 (Re > 0, stream along x). Sponge, tagger (6 neighbours + ω_x, ω_y), potential-flow
  start (sphere) all 3D. Monitor `_nusselt` gains: t*, Q exch, TL mean, Nu exch, dEliq/dt, Budget err; drop shape
  gains Lz/D. Q exch = f_sym·(−ΣHQ·vol)/dt (f_sym 8 octant, 4 quarter); Nu exch = Q/(π D k_g (T∞ − TL mean)), 0 in iso.
- 25 Tier-A inputs written (examples/gas_over_liq_drop/input_Re*): Re0 cpd10/25/50/100 res; Re100 cpd10/25/50/100
  res + inst + res_iso; Re10000 cpd10/25/50 res + mod + res_iso. Base nx / Max level: cpd10 32/3, cpd25 40/4,
  cpd50 40/5, cpd100 40/6. Sponge R/L: octant 12/6 D, quarter 4/2 D. Max time 20 D/U (Re100), 10 D/U (Re1e4),
  2 D²/α_g (Re0). Output/Checkpoint/Diagnostic 0.5/5/0.25 D/U (Re0: 0.1/0.5/0.05 t_th).
- Physical SI set (from amrcomp_impact_stag cpd100 scaling + examples/eos_relax/fit_eos.py `--mode nasg
  --constraint hugoniot`, scratch run): air γ 1.4, cv 717.50; vapor γ 1.3115622, cv 1482.33, q 3.26560e6,
  q' 4045.78; liquid NASG γ 1.4592522, p∞ 8.11310e8, b 5.0e-4, cv 2956.92, q 0, q' 8812.79 → ρ_l(293.15 K, 1 atm)
  = 1009.5, c_l = 1539 m/s. D 1 mm, Ma 0.15 (U = 52.351 m/s, D/U = 1.9102e-5 s), We 0.5 (σ = 6.3835 N/m),
  T_g 303.15 K, T_l 293.15 K, p 101325 Pa, ρ_g 1.1646, Pr 0.7, μ_l/μ_g 55, α ratio 24, D²/α_g = 1.3371e-3 s.
  Relaxation pT, Film model off, Conduction into mixed cells false, Max dt 1e-6, CFL 0.6, Subiterations 3.

### Open / next
1. User checks the 25 inputs and the 3D code, then runs. Question still open: should an `_iso` run be refined on the
   heated run's mesh? (iso runs skip the thermal-jump tag now, so their mesh differs from the heated run.)
2. V0 step 3 (pressure-wave check): the plan says `Heat step : off`, but 3D requires implicit → use a scratch copy
   of input_Re100_cpd10_res_imp renamed to its case name, Max time 3.82e-5 (2 D/U), report max |p − p∞| near the drop vs t.
3. V0 step 4: 50-step timing of each Tier-A configuration (scratch copies) → cost table → V-D4 with the user.
4. Then V1 (Re0 overlay fig2a), V2 (Re100/1e4, fig2b/fig3/table). Deferred: `tau` heat-rate mode (Tier B).
- Scratch (may be gone): TL check /private/tmp/claude-501/s/821597781824/scratchpad/hotTL; EOS fit .../scratchpad/fit.
- Earlier history: validation_handoff_history.md (2026-12-17 block), ~/Desktop/local_rates/RESUME_history.md.
- End state (user): after V4 the local-rate tex is ported into ~/Desktop/relaxation_framework (V5); repoint refs then.

## 2026-12-17: PLAN 1 DONE — PLAN 2 can start (former START HERE)
PLAN 1 result: `Heat rate : modeled` + `Heat step : implicit` (+ `Conduction into mixed cells : false`, `Film model : off`)
runs the advisor's method; summary and the one open check (TL max 336 K in the smoke run) in
~/Desktop/local_rates/RESUME.md START HERE. Tex: ~/Desktop/local_rates/local_rates.pdf (sec. 5 heat step, sec. 8).
Read: this block, then sec. 0 (rules, agent ladder) and the section of your session in VALIDATION_PLAN.md.
- Goal: run the advisor's validation cases (heat_flux_note.pdf sec. 5–6: drop in still gas, drop in a stream at
  Re 10 – 1e5, 10–100 cells per D) with the NGA2 implementation of his method, and overlay our results on his.
- Prerequisite: PLAN 1 (~/Desktop/local_rates/PLAN_local_rate_impl.md; its handoff: ~/Desktop/local_rates/RESUME.md).
  PLAN 1 status: not started. V0 (3D octant/quarter, naming, inputs, pressure-wave check, cost table) may start
  earlier only if the user says so.
- Case state: 2D planar only (dies unless nz = 1); film model `bl` (now diagnostics only after the framework rewrite);
  outputs gas_over_liq_drop_cpd64/128/256 (Dec 14–15 runs: Nu 22.6 / 29.9 / 31.1 over 2–4 D/U, not converged) —
  keep them, do not overwrite. Earlier history of this case: ~/Desktop/local_rates/RESUME_history.md.
- End state (user): after V4 the local-rate tex (with this validation) is ported into ~/Desktop/relaxation_framework
  (PLAN 1 S5, VALIDATION_PLAN V5) and ~/Desktop/local_rates is removed; repoint references here to the framework.
- Next: V0 step 1 (Explore + amrex-ref lookups), decisions V-D1 – V-D4 with the user.

(empty — sessions of VALIDATION_PLAN.md add their finished detail here. Before 2026-12-17 the case history is in
~/Desktop/local_rates/RESUME_history.md: inversion film, mesh E, pressure waves, Nu results.)
