# gas_over_liq_drop — validation handoff
Rule: update START HERE (≤10 KB) at the end of every session; move finished detail to validation_handoff_history.md
(read only by section on demand).


## START HERE (2026-12-23): evaporating drop in a stream (`_cfm`), resolved and modeled layer
Goal (user): validate the MODELED layer with evaporation, resolved and modeled runs of the same case, Sh against
Ranz-Marshall (2 + 0.6 Re^1/2 Sc^1/3). Method: ~/Desktop/relaxation_framework/PAPER_HANDOFF.md. The heat-only block below is older and still open.

### Setup: input_Re{1000,10000}_cpd10_{res,mod}_cfm, input_Re{100,1000}_cpd25_{res,mod}_cfm (file name = input_<case name>)
- One key, `Heat rate : resolved|modeled`, sets the heat AND the vapor layer, gas side only, in interfacial cells only. If the
  flow fit fails, a cell uses the resolved distance; how often is NOT checked.
- Air 373.15 K, D 1 mm, Mach 0.15, We 1, Pr 0.7, Sc 0.6, quarter domain. The drop starts at its wet bulb (299.83 / 299.95 / 300.00 K for
  Re 100 / 1000 / 10^4). Le Metayer & Saurel 2016 water, pinf lowered to 3.54e8 (sound speed 854 m/s; density and p_sat kept).
- cpd10: Max dt 5e-8, 7000 steps, about 25 min on 8 ranks. cpd25: 1.8e-8, 19445 steps, about 3.5 h. Max time 3.5e-4 = 20.3 D/U.
- Do not use Ts, Nu Ts, Nu exch with the mass step on (Ts leaves out the latent heat). `_massstep` values are for the quarter (x4).

### Code changed in src/simulation.f90 (uncommitted)
- Faces of cells that hold liquid start at rest (face_has_liquid, 3D potential start). Before, the liquid started moving (3.5 m/s mean at
  cpd10, 0.8 at cpd25) and the cpd10 drop stretched to 2.5 D. The 2D start is unchanged.
- The heat-only stream runs used the OLD start: Re1000_cpd25_mod_cf drifted 0.18 D and stretched 5 %, Re100_cpd25_res_cf drifted 0.21 D.
  Their Nu is slightly affected; not rerun.
- Yv is written to the plotfiles when the mass step is on.

### Results, Re 1000 modeled, new start (Sh.pdf; Ranz-Marshall 18.00)
| tU/D | Sh cpd25 | Sh cpd10 |
|---|---|---|
| 4-8 | 18.45 (+2.5 %) | 16.24 (-9.8 %) |
| 8-12 | 18.33 (+1.8 %) | 16.28 (-9.6 %) |
| 12-16 | 18.05 (+0.3 %) | 16.01 (-11.1 %) |
| 16-20 | 17.74 (-1.5 %) | 15.54 (-13.7 %) |
- 0 failed cells at every step. Drop length 0.89-1.01 D (cpd25), 0.87-1.02 D (cpd10); moved 0.087 and 0.069 D by the end.
- Sh still falls slowly at the end: do not quote the 12-16 match as the error. Not grid converged.
- OPEN: the drop first drifts slightly UPSTREAM (-0.023 D at cpd10, -0.003 D at cpd25), cause unknown.

### Next
1. NOT RUN: every resolved case, and Re 100 / 10^4. First input_Re1000_cpd10_res_cfm (largest difference expected), then cpd25_res.
   Without them nothing shows that the model helps.
2. Before trusting any Sh, check `Drop dx/D` and `Drop Lx/D` in `_nusselt`.
3. python -I plot_Sh.py Re1000_cpd25_mod_cfm Re1000_cpd10_mod_cfm Re1000_cpd10_res_cfm -> Sh.pdf (one Re per figure; panel b = first case).

## EARLIER, heat only (2026-12-21, evening; run status 2026-12-22 12:37): coupled heat step (cf) validated at Re 0 cpd 10; Re 0 cpd 25 cf running
Read: this block only. His note: ~/Desktop/relaxation_framework/refs/advisor_note_extract.md is the ONLY source from him;
never draft questions to him (user, firm); anything the note lacks is ours to pick and state in one line.
Previous block (Fig. 3d Re 1000 net Nu 18.00, outlet BC fix): validation_handoff_history.md, "2026-12-21 (day)".
User rule: keep only the final results in the case; no leftover run folders, backups or old/fix-labelled copies.
Theory/code of `Heat step : coupled`: ~/Desktop/relaxation_framework/PAPER_HANDOFF.md START HERE, Section 10 of main.pdf.

### Re 0 cpd 10, coupled step (input_Re0_cpd10_res_cf, only Heat step differs from _res) — DONE
- Mean Nu error vs exact, t* 0.1-2: cf -2.24 %, implicit -2.56 %, advisor -2.0 % (note) / -2.06 %.
- The gain is the exchange heat: Q_cf/Q_impl - 1 = +0.3-0.4 % (mean +0.32 %, range -0.3..+1.4 %); Ts moves 0.001 K.
- 5400 steps, 0 failed cells (up to 70 interfacial cells), MT failed 0; energy drift at the end 1.633e-4 vs 1.627e-4
  (implicit); same cost (~10.6 min, 8 ranks).
- Heat-step 'Relative residual' 1.5e-5 (implicit 1e-16) is NOT a leak: in cf mode st(3) sums d(E_l+E_g)V over the
  interfacial cells only, so it carries the face heat from pure neighbours and the p_j dV_l work.
- cf plotfiles lack HR_Sigma (ts_interface.py fails); use the monitor columns Ts (17) and Nu Ts (18); sampling the
  monitor Ts at the 1e-5 frames gives the same -2.24 %.
- Figure: overlay/fig_cf.pdf (overlay/fig_cf.py): (a) Nu vs exact + advisor cpd 10, (b) % error with thin full
  series and the mean lines, (c) Q_cf/Q_impl - 1. Nu oscillates +-5 %, in pha### Running / queued (user runs them, one at a time) — status 2026-12-22 12:37
Case names are now Re<Re>_cpd<cpd>_<rate>_<off|imp|cf>[_iso] (outputs, inputs, scripts renamed); rebuild (make -j8)
after the current run, the running executable still has the old name check.
1. DONE, not analysed here: Re1000_cpd25_mod_cf (2026-12-21 16:54-18:34, 10000 steps to 2.0e-4) and
   Re1000_cpd25_mod_cf_iso (19:49-21:18, 10000 steps). plot_Nu.py reads both (net Nu, Nu.pdf). Still to do: step-by-step
   comparison with Re1000_cpd25_mod_imp: Q exch and Nu exch ratio vs time, Nu Ts and Nu exch over t 1.6-2.0e-4
   (implicit: Nu exch 18.93, Nu Ts 19.11, net 18.00), Failed cells, energy drift, cost/step. Outlet: implicit _mod was
   foextrap to 1.5e-4 then interior (restart); cf is interior from t = 0. Extend fig_cf.py or a Re 1000 analogue (fig3d style).
2. DONE, not analysed: Re100_cpd25_res_cf (2026-12-22 10:13-12:07, 10000 steps to 2.0e-4); plot_Nu.py reads it.
3. DONE 2026-12-22 14:40 (15429 steps, to 2.7e-4), not analysed. Status when started 12:21, 6 ranks: input_Re0_cpd25_res_cf, Max time 2.7e-4; at 12:37 step 1921,
   t 3.36e-5 (12 %), ~2 h total, ends ~14:25. Compare with Re0_cpd25_res_imp (implicit -0.48 %, advisor -0.4 %),
   add to fig_cf.

e1000_cpd25_mod_cf_iso.

### What remains from his note (besides the outlet), reported to the user 2026-12-21
- Not implemented: `Heat rate : tau` (Fig. 3b, R_T = 1/(tau_T K_TT) per cell); optional windward local-Nu monitor
  (his open item, 88 vs 116 at Re 1e4).
- Implemented, not run: Fig. 2a cpd 50 (current setup); Fig. 2b all (Re 10/30/100 res cpd 25, Re 100 inst cpd 10,
  _iso); Fig. 3d other points (Re 1e3 cpd 10; Re 1e4, 1e5 cpd 10 + 25); Fig. 3c all; Fig. 3a (inst, cpd 10);
  tables p3/p5 follow from these. 3D Re 1e4/1e5 at cpd 25 will cost far more than Re 1e3.
- Verification p4 not matched: NASG liquid shock tube (order 0.8); heat budget (his 3e-8; our 'Budget err' ~6 % at
  Re 1000 includes p dV work and liquid KE, not comparable, unchecked).
- Our open items: cpd 10 residual in Fig. 2a (0.56 pt, parked); Nu oscillation (Fig. 2a cpd 10); cells that gain gas
  within a step have kg = 0 for that step (fix: get_viscosities before set_heat_rate, user's choice pending).
- His "still open" (future, not to reproduce): Mach 5.12 with modeled flux, Sherwood/mass transfer, recovery
  temperature, thin films, tiny gas volumes.

### Next
0. Finish the cf runs above; then decide whether cf replaces implicit for the remaining validation runs.
1. Choose the next validation runs from "What remains" (user decides; 3D Re 1e4/1e5 at cpd 25 are costly).
2. Other stream runs (Fig. 2b, Fig. 3) need `Outlet face velocity : interior` in their inputs.
3. Fig. 2a: our curves start at t* 0.075 because Ts comes from plotfiles; earlier coverage needs more frames
   early in a Re 0 run (Output period) or a Ts monitor column from t = 0 (Re 0 runs predate the 'Nu Ts' column).
4. examples/gas_over_liq_drop/input (2D) shows deleted in git (not by Claude): git checkout -- examples/gas_over_liq_drop/input.

### Tools
- overlay/fig3d.py <heated nusselt> <iso nusselt> <Re> -> overlay/fig3d.pdf (window t0, t1 in the script). Current:
  python overlay/fig3d.py monitor/Re1000_cpd25_mod_imp_nusselt monitor/Re1000_cpd25_mod_imp_iso_nusselt 1000
  Sandbox: ~/.matplotlib is read-only, run with MPLCONFIGDIR=<dir with stylelib/nga2paper.mplstyle copy>.
  usetex style: escape % as \\%.
- overlay/peaks.py <plotfiles>: location of the PG and TG maxima and the hot-region extent (level-2 grid).
- Leaf-cell line through a point: inline yt snippet (all_data, mask |y-y0|,|z-z0| < dx/2); ds.r[a:b] with equal
  y,z ends is empty, and ds.ray returned nothing.
- Outlet diagnostics (overlay/, yt level-2 covering grid on z = 0; run with python -I):
  outlet.py <plotfiles> (dT min/max, wake y-extent, U min at x = 2, 4, 6, 7, 7.6 D); outlet_p.py <plotfiles>
  (p at inlet/outlet, hot-cell fraction, outlet backflow, rho at the hottest point).
- Net Nu by hand: paste heated and _iso nusselt (cols 1, 2, 12 Q exch, 14 Nu exch) matched by step;
  Nu_net = Nu_exch (1 - Q_iso/Q_h).
- overlay/fig2a.py "<cpd>=<nusselt monitor>[,<Ts file>]" ... -> overlay/fig2a.pdf (nga2paper style). Current figure:
  python overlay/fig2a.py "10=monitor/Re0_cpd10_res_imp_nusselt,overlay/Ts_Re0_cpd10_res_imp.txt"
  "25=monitor/Re0_cpd25_res_imp_nusselt,overlay/Ts_Re0_cpd25_res_imp.txt"
- overlay/fig_cf.py -> overlay/fig_cf.pdf: Re 0 cpd 10 implicit vs cf (paths fixed in the script).
- overlay/ts_interface.py <amrviz dir> <out.txt>: Ts(t) per frame (yt; venv combustion).
- overlay/nu_interface.py <nusselt monitor> <amrviz dir>: Nu from interfacial T, T_L, T_G per frame.
- overlay/theta_profile.py <plotfile> <D^2/alpha_g>: shell theta vs exact.
- overlay/dt_sweep.py: dt-sweep table (finding 4).
- Restart runs: own dir with the exe, input copy named input_<case name> (Restart from, Max time edited in the copy),
  restart/<case>/<time> copied as a real directory; run from that dir so the case monitors are not overwritten.
  dt watchdog: zsh script that starts mpiexec in the background and every 60 s reads column 3 of monitor/<case>_cfl,
  killing the run if dt < Max dt/2 (mpiexec needs the sandbox off). Merge its outputs into the case (monitor rows by
  step, frames renumbered, checkpoint copied), then delete the run dir. Laptop: 8 performance cores -> run 8-rank
  jobs one after another, not side by side.
- Run tips: from the case dir; input file name must equal input_<case name>; -i value cut at '/'.
- Scratch debug build: copy src/, tools/ and the case (GNUmakefile, src, build) into a scratch mirror, edit there,
  make NGA_HOME=<mirror> (only changed files recompile). -ffast-math removes x.ne.x NaN tests: use
  iand(shiftr(transfer(x,1_8),52),2047_8).eq.2047_8.
