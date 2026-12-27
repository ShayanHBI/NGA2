# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-27 (session 47).

## START HERE (2026-12-26, session 38)
**GOAL (user, 2026-12-25): the coupled non-local finite-rate relaxation framework must be FINISHED. Everything else is secondary. The user says it is taking too long: do not get fixated on unimportant things; no side investigations, no new test campaigns unless one blocks an item below.**
Finished means [list by Claude, from the open items below; the user may change it]:
1. Gas supply at 10 cells/D closed: still drop, Re 100 and Re 1000 accepted. **Re 100 and Re 1000 PASS (2026-12-26, flat profile + profile conduction); still drop PASS too (+0.63 %). CLOSED.**
2. That step in the repository. **DONE 2026-12-26 (session 38), uncommitted.**
3. Hot gas: plane solved without the expansion in T_g - T_l. **DONE in the merged scratch solver, section in main.tex.** Ported.
4. Framework used in amrcomp_impact in place of split-remix. **Runs in 2D, in the repository (key `Heat step : coupled`)**; left: 3D with the gas supply step.
5. The document: gas supply step and profile conduction written in, conclusions and abstract no longer stubs. **DONE in session 37; the user has not read it yet.**
Work on them in this order.
**SCOPE (user, 2026-12-25): do not expect good results from the resolved mode when the mesh does not resolve the boundary layer; the modeled mode is for that. Even the modeled mode will not be good at very high Re on a too coarse mesh. This is expected, not a defect: do not chase it.** For item 1 this means: accept or reject on the still drop, Re 100 and Re 1000 in modeled mode at 10 cells/D, then move on; Re 10^4 at 10 cells/D is not an acceptance case.
**RESUME HERE (new chat; user, 2026-12-25: "keep going until the framework is finished").** State of the work in progress; update this block at every finished step:
- **1. Gas supply at 10 cells/D: CLOSED (2026-12-26).** Still drop with flat + profile conduction, from t = 0: mean error of Nu +0.63 % over 0.1 <= t* <= 2 (limit 5 %; resolved two-point -2.24 %, 25 cells -0.16 %). The +5 % of the short runs was a restart transient. Monitors and evaluator: drivers/gas_supply/solver_copy/runs/still_flat; table at the end of solver_copy/RESULTS.md. Nothing is running.
- **2. Document: DONE.** In main.tex since session 37: sections/gas_flow.tex (Section 13; symbols agreed by the user; with profile conduction, eq. gf_K), Leveque profile and laminar fit in thermal_rate.tex (eqs. tr_profile to tr_exp, tr_lam), tab_cr_mod redone with Leveque (drivers/chemical_rate/lev: profile error at most 1.5 %, exponential 21 to 27 %), results table tab_stream_gf in validation.tex, conclusions, abstract. The older runs of Section 14 (exponential, erf fit, no correction) are marked as such. Curved layer left out (user). Old tex and PDF: backups/session37_tex. The user has not yet read the new text.
- **3. The port: DONE and checked (2026-12-26, session 38).** Merged solver in the NGA2 working tree, uncommitted. Differences from drivers/merged_solver/files: in amrcomp_impact the debug print of check_state and the `step_wall` column are gone. Keys added: gas_over_liq_drop, the four `input_*_mod_cfm`, lines 40 to 47 (accepted settings, linear plane); amrcomp_impact/input_cpd50, lines 35 to 43, with `Heat step : local`, so the case runs as before. Check in a scratch mirror, monitors compared step by step: Re 100 accepted settings (60 steps) and impact input_E (20 steps) equal the scratch build; defaults equal the version before the port (drop 20 steps, impact pT 20 steps); only round-off columns differ. stefan and drop_vap build, not run. The coupled impact case has the SAME case name as the local one: change the `Cells per diameter` label or it overwrites those outputs.
- **4. NEXT STEP, START HERE: impact case in 3D with the gas supply step. Built and run in scratch (session 38)**, 15 steps at 12.8 cells/D: drivers/impact_3d (RESULTS.md, patch against the ported tree, inputs, monitors). Left: (a) the user's word to put the patch into the repository; it also removes a 100 to 5000 K window in plane_state that made the nonlinear plane fail in the dimensionless impact case; (b) **negative Y_v from the supply correction** (-2.4e-4, creates vapor at 7 to 70 % of the evaporation per step), a modeling decision, no clipping; (c) a longer run. **ORDER (user, 2026-12-26): (b) first, in a fresh chat, scratch copy only, limited to one traced cell and a derived fix; steps, rebuild and leads at the end of drivers/impact_3d/RESULTS.md. Then the CASE LIST below.** Re 3e5 at 50 to 100 cells/D is outside the resolved range (expected, see SCOPE).
- **4(b) DONE, in the repository, uncommitted (2026-12-26, session 39): negative Y_v traced and fixed** (thickness search stopped at 1/ell = 100, face value overshot the outer gas). Results and patch: drivers/impact_3d/RESULTS.md last section, negative_Yv/fix.patch. Re 100 and Re 1000 unchanged over 60 steps. Both patches (impact_3d and this one) applied to the NGA2 working tree with the user's word; all four cases build; input_cpd50 has the supply and layer keys at their defaults (off). Tex: sec_gf_small and one sentence of the conclusions rewritten (old: backups/session39_tex). Points (a) and (b) of item 4 are closed; (c), a longer 3D run, is open. Next: CASE LIST.
- **CASE 1 of the CASE LIST DONE (2026-12-26, session 40; user: keep k_l = 0 for condensation, example into the repository, results into the tex).** examples/evap_1d (new, uncommitted: input = evaporation on 128 cells; condensation: `Case` and `Far vapor mass fraction : 0.7`; plot_evap.py; monitors of the four runs in monitor/). Tex: sec_val_evap1d in validation.tex with fig_evap1d and tab_evap1d, one sentence in conclusions, abstract, Further cases shortened; old tex: backups/session40/tex. nx128 against the EOS-density reference: displacement +0.26 / -0.14 %, mass +0.33 / -0.21 %. Derivation, check, errors: drivers/evap_1d/RESULTS.md. Not traced: liquid remnant and y-nonuniformity after a face crossing in evaporation, pressure pulse at crossings in condensation (Section 9 there). Then case 2, done, next block.
- **CASE 2 of the CASE LIST DONE (2026-12-26, session 41; user's word for repository and tex).** Stefan problem with a conducting liquid (the user finds "two-phase" confusing: do not use it for this case). examples/stefan_cond_liq (new, uncommitted: input = far liquid +3 K, 128 cells; cold: `Far liquid superheat : -3`; plot_stefan_cond.py; monitors of the four runs in monitor/). Tex: sec_val_stefan_cond in validation.tex with fig_stefan_cond and tab_stefan_cond, conclusions, abstract, Further cases shortened; old tex: backups/session41/tex. nx128, hot / cold, against constant densities: displacement +3.3 / +2.3 %, mass -1.9 / -3.0 %; against the EOS densities: displacement +0.14 / -0.18 %, mass +0.16 / -0.16 %, heat from the vapor -0.07 / +0.21 %, with the liquid +0.58 / +1.01 %. No failed or held step. Derivation, check, errors: drivers/stefan_2phase/RESULTS.md. Known, not investigated: VF not uniform in y after crossings, 0.14 of a cell in hot nx128. The user has not read the new text yet. Then case 3, next block.
- **CASE 3 of the CASE LIST DONE (2026-12-27, session 45).** Both fixes and the local gas viscosity are in the repository (user's word), uncommitted, regression done: drivers/hot_drop/trace_cell/fix_run/HANDOFF.md. gas_over_liq_drop has an optional key `Run label` (added to the case name); hot case = input_Re100/Re1000_cpd10_mod_cfm_hot, plot_hot.py, outputs in monitor/ and amrviz/. Tex: sec_val_hot with fig_hot and tab_hot, second donor test in sec_gf_small, exchange heat in sec_vf_C, conclusions, abstract, nomenclature; old tex: backups/session45_tex. Nu_f +5.6 % (Re 100), +19.8 % (Re 1000) against Renksizbulut and Yuen 1983.
- **The +20 % at Re 1000 (session 45, by Claude, do not reopen):** the layer thickness has no vapor outflow; derived factor 0.896 at B = 0.21 (drivers/hot_drop/outflow.py, tex eq. val_hot_B), leaves +7 % against a 5 % standard deviation. Written as a limit of the model, NOT put into the code: it would need new runs of all stream cases.
- **USER, 2026-12-27: reads no reports, answers no questions; finish the tex and the code with appropriate test cases over the coming sessions. Decide alone, log here.** Rules that stand: no commits, no long background runs, nothing deleted that Claude did not make.
- **SESSION 47 (2026-12-27): RESUME HERE. The list of session 46 is done (tex, figures, PDF); no run is open (the finer ratio 30 drop was dropped by the user, too expensive); see `REMAINING.md`.** User: no commits by Claude; runs for the Mac Studio are set up completely, then the user commits, pulls there and runs.
  - Verification: numbers of the repository class everywhere; new check T8 (forces, stiffnesses, limits) in drivers/coupled/repo_class/drv_coupled_proto.f90, figures by repo_class/make_verif_figs.py (nga2paper). Two of 1616 one-step cases lower the entropy: stated in Section 8.4, conclusions, abstract.
  - drop_vap: key `AMReX max grid size` (default 32). All cases build in a scratch copy.
- **SESSION 46 (2026-12-27; user: decide alone, do not report). Done, see session 47: `REMAINING.md` (same folder), it lists everything left with numbers and file names. Order: A (verification numbers), B (drop at density ratio 30), D (last pass, build).**
  1. **Concave fit: DONE.** heat_rate_tools.f90 lines 199-200 (repository, uncommitted); drivers/thermal_rate/s4_concave.
  2. **d^2 drop at density ratio 30: run DONE, tex open** (REMAINING.md, B). The run is 4 to 6 % too fast; a coarser mesh indicates a first-order mesh error (numbers in REMAINING.md).
  3. **Section "Faces between interfacial cells" merged: DONE.** Review corrections of all sections: DONE (REMAINING.md, C).
  4. **verification.tex holds numbers of an old prototype with another chemical force: rerun with the repository class DONE, tex open** (REMAINING.md, A). New finding: 2 of 1616 completed one-step cases lower the entropy, far from equilibrium; two sub-steps remove it.
- **Older list (session 45), superseded by the four items above; cases 4, 5 and the long 3D impact run stay future work:**
  1. Case 6, d^2 drop at density ratio 30 (setup in the CASE LIST): fluid fit, reference tables, input in a scratch copy, 16+1 mesh only. Est. 1 to 1.5 h on 8 ranks: run it in foreground pieces of at most 10 min with checkpoints (restart differs in the 6th digit), own `Run label`. Then the tex, Section 14.5 (sec_val_d2).
  2. Case 5, mesh study at Re 1000: only 10 and 25 cells; take the 50-cell row out of the list in the tex. A 25-cell run with the correction is hours: do it only if the user starts it.
  3. Case 4, weak shock: the data paper (Goossens et al.) is NOT in Zotero. Without the paper no case and no citation: keep it in the tex as future work.
  4. 3D impact, longer run (item 4(c)): demonstration, needs the Mac Studio; not a condition for finishing.
  5. Last pass: read the whole document once for consistency (stale STATUS comments, "none has been run", Section 9.9 outlook), final build. Then it is finished.
- Optional, hours, ASK: 25-cell run at Re 1000 with profile conduction (the present reference 17.50 is without the correction).
- **Accepted results, 10 cells/D, Sh at 12 to 14 D/U:** Re 100 6.56 (-1.2 % to 6.64), Re 1000 18.04 (+3.1 % to 17.50, -0.7 % to 18.16). Curved layer 6.89 and 18.49 (+5.7 %, FAIL). Table: end of solver_copy/RESULTS.md.
- Hot-gas plane and coupled step in the 2D impact case: done and tested in scratch (drivers/hot_plane, drivers/impact_coupled/RESULTS.md), part of drivers/merged_solver.
- Details of session 36: history, "Moved in session 37".
- **Waiting for the user:** read the new text of the document; review and commit the port.
**CHAT RULE (user): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
**REFERENCE RULE (user, 2026-12-24): the regular conventional reference solution is ALWAYS shown. A modified one (EOS density, variable density, T_sat(p_I), ...) comes ON TOP of it, never instead of it: in figures, tables, printed errors and text.**
**No results of the advisor in the tex** (numbers, curves, "he reports"); citing his method (HeatFluxNote2026) is fine.

Goal (user, option 2): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (committed by the user, 9bd543f0) and runs in examples/stefan, drop_vap and gas_over_liq_drop. Working mode: no commits by Claude; the user runs the long cases or approves each background run; tests only as short foreground runs in a scratch copy.

### State in one paragraph
Resolved mode: close to validated (still drop -2.24 / -0.16 % at 10 / 25 cells per diameter; Stefan within 0.06 % of the reference with the liquid inertia; d^2 within 0.6 % in time of the EOS-density model, one grid). Modeled mode: first resolved/modeled pairs done, the model works at 10 cells/D: Sh +20 % at Re 1000 (13.4 -> 16.1), +86 % at Re 10^4 (28.1 -> 52.3). In the repository NOT yet accurate: at Re 1000 Sh stays 11 % below the 25-cell run (solver copy with the supply step: 0.9 %); at Re 10^4 one mesh only, Sh agrees with Ranz-Marshall and Nu with Whitaker. The repository is not ready for the Mach 5 impact (block linear in T_g - T_l, split-remix); the merged scratch solver has both replaced.

### Gas supply step (item 1, closed): what to keep in mind
- Method: design/modeled_face_flux.pdf and Section 13. Results: drivers/gas_supply/*/RESULTS.md. The step was developed for low Mach number next to the interface.
- Always check T_g and p_g of the WHOLE field (`_simulation` monitor), not the supply monitor.
- Known: front 60 deg too dry; cold cells with almost no gas (Re 10^4: 107 steps, to 160 K); the examples stefan and drop_vap do not call the step.

### CASE LIST (user, 2026-12-26: "we'll take care of all"). Cases 1 to 3 done; cases 4 and 5 also in the tex, Section 14 "Further cases"
1. **1D evaporation into air, and condensation from humid air.** **DONE, session 40 (RESUME HERE).** Similarity solution with Stefan flow. Diffusion and heat together at strong mass flux; first condensation test. Resolved mode, cheap.
2. **1D Stefan (Neumann) problem with a conducting liquid.** **DONE, session 41 (RESUME HERE).**
3. **DONE, session 45 (RESUME HERE).** **Drop in a hot stream**, several hundred K hotter, Re 100 to 1000. Renksizbulut and Yuen correlation (with blowing). Modeled mode, nonlinear plane. Needs the negative Y_v fixed. The layer thickness has no blowing effect: expect a difference.
4. **Small water drop behind a weak shock**, low Re, resolved layer. Goossens et al., shock tube evaporation data. The bridge to Mach 5.
5. **Mesh study at Re 1000**, 10, 25 and 50 cells/D with profile conduction (50 on the Mac Studio, user's run).
6. **Linear d^2 drop in still air, density ratio 30** (added by the user, 2026-12-26; not in the tex list "Further cases" yet). examples/drop_vap has ratio 1.5: the gas layer never becomes steady, so d^2(t) is curved (tex 14.4, eq. val_d2law, dotted line in fig_d2). Ratio 30 gives a nearly straight line and tests the fast recession, listed as untested in 14.4. Resolved mode.
   - 1D model (drivers/drop_vap/d2_law/lin.py, arguments X re Ng), largest distance from a straight line over d^2 = 0.9 to 0.1, r_e = 3 R0: 0.162 at ratio 1.5, 0.025 at 30, 0.019 at 100. At 30 the slope still falls 24 % from d^2 = 0.7 to 0.1, mostly from the outer boundary at 3 R0, and the run will be steeper than the d^2 law, which has no outer boundary.
   - Setup: refit the fluid with drop_vap/fluid_fit (X = 30, alpha_l = alpha_g/2 kept, i.e. k_l = 0.69 W/(m K); for 16+1 half the sound speeds, c_g = 18 m/s, so that the acoustic limit does not halve dt); new reference table with water_model.py (life about 5.3 ms) and the EOS-density one with eos_ref.py; a new `Run label`, or it overwrites drp_b16_l2.
   - Cost on 8 laptop ranks [scaled from drp_b16_l2, not timed]: 16+1 (18 cells per R0) 1 to 1.5 h, twice that without the lower sound speed; 16+2 (37 cells) 11 to 16 h. Ratio 100: 3 to 5 h and 1.5 to 2 days. Do 16+1 first, 16+2 only if wanted for the paper. The run needs the user's go.
Mach 5 impact afterwards, as a demonstration. The references of cases 3 and 4 are from Claude's memory and NOT in Zotero: get the papers and check conditions and data before setting up; no citation in the tex before that. For cases 1 and 2: solution derived and checked numerically first, inputs in a scratch copy, then one `input` per case agreed with the user.

### CASE 3 (drop in a hot stream): started in session 42, see RESUME HERE and drivers/hot_drop/RESULTS.md; the list below is the original plan, (a) to (d) done
- Papers, the user adds them to Zotero (titles checked by web search 2026-12-26, papers NOT read): (1) Renksizbulut and Yuen 1983, Experimental Study of Droplet Evaporation in a High-Temperature Air Stream, J. Heat Transfer 105(2), 384-388, doi 10.1115/1.3245590: Nusselt correlation, properties at film conditions but free-stream density in Re. (2) the same authors, Numerical Study of Droplet Evaporation in a High-Temperature Stream, same issue, 389-397: Re 10 to 100. (3) Renksizbulut, Nafziger and Li 1991, A mass transfer correlation for droplet evaporation in high-temperature flows, Chem. Eng. Sci. 46(9), 2351-2358: for Sh.
- Order: (a) extracts of the papers (range of Re, T and B, property reference state, definition of B); no citation in the tex before that. (b) Lost interface area, drivers/drop_vap/AREA_LOSS.md: cause traced, no fix derived; seen in drop_vap, check first how large it is in the stream drop. Fix = the user's decision. (c) Fluid, Re, T, mesh and time from the ranges of the papers; start from examples/gas_over_liq_drop. (d) Scratch copy, estimate the run time, ASK.
- The negative Y_v (condition of the CASE LIST) is fixed since session 39.

### Other open work
- Nu/Sh = 1.16 in the modeled Re 10^4 run (1.05 to 1.06 in the correlations): the drop still warms, cause unknown.
- drop_vap 24+2 (est. 4.5 h) for a second grid; lost area (18 % low, enters every conductance; AREA_LOSS.md): fix before case 3.
- Stefan: order of accuracy once nx 32 (to 5 ms) and nx 64 are run by the user; the remaining offset (up to -0.7 um) is not explained.
- The document can be split: A = Sections 2 to 8, B = Sections 9 to 14.

### Facts to know
- `_simulation` monitor: Y_v min and max are of fs%Yg, clamped to [0,1] by get_primitive; negative Y_v shows only in Q.
- 1D cases with an open liquid end: the liquid column decelerates; give the open end the matching pressure (drivers/evap_1d/RESULTS.md Section 7) or the interface oscillates.
- Uncommitted: gas_over_liq_drop (simulation.f90, plot_Sh.py, plot_NuRe.py, plot_still.py), stefan/plot_stefan.py, drop_vap/plot_d2.py.
- Monitors are written with 6 digits: never difference TL mean, liquid energy or p_I from them; use the field outputs.
- Figures piling up at the end of the PDF: look for "Float too large" in main.log.
- Stefan: nx 16 and 128 done to 5 ms; nx 32 only to 1.5 ms and without field output, so plot_stefan.py stops on it (use `16 128`); nx 64 not run. One `input`, edited per grid (Max dt: 16 8e-8, 32 4e-8, 64 2e-8, 128 7.5e-9); a rerun overwrites. KEEP `Cavitation pressure threshold` -1e30 and `Condensation temperature tolerance` 1e30 (the case must not nucleate; same in drop_vap).
- Cell crossing (open): nx128 fails in bursts when the interface crosses a cell face (history, "Moved in session 31").
- drop_vap: `Relaxation type : pTg` = old local relaxation, give it a `Run label` or it overwrites the coupled run. Checkpoint 2.22350E-04 cannot be restarted, use 2.00003E-04.
- II-face fix: each interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner), vapor faces the same. Use N_sub 1. The heat-only runs (`_cf`) were made before it.
- The input file path is cut at 64 characters.

### Settled, do not reopen (full list: history, "Session 29")
Stiffness V6; Fourier and Fick (in Y_v) face laws; C off = closed forms, C on = implicit cell step with one unknown m_g'; M local and instantaneous; complete condensation stops at m_g = 0, complete evaporation at m_l = 0 (pure gas always accepted); owners of the gas faces = smaller C_v,g; receiver cap with C on plus m_g,min'; Upsilon_C from one scalar equation at the plane.

### For the user to decide (later)
- Start from dry hot gas: s_v frozen at the seeded state makes the first steps evaporate too little.
- Fix of the lost area in drop_vap.

### Open (later): full list in history, "Moved 2026-12-22 (evening)"
r_C or r_T large, and C off (not done); T_g bound of a vapor receiver; extreme states without an accepted step; Stefan flow with air; root uniqueness; vf_sol in double precision (needed for the C-off runs); eos_relax `make coupled` (e) FAIL; Section 9.9 outlook is superseded by Section 11; document clean-up items.

## Files
Full map: FILES.md. Most used: main.tex, notation.tex (macros only here), ref.bib, sections/, figures/, drivers/<topic>/, CODE_NOTES.md (code facts), refs/ (advisor's note, the ONLY source from him; never draft questions to him).

## Notation rules (user)
- 2026-12-18: Chase's notation wins (map: history, START HERE block retired 2026-12-18 (session 5)), except rates r_M,r_T,r_C (user; was 𝓡_*), E_k specific total energy, U
  internal energy; θ/μ̂_I gone with d_C=[−v_l,−e_l,−1].
- Otherwise coupled_finite_rate.tex notation: bold F̂ (never Φ), μ̂ (never g), x̃_l with dx_l = D dx̃_l, F̃ = C F̂,
  matrix R, stiffness 𝒦 (3×3), Schur 𝒮, differences liquid minus gas.
- No new symbols without the user; every new symbol must be defined accurately in the tex where it first appears.
  Rejected symbols: φ (clashes with mixture ϕ), Z (clashes with Z_k, impedance), η (B3; user chose r_k for rates 2026-12-18). W confirmed (B2b).

## Standing decisions
- Detail (B1 to B4, S14 to S20): history, "Moved 2026-12-22 (session 21)". In short: coupled unsplit scheme; exponential step for C off, implicit cell step for C on (S16);
  finite M uses a start-state p_I, never p*; N_sub equal sub-steps, input, default 1.

## Working method
- Agent ladder: ~/.claude/CLAUDE.md.
- Build in a scratch copy, never in the folder: cp -R ~/Desktop/relaxation_framework <scratch>/build; pdflatex → bibtex →
  pdflatex ×2; grep main.log for 'undefined' and '^!', main.blg for errors; copy main.pdf back.
- Citing needs an extract plus a check of the quoted sentence in the PDF; Zotero helper and fetching papers: history, last block.
- No repo edits unless the user says so, no commits; do not edit the AIAA SciTech paper. Doc/handoff updates only when the user says.
