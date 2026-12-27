# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-26 (session 38).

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
- **4. NEXT STEP, START HERE: impact case in 3D with the gas supply step. Built and run in scratch (session 38)**, 15 steps at 12.8 cells/D: drivers/impact_3d (RESULTS.md, patch against the ported tree, inputs, monitors). Left: (a) the user's word to put the patch into the repository; it also removes a 100 to 5000 K window in plane_state that made the nonlinear plane fail in the dimensionless impact case; (b) **negative Y_v from the supply correction** (-2.4e-4, creates vapor at 7 to 70 % of the evaporation per step), a modeling decision, no clipping; (c) a longer run. Re 3e5 at 50 to 100 cells/D is outside the resolved range (expected, see SCOPE).
- Optional, hours, ASK: 25-cell run at Re 1000 with profile conduction (the present reference 17.50 is without the correction).
- **Accepted results, 10 cells/D, Sh at 12 to 14 D/U:** Re 100 6.56 (-1.2 % to 6.64), Re 1000 18.04 (+3.1 % to 17.50, -0.7 % to 18.16). Curved layer 6.89 and 18.49 (+5.7 %, FAIL). Table: end of solver_copy/RESULTS.md.
- Hot-gas plane and coupled step in the 2D impact case: done and tested in scratch (drivers/hot_plane, drivers/impact_coupled/RESULTS.md), part of drivers/merged_solver.
- Details of session 36: history, "Moved in session 37".
- **Waiting for the user:** read the new text of the document; review and commit the port; the impact_3d patch; what to do about the negative Y_v.
**CHAT RULE (user): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
**REFERENCE RULE (user, 2026-12-24): the regular conventional reference solution is ALWAYS shown. A modified one (EOS density, variable density, T_sat(p_I), ...) comes ON TOP of it, never instead of it: in figures, tables, printed errors and text.**
**No results of the advisor in the tex** (numbers, curves, "he reports"); citing his method (HeatFluxNote2026) is fine.

Goal (user, option 2): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (committed by the user, 9bd543f0) and runs in examples/stefan, drop_vap and gas_over_liq_drop. Working mode: no commits by Claude; the user runs the long cases or approves each background run; tests only as short foreground runs in a scratch copy.

### State in one paragraph
Resolved mode: close to validated (still drop -2.24 / -0.16 % at 10 / 25 cells per diameter; Stefan within 0.06 % of the reference with the liquid inertia; d^2 within 0.6 % in time of the EOS-density model, one grid). Modeled mode: first resolved/modeled pairs done, the model works at 10 cells/D: Sh +20 % at Re 1000 (13.4 -> 16.1), +86 % at Re 10^4 (28.1 -> 52.3). In the repository NOT yet accurate: at Re 1000 Sh stays 11 % below the 25-cell run (solver copy with the supply step: 0.9 %); at Re 10^4 one mesh only, Sh agrees with Ranz-Marshall and Nu with Whitaker. The repository is not ready for the Mach 5 impact (block linear in T_g - T_l, split-remix); the merged scratch solver has both replaced.

### NOW: heat and vapor supply of the interfacial cells at 10 cells/D, Claude decides alone
User, 2026-12-24: "you're on your own on this": take the modeling decisions and log them here. Also allowed: modeled heat and vapor fluxes on the faces of the interfacial cells, **in a scratch copy of the solver only**. Not lifted: no commits, no edits of the `input` files, no background runs without asking, no main-document change before the results are in.
All results: drivers/gas_supply/{oblique,modflux,dropfit,missflow,newcases,lowgas,excess,bounded,solver_copy}/RESULTS.md, drivers/gas_velocity/RESULTS.md.
- **Method:** design/modeled_face_flux.pdf. Corrected mass flux from one potential value per mesh edge (continuity exact in every cell; a reference state cannot replace it), return flow 2 to 4 cells from the interface; convected value from the Leveque profile.
- Leveque distance and laminar fit: user's choice, 2026-12-25. The repository still has the exponential profile and the erf fit until the port.
- Always check T_g and p_g of the WHOLE field (`_simulation` monitor), not the supply monitor.
- Superseded: the runs with two-point conduction (Re 100 -8.6 %, FAIL) and the curved layer. History, "Moved in session 37" and "Moved 2026-12-25".
- Later: front 60 deg too dry; cold cells with almost no gas (Re 10^4: 107 steps, to 160 K); Stefan check (the step refuses periodic directions and the example does not call it).
- Rebuild of the solver copy: solver_copy/RESULTS.md, Session 32 block; inputs and checkpoints in solver_copy/runs/{Re100,Re10000,full_lev_fixed,ref25_lev}.

### After that, in this order
2. One own resolved reference at Re 1000 (50 cells/D or more, Mac Studio): the correlations differ by 4 to 12 %, so a match within 3 % with one of them proves nothing. At Re 10^4 a 25-cell modeled run.
3. Nu/Sh = 1.16 in the modeled Re 10^4 run (1.05 to 1.06 in the correlations): the drop still warms, cause unknown (viscous heating not checked).
4. drop_vap 24+2 (est. 4.5 h) for a second grid; then decide on the lost area (18 % low, enters every conductance; AREA_LOSS.md). I would fix it before using the modeled layer at strong evaporation.
5. (Hot gas plane: done, see RESUME HERE.)
6. Stefan: order of accuracy once nx 32 (to 5 ms) and nx 64 are run by the user. The remaining offset (up to -0.7 um, not decreasing with the mesh) is not explained.
7. A case with fast recession at a real density ratio, then amrcomp_impact in 3D. The document is 191 pages; a natural split is A = Sections 2 to 8, B = Sections 9 to 14.

### Facts to know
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
- lr_fit is wrong on concave interfaces (kappa<0): heat_rate_tools.f90 l.199-200, `abs(Rc)` must be `Rc` in s1 and s2. Exact flow with a=0.20 gives 0.145. Not corrected in the repository.
- Merge interfacial_faces.tex into the document (it describes what the code does now), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.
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
