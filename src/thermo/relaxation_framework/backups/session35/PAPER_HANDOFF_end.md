# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-25 (after session 35).

## START HERE (2026-12-25, session 35)
**CHAT RULE (user): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
**REFERENCE RULE (user, 2026-12-24): the regular conventional reference solution is ALWAYS shown. A modified one (EOS density, variable density, T_sat(p_I), ...) comes ON TOP of it, never instead of it: in figures, tables, printed errors and text.**
**No results of the advisor in the tex** (numbers, curves, "he reports"); citing his method (HeatFluxNote2026) is fine.

Goal (user, option 2): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (committed by the user, 9bd543f0) and runs in examples/stefan, drop_vap and gas_over_liq_drop. Working mode: no commits by Claude; the user runs the long cases or approves each background run; tests only as short foreground runs in a scratch copy.

### State in one paragraph
Resolved mode: close to validated (still drop -2.24 / -0.16 % at 10 / 25 cells per diameter; Stefan within 0.06 % of the reference with the liquid inertia; d^2 within 0.6 % in time of the EOS-density model, one grid). Modeled mode: first resolved/modeled pairs done, the model works at 10 cells/D: Sh +20 % at Re 1000 (13.4 -> 16.1), +86 % at Re 10^4 (28.1 -> 52.3). In the repository NOT yet accurate: at Re 1000 Sh stays 11 % below the 25-cell run (solver copy with the supply step: 0.9 %); at Re 10^4 one mesh only, Sh agrees with Ranz-Marshall and Nu with Whitaker. Not ready for the Mach 5 impact: the T-C block is linear in T_g - T_l (mass flux 73 % low at 350/900 K; gas behind the shock near 1800 K), and amrcomp_impact still uses split-remix.

### NOW: heat and vapor supply of the interfacial cells at 10 cells/D, Claude decides alone
User, 2026-12-24: "you're on your own on this": take the modeling decisions and log them here. Also allowed: modeled heat and vapor fluxes on the faces of the interfacial cells, **in a scratch copy of the solver only**. Not lifted: no commits, no edits of the `input` files, no background runs without asking, no main-document change before the results are in.
All results: drivers/gas_supply/{oblique,modflux,dropfit,missflow,newcases,lowgas,excess,bounded,solver_copy}/RESULTS.md, drivers/gas_velocity/RESULTS.md.
- **Problem:** the gas next to the drop is too slow (interfacial cells 0.20 to 0.39 of the speed), and the convected face value is too high on oblique meshes. Opposite signs: Sh may partly be a cancellation [hypothesis]. Option C (design/gas_supply.pdf) failed and is stopped.
- **Method:** design/modeled_face_flux.pdf. Corrected mass flux from one potential value per mesh edge (continuity exact in every cell; a reference state cannot replace it), return flow 2 to 4 cells from the interface; convected value from the Leveque profile.
- **Missing flow, derived and checked (session 32):** design/missing_flow.pdf, drivers/gas_supply/missflow/RESULTS.md. Edge value = flux of the solver's gas fluxes through the strip hanging from the edge along the normal down to the liquid; one smooth normal per node. Exact in 3D and local, no erf, no fit; equals the 2D stream function to 1e-15. Needs `Vx,Vy,Vz` (component 2) with 5 ghost layers. Only the outer-flow fit is left as an error source.
- **Low-gas cells:** design/low_gas.pdf. A cell that gives more gas in a step than it holds passes on its end value, on ALL its outflow faces (session 33; traced on cell (30,2,2)). The drop impact also needs eq. (cap) in the exchange step.
- **Face value that stays in range (session 33):** design/bounded_value.pdf. The cell value and the gas sampled at 2.5 to 3.5 dx fix the layer thickness; no new extremum, no clipping. One test on new cases passed (9.0 %, largest scalar 1.0004), but with profile conduction.
- **Prototype:** drivers/gas_supply/solver_copy/RESULTS.md. Both failures cured over 200 steps at Re 1000; still drop +0.03 %. Settings: `Face layer : cell`, `Profile conduction : false`.
- **Decided (Claude, session 33): profile conduction off**, it changes the still drop by 6 %. Price: with two-point conduction the 2D plate at Re 100 has 14.6 % (limit 12; 14.2 % with the old value); front and side 6.0 %.
- **Same-time run at Re 1000, exponential distance (session 34): FAIL.** Sh 20.40 at 12 to 14 D/U against 18.16: +12.3 % (limit 5). Without the step 16.12 (-11 %).
- **Why (measured, solver_copy/RESULTS.md):** the conductance of the plane is too high. At the same gas the exponential distance gives 23 % more evaporation than Leveque, the erf fit 5 % more than the laminar one. Before, the starved gas hid it (driving difference 0.83 of the 25-cell run, now 0.96). The old -11 % was a cancellation. The supply is not the main cause; the front cap (0 to 30 deg, 9 % of the evaporation) is too dry, cause open.
- Long runs (20 to 26 D/U, no reference at that time): 18.8 exponential, 16.2 Leveque + laminar.
- **User, 2026-12-25: Leveque distance with the laminar fit.** Same-time run: Sh 17.23, -5.1 % (limit 5), a miss by a hair, and not valid: pressure bursts.
- **Bursts in both same-time runs (session 34):** up to 1972 K and 13.5 bar, about 20 per run; none without the step. Traced: the face value MsY/Ms of a swept volume with gas of both sides is 0/0. Fixed in solver_copy/gas_supply.f90: the whole corrected flux carries the value of the cell it comes from. 580 steps over both windows clean, still drop unchanged (0.015 %), evaporation within 0.06 %. Lesson: check T_g and p_g of the WHOLE field (`_simulation` monitor), not the supply monitor.
- **Re 1000 ACCEPTED (2026-12-25), Leveque + laminar, fixed code:** Sh 17.34 at 12 to 14 D/U: -4.5 % to 18.16 (limit 5), -0.9 % to the new 25-cell run with the same settings (17.50, which replaces 18.16 as like-for-like reference). No bursts. Caveat: by angle the gas is still too dry over the front 60 deg (driving difference 19 to 24 % too high there, balanced elsewhere), so part of the agreement may be a cancellation.
- **Re 100 FAILS (2026-12-25): Sh 6.07 against 6.64, -8.6 % (limit 5).** Re 10^4: 51.0 against Ranz-Marshall 52.6 (-3.0 %, a check only). No bursts. Why, partly found (solver_copy/RESULTS.md, top): no layer setting explains it; without the step it is as low (6.11); at Re 100 the step REDUCES the vapor carried off by the gas flow (Sh units 2.02 -> 0.69; at Re 1000 it raises it, 9.17 -> 12.66), because its face values are nearly equal on inflow and outflow. The thick-layer explanation is REFUTED (2D test with exact reference, drivers/gas_supply/thick/RESULTS.md): at dx/ell 0.35 to 1 the step is closer to the exact flux than the solver. So the failure comes from something the 2D test leaves out. Next candidate [hypothesis]: curvature; the solver's ell is a flat-layer formula, without the Sh = 2 of still gas.
- **NEXT STEP:** (1) Curvature: write the rule first, then a small test with an exact or finely resolved reference on a sphere with flow (axisymmetric, dx/R = 0.2, layer 1 to 2 cells), step parts switched one at a time as in thick/thick.py. Only if it is confirmed, derive ell, face values and conduction with curvature; it must give Sh = 2 without flow. Profile conduction nearly closes the gap at Re 100 (+8.4 %) but shifts the still drop by 6 %; its flat profile on a sphere may be the same cause. (2) Then repeat still drop, Re 100 and Re 1000 (ask before background runs). (3) Front 60 deg too dry. (4) Cold cells with almost no gas (Re 10^4: 107 steps, to 160 K). (5) Stefan check: the step refuses periodic directions and the example does not call it.
- Rebuild: scratch mirror as in solver_copy/RESULTS.md (Session 32 block); inputs in solver_copy/runs/full_lev_fixed and runs/ref25_lev.
- The repository still has the exponential distance and the erf fit; the choice is only in the solver copy so far.

### After that, in this order
2. One own resolved reference at Re 1000 (50 cells/D or more, Mac Studio): the correlations differ by 4 to 12 %, so a match within 3 % with one of them proves nothing. At Re 10^4 a 25-cell modeled run.
3. Nu/Sh = 1.16 in the modeled Re 10^4 run (1.05 to 1.06 in the correlations): the drop still warms, cause unknown (viscous heating not checked).
4. drop_vap 24+2 (est. 4.5 h) for a second grid; then decide on the lost area (18 % low, enters every conductance; AREA_LOSS.md). I would fix it before using the modeled layer at strong evaporation.
5. Hot gas: replace the linearized plane by one scalar solve for T_I, mdot_I and both heats, rates as secants; check that C R stays symmetric PSD. Test states: 350/600 and 350/900 K of drivers/vapor_faces/vfc_gas/film.py.
6. Stefan: order of accuracy once nx 32 (to 5 ms) and nx 64 are run by the user. The remaining offset (up to -0.7 um, not decreasing with the mesh) is not explained.
7. A case with fast recession at a real density ratio, then the port to amrcomp_impact. The document is 181 pages; a natural split is A = Sections 2 to 8, B = Sections 9 to 13.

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
r_C or r_T large, and C off (not done); T_g bound of a vapor receiver; extreme states without an accepted step; Stefan flow with air; root uniqueness; vf_sol in double precision (needed for the C-off runs); eos_relax `make coupled` (e) FAIL; conclusions and abstract are stubs; Section 9.9 outlook is superseded by Section 11; document clean-up items.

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
