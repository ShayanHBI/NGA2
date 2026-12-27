# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-24 (after session 31).

## START HERE (2026-12-24, session 31)
**CHAT RULE (user): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
**REFERENCE RULE (user, 2026-12-24): the regular conventional reference solution is ALWAYS shown. A modified one (EOS density, variable density, T_sat(p_I), ...) comes ON TOP of it, never instead of it: in figures, tables, printed errors and text.**
**No results of the advisor in the tex** (numbers, curves, "he reports"); citing his method (HeatFluxNote2026) is fine.

Goal (user, option 2): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (committed by the user, 9bd543f0) and runs in examples/stefan, drop_vap and gas_over_liq_drop. Working mode: no commits by Claude; the user runs the long cases or approves each background run; tests only as short foreground runs in a scratch copy.

### State in one paragraph
Resolved mode: close to validated (still drop -2.24 / -0.16 % at 10 / 25 cells per diameter; Stefan within 0.06 % of the reference with the liquid inertia; d^2 within 0.6 % in time of the EOS-density model, one grid). Modeled mode: first resolved/modeled pairs done, the model works at 10 cells/D: Sh +20 % at Re 1000 (13.4 -> 16.1), +86 % at Re 10^4 (28.1 -> 52.3), no flow-fit fallback. NOT yet accurate: at Re 1000 Sh stays 11 % below the 25-cell run (57 % of the gap closed); at Re 10^4 one mesh only, Sh agrees with Ranz-Marshall and Nu with Whitaker. Not ready for the Mach 5 impact: the T-C block is linear in T_g - T_l (mass flux 73 % low at 350/900 K; gas behind the shock near 1800 K), and amrcomp_impact still uses split-remix.

### NOW: gas supply of the interfacial cells: option C FAILED its test, Claude decides alone
User, 2026-12-24: "i don't have the time to contribute. you're on your own on this." So: take the modeling decisions and log them here. Not lifted: no commits, never edit his `input` files, no background runs without asking (approved: only the three stream runs), solver changes first in a scratch copy, no main-document change before the results are in.
- **Problem:** at 10 cells/D the gas next to the drop is too slow (interfacial cells 0.20 to 0.39 of the speed, first gas cells 0.64 to 0.87); too little fresh gas arrives. drivers/gas_velocity/RESULTS.md.
- **2D oblique test, done (session 31):** drivers/gas_supply/oblique/RESULTS.md. 8 mesh angles, Re 100, 1000, 10^4. C (design/gas_supply.pdf) works on an aligned mesh (-2 to +1 %, front) but is 26 to 35 % low at 45 deg on the front and up to 71 % high along the plate (criterion 10 %), exact missing supply included. **C stopped; the recommendation in design/gas_supply.pdf is superseded** (PDF not changed).
- **Second finding:** with the exact gas velocity the flux is still up to 34 % (side) and 77 % (plate) too high on oblique meshes, so A, or B with the present convected values, fails too. Only the convected face value causes it: exact on all faces, <= 2.6 % at all angles; exact only on the faces of the interfacial cells, <= 12 %. Opposite sign to the slow-gas error: the present Sh may partly be a cancellation [hypothesis].
- **NEXT STEP (derive first, then the same 2D script):** B with the layer profile: on the faces of the interfacial cells the convected flux of heat and vapor is the integral of u_mod*theta over the wetted face, theta = the Leveque profile that gives d_eff, u_mod = main eqs. (186), (192) with the profile of eq. (5) of the note. To settle: (1) a uniform gas must stay uniform although u_mod is not the solver's velocity (idea: flux of the difference from a reference state); (2) conservation, also on faces between two interfacial cells; (3) the bounds. Then test with the fitted u_s, a and the gas slowed (the 12 % above has the exact velocity in the pure gas). Accept below 12 % at all angles (what exact fluxes on these faces give); otherwise stop repairing the supply at 10 cells/D and state the resolution limit in Section 13.
- **Needs the user's yes before any solver prototype:** this replaces transport fluxes at the interface by modeled ones (he rejects manipulated fluxes).
- **If it passes:** evaporation outflow mdot_I/rho_g in the model velocity; scratch copy of the solver (make NGA_HOME=<mirror>): resolved layer identical, still drop and Stefan change below 0.1 %; stream drop, modeled layer, 10 cells/D, Re 100, 1000, 10^4 (17 to 21 min each). Accept if Sh at Re 1000 is within 5 % of 18.16 and Re 100 not worse than now.
- **Profile:** Leveque is the accurate one, but alone it lowers Sh; the exponential one stays in the code for now (user). drivers/profile_shape/RESULTS.md.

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
- Figures sit where they are cited; if they pile up at the end again, look for "Float too large" in main.log.
- Stefan: nx 16 and 128 done to 5 ms; nx 32 only to 1.5 ms and without field output, so plot_stefan.py stops on it (use `16 128`); nx 64 not run. One `input`, edited per grid (Max dt: 16 8e-8, 32 4e-8, 64 2e-8, 128 7.5e-9); a rerun overwrites. KEEP `Cavitation pressure threshold` -1e30 and `Condensation temperature tolerance` 1e30 (the case must not nucleate; same in drop_vap).
- Cell crossing (open): nx128 has 62 crossings to 5 ms; all 496 failed cells come in 14 bursts near a cell face, the columns separate and the evaporated mass dips 8 to 9 % at the first one. Checks: drivers/stefan/chk_crossing_columns.py, chk_crossing_mass.py.
- drop_vap: `Relaxation type : pTg` = old local relaxation, give it a `Run label` or it overwrites the coupled run. Checkpoint 2.22350E-04 cannot be restarted, use 2.00003E-04.
- II-face fix: each interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner), vapor faces the same. Use N_sub 1. The heat-only runs (`_cf`) were made before it.
- The input file path is cut at 64 characters.

### Settled, do not reopen (full list: history, "Session 29")
Stiffness V6; Fourier and Fick (in Y_v) face laws; C off = closed forms, C on = implicit cell step with one unknown m_g'; M local and instantaneous; complete condensation stops at m_g = 0, complete evaporation at m_l = 0 (pure gas always accepted); owners of the gas faces = smaller C_v,g; receiver cap with C on plus m_g,min'; Upsilon_C from one scalar equation at the plane.

### For the user to decide (later)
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
