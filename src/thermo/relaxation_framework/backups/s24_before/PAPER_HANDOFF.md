# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-22, end of session 23.

## START HERE (2026-12-22, after session 23)
**CHAT RULE (user, 2026-12-22): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (uncommitted) and connected to examples/stefan.
**NOW (user, end of session 23): derive the fix of the interfacial-interfacial (II) heat faces, then run the Stefan problem with the fix.**
Working mode: no commits, no edits of the user's inputs (copies only).

### THE DEFECT TO FIX
- Flat interface, uniform in y: the coupled step makes an alternating pattern in y. nx 50, 0.4 mm start: P and T_g of neighbouring columns differ by 5 Pa and 0.03 K already within step 1 (third sub-iteration) from a uniform start; VF differs by 0.07 between neighbours after 0.074 ms, 0.10 after 0.094 ms.
- Verified: gone (2e-11) when the II faces are closed; absent (3e-13) with the old pTg relaxation at ny 4. Not the vapor faces (Le 1e12: same), not N_sub (8: same), not unconverged sub-iterations (trace: converged).
  Weaker at small dt and at eps 1. Numbers: drivers/stefan/results_smoke.txt.
- Cause (hypothesis, read from the code, not measured): the owner of an II face exchanges H*(T_nb^0 - <T_own>), its own temperature implicit, the neighbour's at the start.
  When T_g changes during the step (heat from the pure gas cell), two equal cells still exchange heat. With one owned and one received face per direction this cancels, but the owner is the cell
  with the smaller C_v, so a round-off difference makes every second cell own both its y faces. Sign agrees: the higher-VF column (less gas) is colder and evaporates less, which widens the difference.
- First check: print T_g^0, <T_g> and the face heats of two columns for one step and compare with this expression.
- Requirement on the fix: equal cells exchange exactly zero heat, for any change of T during the step; conservation, bounds (cf_beta, cf_Hrec) and stiff faces kept; C on and C off.
- Already rejected: II faces explicit in both cells with the cap min(C)/(2 dim) (thermal_rate.tex, end of the cap paragraph before "Lag of the receivers": cap bound on 39 of 117 gas faces, 25 % of their heat held back, Nu -5.0 % instead of -3.4 %).
- Candidate (hypothesis): the neighbour enters with a predicted end temperature, from its own step with the II faces closed, in place of T_nb^0. C on (implicit cell step): equal cells then give zero exactly.
  C off (exponential step): the mean <T> enters, zero not automatic, to be derived. Cost: a second cell step where II faces exist. The same lag may be the owner/receiver error noted for the still drop (-2.56 % against -2.06 %).
- Check whether the vapor faces (Y_v' against Y_v^0 of the neighbour, vf_dm) have the same defect with air present; Y_v = 1 cannot show it.
- Where: coupled_faces.tex sec_cf_faces (cf_rate), sec_cf_step (cf_dQ), sec_cf_cap (cf_beta, cf_Hrec); thermal_rate.tex sec_tr_heat (tr_receive, tr_H_II, "Lag of the receivers").
  Code: src/amrmpsolvers/interface_heat_rate.f90, pass_interfacial (Tj, TB, l. 482-490), receive_II (l. 547-567), gather_faces (l. 760-803).
- Acceptance: the smoke test (input_nx50_cfm to 0.834 ms) uniform in y to round-off; eos_relax `make coupled` unchanged; the still drop (Re 0 octant) no worse. Repo edit of the shared module only after the user's go on the derivation.

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT); the pure gas is ALWAYS accepted. A sub-step that loses a phase ends the sequence; the one-phase rest covers the WHOLE step.
- (s19) B_v symbols, owners of the gas faces (smaller C_v,g), one h^B per cell, harmonic mean of rho_g D_v.
- (s20) Receiver with C on: vfc_reccap plus lower bound m_g,min' (vfc_rec, vfc_recsub); acts as a smaller Upsilon_C. Cells in the range vfc_condlim receive no vapor faces.
- (s20) Upsilon_C from one scalar equation for mdot_I at the plane (cr_FCm to cr_UC). sbar_v - s_l must be the tex definition (h_v - mu_v)/T_g - s_l.
- (s21, user "go") Small-force limit of Upsilon_C with R_v T_I; refused complete condensation: N_sub doubled, at most 16 times the input, then failure; vfc_condlim as a sharp test V_g^0/V <= (p_l^0-p_j)/K_s,l.

### Done in session 23 (examples/stefan, uncommitted)
- src/simulation.f90: keys `Mass step` (default false, then bit-identical to before), `Accommodation coefficient`, `Coupled sub-steps`, `Lewis number`; cubic cells for ny > 1; monitor massstep_<case>.
- New copies input_nx50_cfm, input_nx100_cfm, input_nx200_cfm (start 0.4 mm, Max time 1.5 ms). input unchanged.
- Time stepping: same loop as amrcomp_impact. The dt of 1e-6 s planned before is never reached (CFL limit 3.0e-8, 1.4e-8, 3.5e-9 s); the copies use 2.5e-8, 1.25e-8, 3.125e-9 s.
- Decided by the user: V6 row C stays OUT of the local step.
- Smoke tests: 0 failed cells, mass, vapor and energy closed to round-off.
- Session 22 detail (class, solver, example, checks): history, "Moved 2026-12-22 (session 23)".

### NEXT: Stefan runs, after the fix
- eps 1.999, not 1: the exact solution has the interface at T_sat; at eps 1 the kinetic resistance is 1.74e-4 m2K/W, 43 % of delta/k at 0.4 mm. A run at eps 1 needs its own reference.
- The coded exact solution has constant rho_v. With rho_v*T constant the front lies 0.25 % further and the evaporated mass is 0.25 % lower (drivers/stefan/stefan_ref.py): compare with that as well.
- The liquid column has inertia: x runs ahead by about 0.1 % in the first 0.1 ms (old pTg run too).
- To 1.5 ms (0.40 to 0.54 mm): about 3 min (nx50, 2 ranks), 7 min (nx100, 4 ranks), 28 min (nx200, 7 ranks), before the cost of the fix.
  ASK THE USER: nx200 about 28 min in the background, or all three only to 1.06 ms (nx200 then takes 10 min, but the front crosses only 2 cells of nx50). Not answered yet; the standing rule is no background runs.
- Build and run in a scratch copy (make NGA_HOME=...; delete the .o of a patched file, cp -R makes copied objects look newer). Compare x(t), T(x), wall heat; plots in nga2paper style. Then STOP and show the user before the d^2 drop.
- After that: r_C or r_T large, C off, then the d^2 drop (set-up B in history, same block).

### FOR THE USER TO DECIDE (later)
- Start from dry hot gas: s_v frozen at the seeded state makes the first steps evaporate too little (history, same block, item 2).

### Open (later)
- T_g of a receiver that gives vapor to a much hotter owner is not bounded (sec_vf_open 2; 300 K vapor against air above 1130 K). Treat with the receiver lag (<T_k>, end values with C on).
- 938 of 20000 extreme random states have no accepted step (gas reaches T_g'<=0 while still condensing or evaporating).
- cr_block is first order in T_g - T_l: over liquid at 350 K the mass flux is 41 % low at T_g = 600 K, 73 % at 900 K (hot-gas impact).
- Stefan flow of cr_dif untested against a resolved layer with air; its effect on Upsilon_g and on the layer thicknesses is not modeled.
- Uniqueness of the roots of vfc_root (varying temperatures) and vfc_evaproot (hypotheses).
- vf_sol (C off with B_v) in double precision: cancellation for x_3 near an eigenvalue, stiff eigenvalues. Needed for the C-off runs with vapor faces.
- Thermal side: Re1000_cpd25_mod_cf vs _mod_imp, Re0_cpd25_res_cf, cf vs implicit; eos_relax `make coupled` (e) FAIL.
- Document: verification.tex d_C, app_phase.tex, intro/abstract/conclusions, nomenclature (+ sec_vf_C symbols); sec_cf_open 4 and sec_cr_open 7 still call the vapor faces
  underived (now sec_vf); Xi, J, L_Xi, S_Xi, J^B were not put to the user; Tables 4 to 11 and Figures 1 to 4 float to the last pages.

## Files (all in ~/Desktop/relaxation_framework/)
- main.tex (elsarticle, \input of sections), notation.tex (macros: \Fhat \Ftil \xl \xtl \muh \Kc \Sc; add
  macros here only), ref.bib, main.pdf (last build).
- sections/: nomenclature, intro, transport, thermo, stiffness, maxent, coupled, algorithm, verification, thermal_rate, app_nasg,
  coupled_faces, chemical_rate, vapor_faces, app_nucleation, app_phase, app_rates (drafts, all \input); conclusions (stub).
  RESTRUCTURE_PLAN.md (session 4 map), backups/.
- notation_table.md: Table A = coupled-note symbols, Table B = old max-ent symbols → coupled equivalent. Where it
  differs from the decisions below, the decisions win.
- Literature extracts: ~/Desktop/lit_extracts/<Author><Year>_<id>.md.
- drivers/ (coupled scheme + verification logs; drivers/coupled_faces = session 7 driver, build in a scratch dir), CODE_NOTES.md (code facts), C1_LABEL_MAP.md (old→new tex labels, for repo pointers).
- drivers/thermal_rate/ (s1_checks, s2_drivers, s3_drivers: the thermal_rate.tex drivers, copied 2026-12-21).
- drivers/chemical_rate/ (cr1, cr2, cr2b, cr2c: slab; cr3: modeled layers vs similarity solutions; cr4: slab and layers with the s20 Upsilon_C, own run folder; Python).
- drivers/vapor_faces/: vf1, vf2 (Fortran FD checks), vfc_gas/ (Python references: pg, dbl, cmp, evap, evap3, capC, seq, ups, film, seed; notes T8 to T10); older folders: history, "Moved 2026-12-22 (session 21)".
- drivers/vapor_faces/vfc_f90/ (s21, Fortran driver of the one-cell step with C on; `make -f Makefile run BUILD=<scratch>`).
- drivers/vapor_faces/: also vfc_f90/test_class_C.f90 (class vs driver, `make -f Makefile_class run|check|fast`), solver_checks/, rowC_local/ (s22).
- drivers/stefan/ (s23): results_smoke.txt, noII.patch, trace_subit.patch, chk_y_uniformity.py, stefan_ref.py.
- drivers/nonlocal_M/chk_M.py (s17, M with the faces); sections/nonlocal_mechanical_relaxation.tex = the user's note on non-local M (not \input).
- refs/: heat_flux_note.pdf (advisor's note, the ONLY source from him) + advisor_note_extract.md; refs/old_film_closure/
  (local_rates_old, rate_closure tex/pdf: our failed film closures, phi(K) table cited in amrmpcomp l.3741).
- ~/Desktop/local_rates RETIRED 2026-12-21; the user deletes it.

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
- Agent ladder (~/.claude/CLAUDE.md): lead (Opus) derives, decides and writes; driver-dev (Sonnet, high) for
  Fortran drivers; paper-reader (Sonnet, high) for any new paper; runner (Haiku, medium) for builds/runs.
- Build in a scratch copy, never in the folder: cp -R ~/Desktop/relaxation_framework <scratch>/build; pdflatex → bibtex →
  pdflatex ×2; grep main.log for 'undefined' and '^!', main.blg for errors; copy main.pdf back.
- Zotero helper: ~/.claude/skills/introduction-writing/scripts/zotero_find.py (fresh --scratch dir per call). Citing
  needs an extract plus a check of the quoted sentence in the PDF text. Papers not in Zotero: fetch via web-fetch,
  copy the PDF to its own scratch folder, pdftotext, then paper-reader.
- No repo edits unless the user says so, no commits; do not edit the AIAA SciTech paper. Doc/handoff updates only when the user says.
