# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-22, end of session 22.

## START HERE (2026-12-22, after session 22)
**CHAT RULE (user, 2026-12-22): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass. 1(b) and 1(c) are IN THE CODE (uncommitted). Next: validation WITH the user.
Working mode: no background runs, no commits, no edits of the user's inputs; repo edits only on "implement".

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT); the pure gas is ALWAYS accepted. A sub-step that loses a phase ends the sequence; the one-phase rest covers the WHOLE step.
- (s19) B_v symbols, owners of the gas faces (smaller C_v,g), one h^B per cell, harmonic mean of rho_g D_v.
- (s20) Receiver with C on: vfc_reccap plus lower bound m_g,min' (vfc_rec, vfc_recsub); acts as a smaller Upsilon_C. Cells in the range vfc_condlim receive no vapor faces.
- (s20) Upsilon_C from one scalar equation for mdot_I at the plane (cr_FCm to cr_UC). sbar_v - s_l must be the tex definition (h_v - mu_v)/T_g - s_l.
- (s21, user "go") Small-force limit of Upsilon_C with R_v T_I; refused complete condensation: N_sub doubled, at most 16 times the input, then failure; vfc_condlim as a sharp test V_g^0/V <= (p_l^0-p_j)/K_s,l.

### Done in session 22 (NGA2 working tree, three files, uncommitted)
- src/thermo/relax_igmix_max_ent_finite_class.f90: coupled_face_step_C (implicit cell step), face_rec_cap_C, get_UpsilonC, field accom (epsilon).
- src/amrmpsolvers/interface_heat_rate.f90: get_heat_rate(rates=), apply_heat_step(rates=,mstats=) = mass step; needs 2D/3D, vapor+air igmix, unclamped NASG.
- examples/gas_over_liq_drop/src/simulation.f90: keys `Mass step` (default false), `Schmidt number`, `Accommodation coefficient` (1), `Coupled sub-steps` (1); monitor <case>_massstep; label suffix _cfm. No input changed.
- Tex: cr_series with R_v T_I; doubling of N_sub, trial without a state and sharp vfc_condlim added to vapor_faces.tex; main.pdf rebuilt (174 pages, no undefined).
- Verified, class vs 1(a) driver (vfc_f90/test_class_C.f90, results_class_C.txt): same outcome, held and sub-steps on every reference state; 1e-12 met except round-off cases
  (dt x 1e10 without -ffast-math 6e-9; seed 5e-11; H^rec=0 with dt' 1e-9; cap 2.5e-12). 20000 random states: 938 failures (start state returned), mostly alpha_g < 1e-5 with extreme rates; 6 with rates within 100x of nominal.
- Verified, C off: eos_relax `make coupled` identical; solver identical bit for bit without -ffast-math, last digits with it.
- Verified, solver with C on (drivers/vapor_faces/solver_checks: results, inputs, patches): evaporation, complete condensation, held cells, complete evaporation (plane area x1000, artificial),
  0 failed cells, mass and vapor closed to round-off, 1 rank = 3 ranks. No comparison with an exact solution yet: that is the validation.

### Choices made alone (reason)
- Neighbours use the owner's h^B (conservation). Vapor faces only with C on (C-off results unchanged). Failed cell: explicit face heats, vapor faces closed (conservative).
- No plane rate (Upsilon_C=0): implicit step at m_g'=m_g^0. Upsilon_C at the M-restored, seeded state. Y_v^0 and the receiver bound use the state before the seed.
- Air below 16 eps m_g counts as vapor (else pure vapor never condenses completely). Heat for a vanished phase goes to the phase left.
- N_sub doubles also when a sub-step has no solution, not only on refused condensation (failures 1513 -> 938 with the next item).
- Trial at m_g'=0 with T_g'<=0 is no proof of complete condensation: the root next to m_g^0 is sought first.
- Heat receiver weight stays cf_beta with r_T=Ah (hypothesis with C on). Distances floored at 1e-12 dx. `Heat rate : inst` with the mass step dies.

### FOR THE USER TO DECIDE
1. V6 row C in coupled_coefs (local step): NOT adopted, against the plan. Correct (finite differences 1e-8, worst 8e-6), but the local exponential step drops from order 2 to 1 and its error at the finest sub-steps
   grows by 120 to 1050 in the four test cases (case 1: 1.8e-5 -> 1.9e-2). Numbers, driver, patch: drivers/vapor_faces/rowC_local/. Proposal: keep the exact Jacobian there; the non-local step uses V6 anyway.
2. Start from dry hot gas: s_v frozen at the seeded state makes the first steps evaporate too little (900 K gas: steps 2 and 3 differ by 15 to 20 % between N_sub 1 and 4, 3 % at step 10). Vanishes once Y_v is near its film value.
   Same origin as the first-order limit of cr_block below. Not changed: it would change the derivation.

### NEXT: validation, proposed set-up (not started)
A. Stefan problem, examples/stefan (its own fictitious pair, T_sat 500 K, wall +5 K, k_l=0, exact solution already coded). Needs: the call of get_heat_rate/apply_heat_step in place of its local pTg relaxation, input copies with
   Base ny 4 (the mass step dies in 1D). Runs: nx 50, 100, 200; Y_v=1. Errors of x(t), T(x), wall heat. dt 1e-6 s, 5000 steps: est. 1 to 10 min each on 4 ranks (from 9e4 cell steps/s; to be probed).
   Then the same with r_C or r_T large (instantaneous limit) and with C off (pure conduction).
B. d^2 drop, examples/drop_vap (fictitious fast pair, reference model with air, Y_v(r), T(r), R(t); 24+2 run of the pTg relaxation exists for comparison). Same hook. Runs: 16+2, then 24+2 from the reference start.
   The old 24+2 took 10480 steps, 2.4 h (sum of its timers); 32+3 about 34 h on 8 ranks: only if the user wants it. Both exceed the 10 min limit: user's go needed.
C. gas_over_liq_drop with `Mass step`: its inputs have p_sat(373 K) = 57 Pa. Use the Le Metayer & Saurel 2016 pair (solver_checks/input_evap_cold; p_sat 2.8 kPa at 293 K, 119 kPa at 373 K).
   A d^2 run there is too long (est. 8e5 steps for 20 % of d^2 at D = 1 mm), so it serves for flux checks only.
Order: A, then B. Skill: /modeling-development loads only when the user types it at the start of a message.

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
