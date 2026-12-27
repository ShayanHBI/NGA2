# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-22, end of session 20.

## START HERE (2026-12-22, session 21)
Read this block, then vapor_faces.tex sec_vf_C (vfc_comp to vfc_recsub) and chemical_rate.tex sec_cr_mass. Session 20 block: history, "retired 2026-12-22 (session 20)".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass.
User's instruction (s16): derivation and a clean algorithm; at most a quick check on a few states, no random-draw campaigns; a few benchmarks AFTER the method is written.

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (user, s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (user, s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (user, s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT); the pure gas is ALWAYS accepted. A sub-step that loses a phase ends the sequence; the one-phase rest covers the WHOLE step.
- (user, s19) B_v symbols, owners of the gas faces (smaller C_v,g), one h^B per cell, harmonic mean of rho_g D_v.
- (user, s20) Receiver with C on: cap factor e^(F_CI^0/(R_v T_g)) (vfc_reccap) plus lower bound m_g,min' on the gas mass (vfc_rec, vfc_recsub). It acts as a smaller Upsilon_C
  and can delay condensation where the cap binds. Cells in the range vfc_condlim receive no vapor faces.
- (user, s20) Upsilon_C from one scalar equation for mdot_I at the plane (cr_FCm to cr_UC): p_v^e at T_I, Stefan flow, kinetics. Valid for boiling and pure vapor, no switch.

### Done in session 20 (tex written, main.pdf 173 pages, no undefined refs; previous files in backups/s20_before_T10)
- Note with both derivations: drivers/vapor_faces/vfc_gas/T10_note.pdf (scripts capC.py, seq.py, ups.py: receiver; film.py: Upsilon_C).
- Slab and layer tests rerun: drivers/chemical_rate/cr4; both tables of chemical_rate.tex updated. Thin dry layer: mass flux error +32 % -> -2 % (300 K), +363 % -> -1 % (350 K).
  Slab condensation got worse, 1.6e-4 -> 6.0e-4 at 0.25 mm (nonlinear plane model: 5.7e-4).
- sbar_v - s_l must be the tex definition, (h_v - mu_v)/T_g - s_l (the old cr tests used (h_v - h_l)/T_g).

### NEXT (in this order; nothing of sec_vf or of the new Upsilon_C is in NGA2)
1. Code ONLY when the user says "implement" (not said yet). Order: (a) standalone Fortran driver of the one-cell step, checked against dbl.py, evap.py, capC.py, and of Upsilon_C against film.py;
   (b) finite max-ent class (cf_closed2 for the heat faces is already there); (c) solver: vapor faces, caps and rates.
   The rates must reach the step as A*Upsilon_l, A*Upsilon_g, A*Upsilon_C, not r_T, r_C, r_CT. Missing in the code (sec_cr_open): sbar_v from the partial enthalpy, Upsilon_C from
   D_v and epsilon. V6 row C also applies to coupled_coefs of relax_igmix_max_ent_finite.
2. Benchmarks: C-off and instantaneous limits, Stefan problem, d^2 drop.
Reminder: if C is switched on in gas_over_liq_drop, tell the user that its EOS pair has p_sat(373 K) = 57 Pa; use the Le Metayer & Saurel 2016 pair.
Skill: /modeling-development loads only when the user types it at the start of a message, not from pasted text.

### Open (later)
- T_g of a receiver that gives vapor to a much hotter owner is not bounded (sec_vf_open 2; 300 K vapor against air above 1130 K). Treat with the receiver lag (<T_k>, end values with C on).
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
- drivers/vapor_faces/vf1 (Fortran, igmix FD + entropy check of B_v), vf2 (Fortran, NASG+igmix FD of the sec_vf_C entries, SPEC_VF2.md), vfc_t4s (s15, bad EOS pair), vfc_t4s_lm (s15 N1, Le Metayer pair), vfc_t5d (s15 N1b), vfc_struct (s15 T6_notes.md, fact_mp.py), vfc_red.py (reduction check), SPEC_VFC_EVAL.md + vfc_eval/ (s13 comparison driver of the 4x4 frozen step), vfc_stab/ (s14 stability variants
  V0-V7, T2_notes.md), vfc_sec/ (s16 secant exponential vs V_CB, + P3 raw report), vfc_be/ (s16 T7_notes.md, chk_be.py; s17 chk_rowC.py, chk_cond.py; t5d_bins 37 MB, needed by chk_be.py only), vfc_t4/ (s14 evaluation on V6: A, AX, G), vfc_gas/ (s18 T8_note, pg.py = options in mpmath, dbl.py = double-precision step, cmp.py, s19 T9_note + evap.py, evap2.py, evap3.py = complete evaporation, T10_cap_start.md, s20 T10_note + capC.py, seq.py, ups.py, film.py, seed.py; the rest one-off tests); Makefiles link src by path, build in scratch (BUILD=<scratch>).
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
- 2026-12-18 (session 2): finite mechanical transfer uses a start-state p_I (never p*); section order as in that retired block.
- B2a (2026-12-15; θ SUPERSEDED 2026-12-18: Chase's mass carries v_l, e_l; sec_muI rewritten, now in thermo.tex):
  keep the coupled (unsplit) scheme. Detail: history, "Body session B2a".
- B2b (2026-12-15): W confirmed. Algorithm = restore I → frozen exponential step → restore I → end-state check (failure
  returns the start state). Frozen step = exponential Rosenbrock–Euler (Hochbruck2010 eq. (2.47), Thm 2.22).
- B3 (2026-12-16): Sirianni & Re = their test DESIGN on our water pair (methods, not numbers); N_sub equal sub-steps,
  input, default 1; symbols N_sub, ζ, err_tr, err_0 (eq. err_def). Measured: the frozen step is first order in Δt
  asymptotically (𝒦 not the exact Jacobian), first-order part ~1 % of the one-step error; second order with only C finite.
- S16 (2026-12-22, user): C on = implicit cell step (T7_notes.md); B2b (exponential) stays for C off and the local step already in the code.
- S14, S17 to S20 (2026-12-22, user): all in START HERE, Settled.
- B1, B4: moved verbatim to history, "Standing decisions B1, B4 moved 2026-12-21 (session 11)".

## Working method
- Agent ladder (~/.claude/CLAUDE.md): lead (Opus) derives, decides and writes; driver-dev (Sonnet, high) for
  Fortran drivers; paper-reader (Sonnet, high) for any new paper; runner (Haiku, medium) for builds/runs.
- Build in a scratch copy, never in the folder: cp -R ~/Desktop/relaxation_framework <scratch>/build; pdflatex → bibtex →
  pdflatex ×2; grep main.log for 'undefined' and '^!', main.blg for errors; copy main.pdf back.
- Zotero helper: ~/.claude/skills/introduction-writing/scripts/zotero_find.py (fresh --scratch dir per call). Citing
  needs an extract plus a check of the quoted sentence in the PDF text. Papers not in Zotero: fetch via web-fetch,
  copy the PDF to its own scratch folder, pdftotext, then paper-reader.
- No repo edits unless the user says so, no commits; do not edit the AIAA SciTech paper. Doc/handoff updates only when the user says.
