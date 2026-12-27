# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; move finished-session detail to PAPER_HANDOFF_history.md
(read it only by section, on demand). Last updated 2026-12-22, end of session 18 (step of sec_vf_C rewritten: gas by its EOS at the end state).

## START HERE (2026-12-22, session 19)
Read this block, then sections/vapor_faces.tex sec_vf_C from "State at the end of the step" on, and sec_vf_open.
Session 18 START HERE block: history, "START HERE block retired 2026-12-22 (session 18)".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass.
User's instruction (s16): develop by derivation and a clean algorithm; no random-draw campaigns, at most a quick check of an identity on a few states.
A few benchmarks AFTER the method is written.

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (user, s18) C on: implicit cell step with the gas by its EOS at the end state, liquid linearized with its END mass; one scalar unknown m_g' (trial m_g(dt)), Y_v' explicit.
  Eqs. vfc_comp, vfc_heat, vfc_vol, vfc_root. Replaces the secant in Y_v and the 4x4 solve (vfc_secant..vfc_step, symbol \mathcal{Y}: gone).
- (user, s18) Symbols m_g', Delta t' approved. lambda and delta Q_l were approved but NOT used: lambda is the damping factor in maxent.tex; r_TC/r_C and dt*hbar_l already exist.
- (user, s17) M STAYS LOCAL and instantaneous: no face term for M. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).

### Done in session 18 (tex written, main.pdf 167 pages, no undefined refs; previous files in backups/s18_before_exact_gas)
- Cause of the vanishing gas (verified): linearized p_g. A secant in ln of the linearized p_g still fails at alpha_g = 1e-4; p_g must come from the volume balance. Sub-steps are
  not a safe fallback (Y_v = 0.99, stiff planes: fails at N = 128). Options table: drivers/vapor_faces/vfc_gas/T8_note.pdf.
- Existence of the root derived without a determinant assumption; dt' exists (derived). Complete condensation entered only where p_l > p_j; vapor-seed condition held in all 7 condensed cells.
- Double precision: closed-form 2x2 + quadratic; 40 digits matched to 3e-12 or better on 10 states (cmp.py). dbl.py = prototype of the solve (use endl=True).
- algorithm.tex step 6 points to the new equations.

### NEXT
1. (user, s18: do this first) Complete evaporation (sec_vf_open 1): derive the rule that stops the step at m_l = 0, the counterpart of vfc_cond to vfc_condT.
   vfc_root can still evaporate at m_l' = 0 (seen at alpha_g = 0.9999); now only sub-steps, then the failure flag. Starting points and traps:
   drivers/vapor_faces/vfc_gas/T9_evap_start.md; instantaneous case: app_nucleation.tex sec_nuc_evap. Bring the rule to the user in one page before any tex edit.
2. Code only on "implement"; then benchmarks: C-off and instantaneous limits, Stefan problem, d^2 drop. The rates must reach the step as A*Upsilon_l, A*Upsilon_g, A*Upsilon_C, not r_T, r_C, r_CT.
   V6 row C also applies to coupled_coefs of relax_igmix_max_ent_finite (fixed directions; code not changed).
Reminder: if C is switched on in gas_over_liq_drop, tell the user that its EOS pair has p_sat(373 K) = 57 Pa; use the Le Metayer & Saurel 2016 pair.

### Open (decide when reached)
- Uniqueness of the root with varying temperatures (hypothesis; derived at fixed temperatures).
- p_v^e >= p_g with air (boiling): diffusion conductance undefined; Stefan correction untested (Spalding ln(1+B_M) candidate).
- Receiver lag with <T_k> (end values with C on); faces between two interfacial cells. Receiver cap vf_Hrec with C on (sec_vf_open).
- Pending approval from s11: B_v symbols, gas-face owners, one h^B per cell, harmonic mean of rho_g D_v (history s12).
- Thermal side: Re1000_cpd25_mod_cf vs _mod_imp, Re0_cpd25_res_cf, cf vs implicit; eos_relax `make coupled` (e) FAIL.
- Document: verification.tex d_C, app_phase.tex, intro/abstract/conclusions, nomenclature (+ sec_vf_C symbols).

## Files (all in ~/Desktop/relaxation_framework/)
- main.tex (elsarticle, \input of sections), notation.tex (macros: \Fhat \Ftil \xl \xtl \muh \Kc \Sc; add
  macros here only), ref.bib, main.pdf (last build).
- sections/: nomenclature, intro, transport, thermo, stiffness, maxent, coupled, algorithm, verification, thermal_rate, app_nasg,
  coupled_faces, chemical_rate, vapor_faces, app_nucleation, app_phase, app_rates (drafts, all \input); conclusions (stub).
  RESTRUCTURE_PLAN.md (session 4 map), backups/.
- notation_table.md: Table A = coupled-note symbols, Table B = old max-ent symbols → coupled equivalent. Where it
  differs from the decisions below, the decisions win.
- Literature extracts: ~/Desktop/lit_extracts/<Author><Year>_<id>.md.
- drivers/ (coupled scheme + verification logs; drivers/coupled_faces = session 7 driver, build in a scratch dir, the
  Bash sandbox cannot write in ~/Desktop), CODE_NOTES.md (code facts), C1_LABEL_MAP.md (old→new tex labels, for repo pointers).
- drivers/thermal_rate/ (s1_checks, s2_drivers, s3_drivers: the thermal_rate.tex drivers, copied 2026-12-21).
- drivers/chemical_rate/ (cr1, cr2, cr2b, cr2c: slab; cr3: modeled layers vs similarity solutions; Python).
- drivers/vapor_faces/vf1 (Fortran, igmix FD + entropy check of B_v), vf2 (Fortran, NASG+igmix FD of the sec_vf_C entries, SPEC_VF2.md), vfc_t4s (s15, bad EOS pair), vfc_t4s_lm (s15 N1, Le Metayer pair), vfc_t5d (s15 N1b), vfc_struct (s15 T6_notes.md, fact_mp.py), vfc_red.py (reduction check), SPEC_VFC_EVAL.md + vfc_eval/ (s13 comparison driver of the 4x4 frozen step), vfc_stab/ (s14 stability variants
  V0-V7, T2_notes.md), vfc_sec/ (s16 secant exponential vs V_CB, + P3 raw report), vfc_be/ (s16 T7_notes.md, chk_be.py; s17 chk_rowC.py, chk_cond.py; t5d_bins 37 MB, needed by chk_be.py only), vfc_t4/ (s14 evaluation on V6: A, AX, G), vfc_gas/ (s18 T8_note, pg.py = options in mpmath, dbl.py = double-precision step, cmp.py, seed.py, first.py; last.py, sub.py, stiffA.py: one-off tests); Makefiles link src by path, build in scratch (BUILD=<scratch>).
- drivers/nonlocal_M/chk_M.py (s17, M with the faces); sections/nonlocal_mechanical_relaxation.tex = the user's note on non-local M (not \input).
- refs/: heat_flux_note.pdf (advisor's note, the ONLY source from him) + advisor_note_extract.md; refs/old_film_closure/
  (local_rates_old, rate_closure tex/pdf: our failed film closures, phi(K) table cited in amrmpcompstag l.3741).
- ~/Desktop/local_rates RETIRED 2026-12-21 (everything needed copied here, repo pointers moved); the user deletes it.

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
- S18 (2026-12-22, user): gas by its EOS at the end state, unknown m_g', end mass of the liquid. START HERE.
- S17 (2026-12-22, user): M local; complete condensation stops at m_g = 0. START HERE.
- S14 (2026-12-22): frozen stiffness of sec_vf_C = V6 (fixed directions + chemical force in affinity form); START HERE.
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
