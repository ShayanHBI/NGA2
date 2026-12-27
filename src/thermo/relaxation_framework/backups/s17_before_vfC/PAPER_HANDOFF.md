# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; move finished-session detail to PAPER_HANDOFF_history.md
(read it only by section, on demand). Last updated 2026-12-22, end of session 16 (implicit cell step chosen for C on; tex rewrite agreed; non-local M raised).

## START HERE (2026-12-22, session 17)
Read this block, then drivers/vapor_faces/vfc_be/T7_notes.md (the step to write into the tex). T6_notes.md only for the E_k formula.
Session 15 block (N1, N1b, old NEXT): history, "START HERE block retired 2026-12-22 (session 16)".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass.
User's instruction (s16): too many runs. Develop by derivation and a clean algorithm; no random-draw campaigns. A few benchmarks AFTER the method is written.

### Settled
- V6 frozen stiffness; temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms stay (cf_closed2, vf_sol).
- (user, s16) C on: IMPLICIT cell step (T7) instead of the exponential; exact composition at the end state; one scalar root in the final Y_v.
- Dropped with it: the structured evaluator of the 4x4 exponential (old NEXT 2, plan item P5) and the e_Xi acceptance written for it.

### Story: done / missing
- Derived and in the tex: forces, directions, local M+T+C (also in the code); thermal rate and face heat in the step; chemical rate (plane model);
  vapor face diffusion; the 4x4 system with C, its steady state and update (still with the pre-V6 row C).
- Missing: the time step with C (T7, derived, not in the tex); complete-condensation rule; non-local M (new, below).
- Open, can stay as stated limitations: boiling (p_v^e >= p_g with air), Stefan correction, receiver lag.

### Session 16 findings (drivers/vapor_faces/vfc_sec, vfc_be)
- Secant law in the exponential (P2; lead reproduced draws 936, 969, 18109 independently): unbiased draws 99 % error 0.078 (linear law 2.0), but
  error <= frozen-rate error in only 82 % (E) / 87 % (D); 4 E draws without a root, 2 of 3000 scanned with several, 5 of 7683 unstable,
  condensation flag 14 false / 291 missed. Reason (hypothesis): path inside the step when C and B_v are both stiff. -> implicit step.
- V_CB ierr 2 failures (P3, stopped unfinished at the user's request): all 394 E stops have m_v slightly < 0 (none m_a); in log masses m_v falls to
  1e-21..1e-68 m_g0, below the absolute tolerance. Of 416 failed E draws redone: 170 reach dt, 124 lose the gas, 122 still hit the step limit.
  = integrator tolerance (hypothesis for the 122), not a flaw of the model.

### NEXT (agreed by the user 2026-12-22)
0. Non-local M: the user has a NOTE to give; ask for it first if it is not in the prompt. User's point: transport then relaxation in isolated cells
   causes the overshoots; split-remix (sub-cell) was the old remedy, non-local relaxation the new one, but M is still local and may overshoot
   p, rho, T. Lead's view (hypothesis, to test against the note): settle at DESIGN level before the tex of the step is final, because M is eliminated
   by a Schur complement and a face exchange of volume/work would change S and add unknowns; no implementation before C is finished. Questions:
   (a) how large is the M overshoot and where (thin liquid? p_j? stiff liquid); (b) the transport step already carries the acoustic exchange between cells:
   a face term for M must not count p dV twice; (c) acoustic CFL ~ O(1) means the exchange reaches ~1 cell per dt, unlike conduction in thin phases.
1. Tex: rewrite sec_vf_C (vapor_faces.tex) with V6, the exact end-state composition, the implicit step and its properties and limits (T7 sec. 1-3);
   remove the exponential-evaluation text and update sec_vf_open; matching line in algorithm.tex. User agreed to this edit. Back up first; new symbols
   defined where introduced, names agreed with the user.
2. Complete condensation (m_g^1 <= 0): condense all vapor, conserve mass and energy, like complete_condensation of the max-ent class (48851726).
   Open: where the remaining air goes. Bring the options to the user before writing the rule.
3. Code only on "implement"; then benchmarks: C-off and instantaneous limits, Stefan problem, d^2 drop.
Reminder: if C is switched on in gas_over_liq_drop, tell the user that its EOS pair has p_sat(373 K) = 57 Pa; use the Le Metayer & Saurel 2016 pair.

### Open (decide when reached)
- p_v^e >= p_g with air (boiling): diffusion conductance undefined; Stefan correction untested (Spalding ln(1+B_M) candidate).
- Receiver lag with <T_k>; faces between two interfacial cells. Receiver cap vf_Hrec with C on (T7 sec. 3).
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
  V0-V7, T2_notes.md), vfc_sec/ (s16 secant exponential vs V_CB, + P3 raw report), vfc_be/ (s16 T7_notes.md, mpmath checks; t5d_bins 37 MB, deletable), vfc_t4/ (s14 evaluation on V6: A, AX, G); Makefiles link src by path, build in scratch (BUILD=<scratch>).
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
