# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; move finished-session detail to PAPER_HANDOFF_history.md
(read it only by section, on demand). Last updated 2026-12-22, end of session 17 (sec_vf_C rewritten; M stays local; complete condensation written).

## START HERE (2026-12-22, session 18)
Read this block, then sections/vapor_faces.tex sec_vf_C (l.215 on) and sec_vf_open. T7_notes.md is now in the tex; T6_notes.md only for the E_k formula.
Session 17 START HERE block: history, "START HERE block retired 2026-12-22 (session 17)".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass.
User's instruction (s16): develop by derivation and a clean algorithm; no random-draw campaigns, at most a quick check of an identity on a few states.
A few benchmarks AFTER the method is written.

### Settled (do not reopen)
- V6 stiffness; temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol). C on: implicit cell step (T7), one root in Y_v'.
- (user, s17) M STAYS LOCAL and instantaneous: no face term for M in the relaxation. Text: coupled_faces.tex, "The mechanical transfer stays local".
- (user, s17) Symbols: Y_v' (trial Y_v(dt)), (Delta mu_v/Delta Y_v)_{p_g,T_g} (secant), S_Xi(Y_v'), \mathcal{Y} (residual); Xi_3 = -T_g^0 F_C/T_g.
- (user, s17) Complete condensation = stop at m_g = 0 (eqs. vfc_cond to vfc_condlim).

### Done in session 17 (all in the tex; main.pdf 165 pages, no undefined refs; previous files in backups/s17_before_vfC)
- sec_vf_C rewritten; algorithm.tex step 6 points to vfc_step and vfc_cond; Outlook paragraph of coupled_faces.tex replaced.
- Row C (derived, verified chk_rowC.py): K_Cb = (vbar_v-v_l) d_b p_g - (h_v-h_l)/T_g d_b T_g + (dmu_v/dY_v) d_b Y_v; K_CB_l = 0. The older vf2 driver
  verified the row of F_C itself (sbar_v-s_l in place of (h_v-h_l)/T_g, K_CB_l = -F_T/(m_l T_l)): superseded for row C.
- M (derived; chk_M.py, one 1D water-air cell): transport + M = Wood pressure change for the div u of the faces; NGA2 sub-iterations contract
  by at least CFL_ac^2 each (3 are within 1 %). What limits the gas release is the single mixture velocity at the face (hypothesis; flow model, separate project).
- Condensation (derived; chk_cond.py): at m_g = 0, dm_l = -m_g^0 and dm_Bv = m_a^0 for every Y_v'; Y_v' = Y_v^B - m_a^0/(dt' r_Bv); with r_Bv = 0 and air the gas
  never vanishes. Pure liquid accepted for alpha_g <= 3e-5, in tension (p_l < p_j) from 1e-4 (water, 1 bar).

### NEXT
1. Gas that should not vanish (new, sec_vf_open 1): m_g(dt) <= 0 in cells with alpha_g >= 1e-4, where the pure liquid is not accepted. Lead's view (hypothesis):
   p_g is linearized, so mu_v falls by at most R_v T_g where the EOS gives R_v T_g ln(1-delta). Candidate: a secant for R_v T_g^0 ln p_g, as done for x_v; costs a
   second unknown (p_g at the end) or a nested root. The agreed fallback (more sub-steps) is NOT tested. Bring the design to the user; settle before code.
   Quick test ready: chk_cond.py, cells alpha_g 1e-4 to 1e-2 (80 s, run the cells in parallel).
2. Double-precision solve of vfc_step (sec_vf_open 3): r_Bk + r_T loses r_Bk when r_T >> r_Bk. Every check so far used 30-90 digits. Design needed before code.
   Starting point: conductance form of L (T6_notes sec. 1).
3. Symbol to confirm with the user: dt' (shortened step), introduced in s17 with the condensation rule.
4. Code only on "implement"; then benchmarks: C-off and instantaneous limits, Stefan problem, d^2 drop. V6 row C also applies to coupled_coefs of
   relax_igmix_max_ent_finite (fixed directions; code not changed).
Reminder: if C is switched on in gas_over_liq_drop, tell the user that its EOS pair has p_sat(373 K) = 57 Pa; use the Le Metayer & Saurel 2016 pair.

### Open (decide when reached)
- Not proven: det > 0 for T_l /= T_g or with B_v; uniqueness of the root (hypotheses, chk_be.py on 14 hard states).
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
  V0-V7, T2_notes.md), vfc_sec/ (s16 secant exponential vs V_CB, + P3 raw report), vfc_be/ (s16 T7_notes.md, chk_be.py; s17 chk_rowC.py, chk_cond.py; t5d_bins 37 MB, needed by chk_be.py only), vfc_t4/ (s14 evaluation on V6: A, AX, G); Makefiles link src by path, build in scratch (BUILD=<scratch>).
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
