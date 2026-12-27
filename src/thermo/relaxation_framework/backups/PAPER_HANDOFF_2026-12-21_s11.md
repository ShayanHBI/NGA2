# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; move finished-session detail to PAPER_HANDOFF_history.md
(read it only by section, on demand). Last updated 2026-12-21, end of session 11 (handoff cleanup; Section 12 vapor_faces.tex: B_v with C off, verified vf1).

## START HERE (2026-12-21, session 11)
Next session: read this block. Older blocks are in the history file: session 10, "START HERE block retired 2026-12-21
(session 11, handoff cleanup)"; session 9, "(session 10, modeled diffusion layer)". The user reads PDFs.

### Goal (user's choice, option 2)
Coupled, finite-rate, NON-LOCAL relaxation for heat AND mass: the local interphase rates (r_T, r_C) plus the transfers
across the faces of interfacial cells, all inside one coupled step. Option 1 (an advisor-style implicit chemical step)
is NOT pursued. **THE MODEL IS INCOMPLETE: heat is non-local and coupled; mass has the local r_C and the face transfer
B_v only with C OFF (theory). No code before the theory items in NEXT are done and the user says "implement".**

### State (checked in tex and code, session 11)
| Part | Theory (main.pdf) | NGA2 code |
|---|---|---|
| Coupled M-T-C step, local | coupled, algorithm: done | `coupled_step` (diagonal R), uncommitted; eos_relax `make coupled` 1 FAIL, test (e), not rerun |
| Local thermal rate r_T | thermal_rate: done | `get_heat_rate` + implicit `apply_heat_step`, committed 4e356413 |
| Face conduction in the step (non-local heat) | coupled_faces: done, **written with C off**; 2x2 closed form for I={M} | `coupled_face_step`, `coupled_face_beta`, `cf_closed2`, `Heat step : coupled`, uncommitted |
| Local chemical rate r_C (T-C block, Upsilon_C) | chemical_rate: done, local only | **none**; coupled mode forces R_C=0 (gas_over_liq_drop simulation.f90 l.954) |
| Vapour across the faces of interfacial cells (non-local mass) | vapor_faces.tex = Section 12 (sec_vf): B_v with **C off** done (session 11); C on NOT derived | **none**; transport skips those faces (`conduct_mixed=.false.`, amrmpcompstag l.1992-2006; heat step forces conduct_band=.true.) |

Results (from records): the generic exponential step failed at the face-step stiffness (results_cf.txt, ~3e-2 at
1e12-1e14), so the face step uses a closed form. Re 0 cpd 10 cf: Nu error -2.24 % (implicit -2.56 %, advisor -2.06 %),
0 failed cells. Re1000_cpd25_mod_cf finished, NOT analysed; Re0_cpd25_cf not run (gas_over_liq_drop validation_handoff.md).

### Session 11 result: Section 12 (sections/vapor_faces.tex, \input after chemical_rate; main.pdf 155 pp, clean)
- Gas state [V_g,U_g,m_v,m_a] (air moves only by B_v). Fick swap: vapour in, equal air out, energy h^B per unit
  (one value per cell, G-weighted face mean of h_v-h_a at face-mean T). Faces/owners/receivers/caps of the gas heat,
  m_g in place of C_v (vf_HF, vf_Hrec). Rate law vf_rate: F^_Bv = Y_v^B - Y_v, r_Bv = sum H_v,f / dt.
- dY_v = delta/m_g EXACT; K column vf_K = eps^B x column B_g + (R_v-R_a)T_g/V_g in row M + 1/m_g in row B_v; Schur
  column s^_v (vf_S). C off: Y_v exact exponential (x_3 = r_Bv dt/m_g, vf_Y); temperatures = 2x2 closed form + forcing
  (vf_sol, divided differences vf_dd); face fluxes vf_dm; update vf_update; bounds of Y_v exact (beta_v = e^{-x_3}).
- Verified (drivers/vapor_faces/vf1, igmix of the case): entries vs EOS FD 2e-9/4e-10; entropy sigma_f (vf_dS) vs EOS
  2e-5; sign right at equal T,p in all 1e4 draws; with dT<=30 K or dp<=5 % wrong only where |dY|<~1e-3.
- PENDING user approval: symbols (B_v, m~_Bv, F^_Bv, r_Bv, Y_v^B, h^B, eps^B, H_v,f, dm_v,f, mu^_a, x_3, s^_v, beta_v);
  choices: owners of gas faces = conduction's; one h^B per cell (departure marked); harmonic mean of rho_g D_v
  (NGA2 transport uses arithmetic).

### NEXT (do 2 FIRST: C changes the frozen system that the evaluation in 1 must handle; then 1, 3, 4, 5)
1. DONE session 11 for C off (Section 12). Remaining of it: cancellation-free evaluation of vf_sol (x_3 near an
   eigenvalue, stiff) + high-precision driver, as cf_cl_eval / test_cf_closed3.
2. Theory: C inside the coupled face system, in Section 12 (sec_vf_open item 1): C changes m_v AND m_g, so Y_v is no
   longer decoupled. T-C block (cr_block) in R^B, C row/column in K^B and S^B, null vectors.
   The frozen step becomes 3x3 or larger: the 2x2 closed form does not cover it and the generic step fails at this
   stiffness, so derive a closed form or a stable reduction. Hardest item. Read sec_vf (vapor_faces.tex) first.
3. Driver (drivers/coupled_faces style): entries vs finite differences; mass, energy, entropy; stiffness sweep; a
   Stefan / d^2-law test that passes only if vapour leaves the interfacial cell.
4. Code (only on "implement"): per-cell mass-rate routine next to get_heat_rate (Upsilon_C = kinetics in series with
   diffusion from rhoDG; s_v from get_hk_from_p_T; mu_v; d_g or d_v,eff per the `Heat rate` key, ell_v from cr_ellv),
   the extended face step, R_C=0 removed in coupled mode.
5. Validation: an evaporating drop in gas_over_liq_drop.

### Open (decide when reached)
- p_v^e >= p_g with air in the cell: diffusion conductance undefined (hot / boiling cells).
- Stefan (blowing) correction untested; linearization of the T-C block at 2d_g/ell >~ 3 in dry gas (sec_cr_open).
- Receiver lag with <T_k> (sec_cf_open 2); faces between two interfacial cells: owner rule, no joint solve.
- Non-local M (sec_cf_choice: future): does "complete" include it? Ask the user.

### Thermal side, not closed
- Analyse Re1000_cpd25_mod_cf vs Re1000_cpd25_mod; run Re0_cpd25_cf; then decide cf vs implicit.
- eos_relax `make coupled` test (e) FAIL.

### Document
verification.tex d_C, app_phase.tex, intro/abstract/conclusions to match the title, nomenclature (v_l^I, e_l^I).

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
- drivers/vapor_faces/vf1 (Fortran, igmix FD + entropy check of B_v; Makefile links src by path, build in scratch).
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
