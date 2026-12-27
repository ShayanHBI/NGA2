# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; move finished-session detail to PAPER_HANDOFF_history.md
(read it only by section, on demand). Last updated 2026-12-22, end of session 13 (4x4 frozen step of sec_vf_C measured:
neither candidate adoptable; the frozen system is unstable at some states). Next session: independent re-evaluation.

## START HERE (2026-12-22, session 13)
Next session (user's request): a FRESH agent re-evaluates session 13 (spec, driver, numbers, the lead's hypotheses below)
and proposes how to proceed. No tex or code edits until the user agrees. Read: this block; vapor_faces.tex sec_vf_C (l.215-380,
esp. "Evaluation of the frozen step"); coupled_faces.tex cf_cl_eval (the 2x2 closed form); drivers/vapor_faces/SPEC_VFC_EVAL.md;
vfc_eval/notes_vfc.txt; vfc_eval/results_vfc.txt by section (set E l.1-60, X set from l.311). Session 12 block (sec_vf_C
derivation, user approvals of its symbols and the secant slope, state table of all parts): history, "START HERE block
retired 2026-12-22 (session 13)".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass (r_T, r_C, T-C block cr_block,
face transfers B_l, B_g, B_v). No code before the theory is done and the user says "implement". State of all parts: s12 table
in history; only change: B_v with C on = system derived (s12), evaluation measured s13, OPEN.

### Session 13 done
- Spec SPEC_VFC_EVAL.md (lead). Data: S^B 5x5 (order T,C,Bl,Bg,Bv) = real(16) Schur on M of vf2 `kan` K^B at p_g=p_l-p_j,
  p_I=p_l, rounded to double; S_Xi = its (Bl,Bg,C,Bv) block. Rates by cr_block, Ul/Ug and kappa=T_l*UC*sigma^2/(Ul+Ug) in
  10^U(-6,6), mu_k=dt*S_kk*r_k in 10^U(-6,14), random switches. Truth R2 = real(16) Xi-form augmented expm, L_Xi from the
  rates; R1 = real(16) transfer form on the double S^B; floor = |R1-R2|. Sets E general, N near-pure, D dry cell, K stiff
  bimodal (5e4 each), X (C off, r_Bv=0) vs cf_closed2. Methods A, A-T (T row/col by differences), B, B-T, G (current generic
  step), faults FA (plain squaring), FB (M formed); driver added BQ = B in real(16).
- CRAM-16 IPF coefficients from OpenMC v0.13.0 openmc/deplete/cram.py (Pusa 2016); lead's mpmath check: 4.5e-16 on the real
  axis, 9e-16 at 0.1 rad, 5.5e-14 at 0.3 rad off axis.
- Driver (driver-dev): drivers/vapor_faces/vfc_eval/ (Makefile, vfc_mod.f90, test_vfc_eval.f90, results, notes). The Makefile
  BUILD is the s13 scratchpad: pass BUILD=<new scratch>. Run test_vfc_eval.exe E|N|D|K 50000 (~65 s), X 20000, P (checks, timing).
- tex and NGA2 code unchanged in s13.

### Session 13 measured (driver numbers; "stable" = Hurwitz test of real(16) char. polynomial passed, finite reference)
- B: fails from ||X||_1~1e3 (E: 27 at 1e3, 2e7 at 1e5, max 3e28); BQ identical, so not rounding. Also 1e-10 at low
  stiffness: closed-form det_TC/Ah vs reference built from rounded rates (notes 4). Lead: rejected.
- A: 1e-16..1e-11 up to ||X||_1~1e7, ~1e-3 at 1e13-1e14; max 2.7 (E), 5.1 (N), 6.5 (D), 4.8 (K); A-T = A within 3x.
  X set: A 5.7e-3 vs cf_closed2 (R2 2.3e-11): A fails even where the 2x2 closed form is exact to 1e-13.
- G non-finite in ~3 % of stable draws (baseline unusable). FA caught from 1e2-1e3. FB not separable (B already fails).
- Floor max 6.7e-2 (E), 6.2e-1 (K), p99.9 1e-4..1e-2. With S^B = G S_Xi G^T in real(16): 2.1e-12, so the floor is the
  double S^B row/column inconsistency (double Schur vs real(16): up to 3e-11) times stiffness. R2 self-check: up to 4.5e-6 (E).
- Unstable M: 2.7 % (E), 1.5 % (N), 0.2 % (D), 2.5 % (K); complex eigenvalues ~3 %. Worst A/B draws: VF~1 (gas ~1e-5),
  Y_v 2.6e-4..6e-2, Ul/Ug 1e3-8e5, ||e^-M||_1 1e9..1e244; several have dgeev min Re(lam)/max|lam| of -4e-10..-8e-8: the
  Hurwitz filter MISSED unstable draws, so the "stable" tables still contain some. Benign failures too: set D, VF 0.92,
  ||e^-M||_1=1, A 0.79 at floor 2.7e-2.
- ns/call: A 3900, B 2700, G 28000, cf_closed2 114.

### Lead's hypotheses (NOT tested; re-evaluate)
- H1 (A, floor): X=dt S^B R^B has an exact zero eigenvalue only if row/col T = B_g - B_l exactly. Rounding moves it by
  ~eps*lam_max (~1e-2 at 1e14), and its mode carries the invariant T^B_l - T^B_g (not small). So 4-variable forms sum rates
  (mechanism ii) and 5-variable forms have this mode. Test: A on exact-relation data or with the mode deflated.
- H2 (instability): away from equilibrium S_Xi has force-proportional entries (K_CBl=-F_T/(m_l T_l)) and 1/m_g composition
  entries, so the frozen linear system need not be stable (the 2x2 is: tr, det >= 0). Unchecked whether the unstable states
  are physical: sampler takes T_l, T_g independently in 280-450 K, Y_v down to 1e-4, F_C of that state.

### Weak points of the s13 protocol
- Bins by ||X||_1 in mixed units (K, J/kg, 1): 55 % of E draws fall in the top bin; overstates stiffness (use |lam|max).
- Per-component scale s_i: a small component driven by a coupling gives a large e_Xi.
- Pass 1e-12 against a truth known only to 4.5e-6 at the worst draws; Hurwitz filter leaky (above).

### Lead's proposal (user has not chosen)
(a) First, stability: find the entries that make M unstable at those states. Then decide in sec_vf_C how to handle them:
linearization point, stability condition, or physical state ranges.
(b) Then evaluation: generalise cf_cl_eval (eigenvalues from invariants written as nonnegative sums, e.g.
Cauchy-Binet on S^B and R; matrix functions by divided differences), or A with H1 fixed.

### NEXT (after the re-evaluation and the user's choice)
1. The chosen fix and evaluation; write it with its verification into sec_vf_C (replace sec_vf_open item 1).
2. Secant slope of mu_v in Y_v into sec_vf_C (approved for now, s12) and test it (dry cell, x_3>>1).
3. Receiver bound of Y_v with C on (sec_vf_open 2); vf_sol (C off) cancellation-free evaluation.
4. Stefan / d^2-law driver (vapour must leave the interfacial cell); 5. code on "implement"; 6. drop validation.

### Open (decide when reached)
- p_v^e >= p_g with air: diffusion conductance undefined. Stefan correction untested; T-C linearization at 2d_g/ell>~3.
- Receiver lag with <T_k>; faces between two interfacial cells. Non-local M: part of "complete"? Ask the user.
- Pending approval from s11: B_v symbols, gas-face owners, one h^B per cell, harmonic mean of rho_g D_v (list in history s12).
- Thermal side: analyse Re1000_cpd25_mod_cf vs _mod, run Re0_cpd25_cf, decide cf vs implicit; eos_relax `make coupled` (e) FAIL.
- Document: verification.tex d_C, app_phase.tex, intro/abstract/conclusions to the title, nomenclature (+ sec_vf_C symbols).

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
- drivers/vapor_faces/vf1 (Fortran, igmix FD + entropy check of B_v), vf2 (Fortran, NASG+igmix FD of the sec_vf_C entries, SPEC_VF2.md), vfc_red.py (reduction check), SPEC_VFC_EVAL.md + vfc_eval/ (s13 comparison driver of the 4x4 frozen step); Makefiles link src by path, build in scratch.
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
