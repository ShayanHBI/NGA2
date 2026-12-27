# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; move finished-session detail to PAPER_HANDOFF_history.md
(read it only by section, on demand). Last updated 2026-12-21, end of session 8 (coupled step in the repo and validated at Re 0 cpd 10; title changed).

## START HERE (2026-12-21, session 8: `Heat step : coupled` in the repo, Re 0 cpd 10 cf done (-2.24 %); title changed)
Next session: read this block. Session-7 block (decisions on the cap, round 4, the old NEXT list): history, "START HERE
block retired 2026-12-21 (session 8)". The user reads PDFs: main.pdf, Section 10 (sections/coupled_faces.tex).

### State
- coupled_faces.tex is \input in main.tex after thermal_rate (main.pdf 139 pp, clean build); the draft PDFs are deleted.
  sec_cf_cap has the round-5 verification (two paragraphs); sec_cf_props hypothesis label -> measured; open item 1 updated.
- Round 5 (drivers/coupled_faces SPEC_CF5.md, results_cf5.txt, notes_cf5.txt): cf_beta2 vs real(16) 1.1e-11; with M and
  cf_metzler true: weights >= 0, 0<=beta<=1, beta monotone in r_Bk; false: weights to -5.6, beta<0 in 42 %. Cap removes the
  received-heat excess; the rest comes from the own step with M (not a bound). ierr=5: 0.96 % of random states, all from
  the end relax_M; 0 in the real cells (7 plotfiles, Re0 cpd10 + Re1000 cpd25) at dt x1, x10, x100; cap binds on 0 faces
  at dt x1. Real-cell faces: wetted fraction = min phase fraction (no PLIC in plotfiles).
- Repo (uncommitted, SPEC_REPO_CF.md): relax_igmix_max_ent_finite coupled_face_step / coupled_face_beta (ports of
  cf_cell_step_cl3 / cf_beta2); interface_heat_rate apply_heat_step(...,stats(4),coupled); gas_over_liq_drop `Heat step :
  coupled` (relax_whole_cell, 'Failed cells' monitor column, label tag cf); input_Re0_cpd10_cf (only Heat step differs).
  implicit bit-for-bit unchanged; 40-step smoke: 0 failed cells, Nu 6.607 vs implicit 6.577, energy drift -2.3e-11,
  0.087 s/step. Heat-step residual of coupled includes the work p_j dV_l (round 5: 1.4e-16 with it).
- eos_relax `make coupled` check (e) fails identically with the HEAD class (predates the change).

- Title changed 2026-12-21 (user): "Entropy-based coupled finite-rate and non-local relaxation for compressible
  liquid--gas flows with phase change and arbitrary equations of state" (main.tex l.13; main.pdf NOT rebuilt yet).
  Key aspects behind it (user + Claude): entropy view, transfer coordinates, coupled finite-rate (inst. as limit),
  non-local (face conduction in the step, local-flux rates), any EOS, phase change. Abstract/intro still to match.
- Real-case result (2026-12-21): Re 0 cpd 10 cf mean Nu error -2.24 % (implicit -2.56 %, advisor -2.0/-2.06 %),
  0 failed cells in 5400 steps, energy drift as implicit, same cost. Detail + figure: gas_over_liq_drop
  validation_handoff.md START HERE, overlay/fig_cf.pdf.

### NEXT
1. DONE Re 0 cpd 10 cf (above). RUNNING Re1000_cpd25_mod_cf (compare with implicit _mod, see the case handoff);
   then input_Re0_cpd25_cf (made), input_Re1000_cpd25_mod_cf_iso (made, deferred).
2. Later items 4 of the old NEXT (history, session-8 retired block).

### Scheme (session 7)
- Scheme in plain words: conduction through the faces of an interfacial cell = two extra finite-rate thermal transfers
  B_l, B_g (force T^B_k - T_k, rate r_Bk = sum_f H_kf / dt, neighbours = reservoirs at their start T), solved together with
  the exchange r_T and instantaneous M in one frozen step, exact closed form (sec_cf_closed; code cf_closed2 in
  drivers/coupled_faces/cf_tools.f90); neighbours get -dQ (exact conservation); every interfacial cell relaxed whole (no
  split-remix in this mode). r_T and face conductances unchanged from thermal_rate.tex.

### Decisions (user, 2026-12-21, session 7)
- Thermal coupled mode first, chemical rate after (r_C not from saturated-interface film models). Do NOT rerun
  gas_over_liq_drop for the split-remix + heat-step mix of the validation runs.
- Interfacial-interfacial faces: owner rule kept; joint non-local solve of neighbouring interfacial cells not now.
- Receiver cap = exact weight + one uniform factor (sec_cf_cap; eqs cf_beta, cf_beta_stiff, cf_Hrec): beta_k =
  [exp(-M^)]_kk with the receiver's owned faces uncapped (set 0 if negative); all faces received by r scaled by
  min(1, beta C_v / sum_rec H^F). Proven at fixed volume; with M it needs cf_metzler.
- Sub-steps: user undecided -> default N_sub = 1; count ierr=5 in the real case; design a nonlinear volume update only if
  real cells hit it. Not written in the tex.
- sec_cf_closed symbols (line-2 comment of coupled_faces.tex) still pending approval; the cap adds none.
- ~/Desktop/local_rates retired: needed files copied here (Files), repo pointers moved; the user deletes the folder.

### REMAINING WORK on the document (from session 5; code and doc items only on the user's word)
1. test_coupled (e): MTC case 3 pre-asymptotic at N_sub<=32 (order 0.80); user decides.
2. User read-through: sections 2-6, algorithm.tex, FC_closure, thermal_rate.tex + its unconfirmed notation changes
   (history, session 6 block), coupled_faces.tex (draft).
3. verification.tex: mu_I text l.45, 299, 358 -> new d_C; re-run paper drivers (drv_verif.f90 still on the prototype
   class, inconsistent until moved to relax_igmix_max_ent_finite, coupled_coefs 4 args, 4 call sites).
4. app_phase.tex (old d_C).
5. intro framing (now also the thermal-rate section); conclusions.tex (stub); CODE_NOTES.md.
6. nomenclature.tex + notation_table.md: v_l^I, e_l^I missing; notation_table.md lacks the thermal-rate symbols.
7. AIAA paper equations; real-case check of relax_igmix_max_ent_finite in an example.

## Implementation status (NGA2, branch thermo, uncommitted)
- relax_igmix_max_ent_finite = coupled scheme on d_C=[-v_l,-e_l,-1], F^_C=mu_{l|g}-mu_v (session 5; eos_relax make coupled:
  1 FAIL, (e) order MTC case 3, see START HERE); earlier detail in history "Retired from the handoff 2026-12-18 (2)".

## Files (all in ~/Desktop/relaxation_framework/)
- main.tex (elsarticle, \input of sections), notation.tex (macros: \Fhat \Ftil \xl \xtl \muh \Kc \Sc; add
  macros here only), ref.bib, main.pdf (last build).
- sections/: nomenclature, intro, transport, thermo, stiffness, maxent, coupled, algorithm, verification, thermal_rate, app_nasg,
  app_nucleation, app_phase, app_rates (drafts); conclusions (stub); coupled_faces (draft, NOT \input; build it in a
  scratch copy after thermal_rate). RESTRUCTURE_PLAN.md (session 4 map), backups/.
- notation_table.md: Table A = coupled-note symbols, Table B = old max-ent symbols → coupled equivalent. Where it
  differs from the decisions below, the decisions win.
- Literature extracts: ~/Desktop/lit_extracts/<Author><Year>_<id>.md.
- drivers/ (coupled scheme + verification logs; drivers/coupled_faces = session 7 driver, build in a scratch dir, the
  Bash sandbox cannot write in ~/Desktop), CODE_NOTES.md (code facts), C1_LABEL_MAP.md (old→new tex labels, for repo pointers).
- drivers/thermal_rate/ (s1_checks, s2_drivers, s3_drivers: the thermal_rate.tex drivers, copied 2026-12-21).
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
- B1 (2026-12-15; d_C, 𝓔_k and the NGA2 remark SUPERSEDED 2026-12-18 by Chase): bold τ_k stress, scalar τ_M,T,C; 𝓔_k specific total energy; ONE direction matrix D with
  d_C=[0,−μ̂_I,−1] (maxent says once that the NGA2 inst class iterates with d_C=[−v_l,−e_l,−1]); C diagonal; no B, b,
  D₀, Ĵ; Newton systems K δx=F, K̃ δx̃=F̃, 𝒦 δx̃=F̂; stage stiffnesses 𝒦_MM, 𝒮_T, 𝒮_C with intermediates 𝒦'_ab, F̂'_a,
  F̂''_C; positivity via pivot_K; impedance ρ_k c_k; nucleation and phase-variable derivation → appendices (B4).
- B2a (2026-12-15; θ SUPERSEDED 2026-12-18: Chase's mass carries v_l, e_l; sec_muI rewritten, now in thermo.tex):
  keep the coupled (unsplit) scheme. Detail: history, "Body session B2a".
- B2b (2026-12-15): W confirmed. Algorithm = restore I → frozen exponential step → restore I → end-state check (failure
  returns the start state). Frozen step = exponential Rosenbrock–Euler (Hochbruck2010 eq. (2.47), Thm 2.22).
- B3 (2026-12-16): Sirianni & Re = their test DESIGN on our water pair (methods, not numbers); N_sub equal sub-steps,
  input, default 1; symbols N_sub, ζ, err_tr, err_0 (eq. err_def). Measured: the frozen step is first order in Δt
  asymptotically (𝒦 not the exact Jacobian), first-order part ~1 % of the one-step error; second order with only C finite.
- B4 (2026-12-16): complete evaporation added (app_nucleation, derived, not checked numerically); quadratic
  coefficients a_2,a_1,a_0; free volumes V_l^f, V^f; χ (thermal expansion), K_iso (isothermal bulk modulus); full
  symbol list in history "Body session B4".

## Working method
- Agent ladder (~/.claude/CLAUDE.md): lead (Opus) derives, decides and writes; driver-dev (Sonnet, high) for
  Fortran drivers; paper-reader (Sonnet, high) for any new paper; runner (Haiku, medium) for builds/runs.
- Build in a scratch copy, never in the folder: cp -R ~/Desktop/relaxation_framework <scratch>/build; pdflatex → bibtex →
  pdflatex ×2; grep main.log for 'undefined' and '^!', main.blg for errors; copy main.pdf back.
- Zotero helper: ~/.claude/skills/introduction-writing/scripts/zotero_find.py (fresh --scratch dir per call). Citing
  needs an extract plus a check of the quoted sentence in the PDF text. Papers not in Zotero: fetch via web-fetch,
  copy the PDF to its own scratch folder, pdftotext, then paper-reader.
- No repo edits unless the user says so, no commits; do not edit the AIAA SciTech paper. Doc/handoff updates only when the user says.
