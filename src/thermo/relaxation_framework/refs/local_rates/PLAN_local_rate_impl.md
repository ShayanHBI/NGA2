# PLAN 1 — The advisor's local thermal rate in NGA2 (written 2026-12-17)

Source of the method: `heat_flux_note.pdf` in this folder (advisor's note, 2026-12-16, torrens). Companion plan:
`~/Repositories/NGA2/examples/gas_over_liq_drop/VALIDATION_PLAN.md` (PLAN 2, starts when this plan is done).
Relaxation theory, notation and the repo class: `~/Desktop/relaxation_framework/` (main.pdf, CODE_NOTES.md,
PAPER_HANDOFF.md START HERE). The rates are inputs of `relax_igmix_max_ent_finite`; governing.tex eq. rate_P10:
Q = R_T (T_l − T_g), so R_T [W m⁻³ K⁻¹] = Σ h. Use the framework notation everywhere (𝓡_T, F̂, μ̂, liquid minus gas).

Goal: reproduce his method in NGA2 (same equations, same tests, same acceptance numbers) so that PLAN 2 can overlay
our validation results on his. Split-remix stays for nearly pure cells.

**End state (user, 2026-12-17):** after the implementation, the validation (PLAN 2) and the tex are settled and verified,
the local-rate tex is ported into the relaxation_framework tex and the user removes `~/Desktop/local_rates`. From then on,
everything about relaxation, rate calculation included, lives ONLY in `~/Desktop/relaxation_framework` (doc, drivers,
code notes, handoff). Validation cases stay in the NGA2 examples. Session S5 does the port; write all new tex so the
port is mechanical (sec. 3).

## 0. Rules for every session of this plan
- **Token budget.** This plan takes several chats (estimate 4–5). At the end of every session, before context runs
  out, update the START HERE block of `RESUME.md` (≤10 KB: state, next step, open decisions) and move finished detail
  to `RESUME_history.md` (read only by section on demand). Each chat reads START HERE first, then only the section of
  this plan for its session.
- **Agent ladder** (`~/.claude/CLAUDE.md`). The main session must run Opus at high–xhigh effort; if not, say so in one
  line at the start. Delegate without asking per task; pass `effort` from the table; do not pass `model` when the agent
  file sets it. Workers get exact specs (paths, equations, acceptance check) and return numbers/extracts; the lead checks
  every worker result before using it. One grep or a short read: the lead does it itself.

  | Level (cost ↓) | Agent | Effort | Used here for |
  |---|---|---|---|
  | 1 | Lead (main chat, Opus) | high–xhigh | decisions, derivations, tex theory text, specs for workers, judging worker output |
  | 2 | `driver-dev` (Sonnet) | high | standalone Fortran drivers in scratch; repo edits from an exact spec after the user's go |
  | 2 | `general-purpose`, `model: sonnet` | high | Python helpers outside Fortran (figure scripts, PDF data extraction) |
  | 2 | `paper-reader` (Sonnet) | high | faithful extract of the note and of each cited paper |
  | 3 | `lit-scout` (Haiku) | low | locate Frössling, Howarth, Whitaker, Ranz–Marshall, Churchill–Bernstein in Zotero/Consensus |
  | 4 | `runner` (Haiku) | medium | builds, driver runs, latexmk/pdflatex builds, short case runs; numbers only |
  | 5 | `Explore` / `amrex-ref` | (cheap, read-only) | code lookups in NGA2 / AMReX (ghost fills, BC handling, curvature convention) |

  Independent workers may run in parallel (e.g. paper-reader on the note while lit-scout searches).
- Repo rules (NGA2 CLAUDE.md + memory): state the change in 1–2 lines before any edit; repo edits only after the user
  says "implement"; no commits; no background runs without asking; never overwrite run outputs; never edit `input`
  (copy to `input_test`); standalone builds use `-J <absolute scratch path>`; no clamps/guards on the EOS; no flux
  limiting; runtime switches (type field + input key), never compile-time switches; comments 1–2 lines.
- Label every result in the tex: derived / verified (driver named) / hypothesis.

## 1. The method to implement (from the note; numbered as in the note)
A. **Rate** (eq. 1–2): in an interfacial cell, R_T = Σ h, 1/h = d_l/λ_l + d_g/λ_g. Σ = interface area per cell volume
   (`SD`), d_k = distance from the barycentre of phase k (`CL`, `CG`) to the PLIC plane, λ_k = phase conductivity
   (`diffL`, `diffG`). This is the **resolved flux**.
B. **Sub-grid layer** (eq. 4–5): replace d_g by d_eff = δ g(2d_g/δ), g(x) = 1 − (1 − e^{−x})/x;
   1/δ = max(C Pr^m √(a/ν_g), 0.332 Pr^{1/3} √(U_s/(ν_g L))). Frössling: axisymmetric C = 0.5392, m = 0.3825; planar
   C = 0.5707, m = 0.3945. L = radius of curvature, at least one cell. This is the **modeled flux**.
C. **Velocity fit** (eq. 6): per interfacial cell, least squares of a model flow to the gas face velocities within 2.5
   cells, u_t = (U + A s) erf(η/2Δx)/(1 + κη), normal velocity from mass conservation; U_s = |U|, a = max(0, tr A).
   2 unknowns in 2D planar (U, A scalars), 5 in 3D (U ∈ ℝ², A symmetric 2×2). Fallback to the resolved flux when samples
   are too few; the fit may not imply more motion than the samples.
D. **Heat step** (eq. 3): mechanical step first; then, at fixed phase volumes with c_v, an implicit solve per
   interfacial cell for δ_l, δ_g with face conduction q_k implicit and the exchange H = Σ h Δt; then equal pressure
   restored. Face conductances capped so no global solve is needed; temperatures stay within the given range.
E. No phase change in his version (R_C = 0). The Sherwood analogue is future work (sec. 7 of the tex).

### Defaults for what the note leaves open (agreed reasoning, 2026-12-16 chat; replace by the advisor's code if he shares it)
- Face conductance in phase k: G = λ_k × (wetted fraction of the face, phase k) / (distance between the phase-k
  barycentres of the two cells). Implicit on the side with the smaller phase-k heat capacity, explicit on the other;
  cap G Δt ≤ C_k(larger side)/(2·dim). Each face flux computed once and given to both cells (conservative); the
  explicit side is a convex combination → bounded. Lead proves boundedness in the tex before coding.
- Normal velocity: from continuity in surface-normal coordinates, u_n = −(tr A)/(1+κη) ∫₀^η erf(η'/2Δx)/(1+κη') dη'.
  Exact in 2D planar; in 3D with κ = sum of principal curvatures it is the first-order metric. Lead derives in S1.
- Frame: gas velocity minus the interfacial cell's own velocity (one-velocity solver: the cell moves with the liquid).
- x_I = point of the PLIC plane nearest the cell centre; η = n·(x − x_I) (n into the gas), s = t·(x − x_I).
- Samples: faces of the stencil ±3 cells whose two cells are pure gas, with 0 < η ≤ 2.5Δx and |s| ≤ 2.5Δx.
- L = max(1/|κ|, Δx) in 2D, max(2/|κ|, Δx) in 3D if `curv` is the sum of principal curvatures (check sign/convention).
- Safeguards: at least 2× unknowns samples; U_s ≤ max sampled speed; a ≤ (max sampled speed)/max|s|.
- 3D stagnation constants: axisymmetric (C, m) for all 3D cells (his validation drops are axisymmetric). Hypothesis:
  interpolate by the strain ratio of A in general 3D flow — leave as an open item, do not implement now.
- erf width 2Δx: his value, measured for torrens' numerics. Keep it; PLAN 2 measures NGA2's slowed gas layer near the
  interface and reports it to the user (no tuning on the target simulation).

## 2. Where it goes in NGA2
- New module `src/amrmpsolvers/interface_heat_rate.f90` (register in `src/amrmpsolvers/Make.package`): subroutine
  `get_heat_rate(fs,R_T,mode,diag)` fills the finest-level amrdata `R_T` from the solver state: mode = resolved or
  modeled; diag (optional amrdata) stores d_l, d_g, δ, d_eff, U_s, a, number of samples, fallback flag.
  Uses fs fields only (VF, PLIC, CL, CG, SD, curv, U/V/W, TL/TG, RHOL/RHOG, diffL/diffG, viscosity); ghost depth 3 for
  VF and face velocities (amrex-ref: fill-patch of face data next to reflect boundaries).
- Hook: the case calls `get_heat_rate` before `fs%apply_relax_splitremix(...,R_T=R_T,...)`. In the split-remix branch the
  reactor holds vr of the cell: set the reactor's R_T = R_T/vr (was done for hAl/hAg; check it is done for the field).
- Relaxation: `relax_igmix_max_ent_finite` with R_M = huge (leading instantaneous M), R_T from the field, R_C = 0.
  The coupled scheme already does restore-I → frozen step → restore-I (algorithm.tex), i.e. pressure first and equal
  pressure restored, as in the note.
- Heat step D as a runtime option: type field `fs%heat_step` (`framework` = R_T through the coupled class, default;
  `implicit` = his eq. 3 solve) + case key `Heat step`. In `implicit` mode: relaxation with R_T off (M only), then
  `fs%apply_heat_implicit(dt,R_T)` on whole cells (no reactor: the solve is bounded and needs the neighbours), then M
  again through the split-remix path. `conduct_mixed` face fluxes on faces touching an interfacial cell move into the
  implicit solve (no double counting).
- Case keys (gas_over_liq_drop): `Heat rate : inst | tau | resolved | modeled` (tau = fixed τ_T input, inst = R_T huge),
  `Heat step : framework | implicit`. Old `Film model` modes (bl, strain, hybrid) and `film_coeffs`: decision D3.

## 3. The tex (`local_rates.tex`, rewritten; build in a scratch copy, never in this folder)
Becomes THE local-rate document until the S5 port, top to bottom, framework notation, every symbol defined where
introduced (grep notation.tex/notation_table.md for clashes first; no new symbols without the user — framework rule).
Port-ready from the start: elsarticle-compatible, the framework's `notation.tex` macros, one file per section
(`sections/lr_*.tex`, \input by local_rates.tex), bib keys in a separate `lr_ref.bib` that merges into the framework's
`ref.bib` without clashes, labels prefixed `lr_`, figures in `figures/` with the framework figure spec
(PAPER_HANDOFF.md "Figure spec"). Sections:
1. Purpose; the rates as inputs of the relaxation (cite the framework, eq. rate_P10); why a single τ_T is
   mesh-dependent (his sec. 2 argument, derived).
2. Resolved flux: eq. 1–2, the distances, τ_T ∝ Δx² at fixed VF (derived).
3. Sub-grid layer: derivation of d_eff (exponential profile, cell mean over 2d_g; limits d_g and δ), eq. 5 with
   Frössling and flat-plate sources (paper-reader extracts), Pr = 0.7 check against Howarth.
4. Velocity fit: model flow, continuity → u_n (derived), least squares, sample set, safeguards, cost.
5. Coupling with the relaxation: (a) R_T into the coupled scheme, split-remix scaling 1/vr; (b) the implicit
   two-temperature step with conduction, conductance cap and boundedness proof; c_v at fixed volume vs the
   framework's S_T (state the difference; he found K_T-type capacities unphysical when coupled to conduction).
6. Chemical rate, outlook: Sherwood analogue; R_C by the secant of app_rates (eq. rate_secant); translate the old
   ν(g_l − g_v) into R_C(μ̂_l − μ̂_v) (to-do moved here from the framework).
7. Verification (filled in S2–S4). 8. Validation (filled by PLAN 2: overlays with his Fig. 2–3).
Appendix A: earlier closures (inversion / strain / hybrid films from rate_closure.tex, and their results: Nu 7–13 at
CPD64 for the inversion; 22.6/29.9/31.1 for bl at 64/128/256, not converged), short and honest.
Appendix B: the still-valid parts of the old local_rates.tex (two-film droplet cloud, Stefan flux) converted to
framework notation. The old rate_closure.tex stays on disk; the user deletes it.
Attribute the method to the advisor's note (heat_flux_note.pdf); do not invent names or citations.

## 4. Sessions
### S1 — extract, derive, decide, write theory (lead-heavy)
1. paper-reader (high): faithful extract of heat_flux_note.pdf → `notes/advisor_note_extract.md` (all equations,
   test table, acceptance numbers, figure contents, every statement of what is open). Lead checks it against the PDF.
2. lit-scout (low), in parallel: Frössling 1940 (stagnation constants), Howarth (C(c) at Pr 0.7), Ranz–Marshall 1952,
   Whitaker 1972, Churchill–Bernstein 1977; then paper-reader (high) extracts the constants/correlations used.
3. Lead: derivations (d_eff; u_n with curvature in 2D and 3D; conductance cap + boundedness; reactor scaling) —
   each identity checked numerically by a tiny driver-dev driver or python before it goes into the tex.
4. Lead: decisions D1–D4 with the user (below), then writes tex sec. 1–6; runner (medium) builds the pdf.
5. End: update RESUME.md START HERE.
### S2 — rate (resolved + modeled) and the fit: drivers first, then the repo
1. driver-dev (high), scratch drivers, no AMReX/MPI:
   - rate formulas: d_eff limits (thick → d_g, thin → δ) to round-off; R_T for a planar slab against Σλ/d.
   - fit vs an exact flow not built from eq. 6: Stokes stream function of potential flow past a sphere multiplied by a
     radial layer profile (divergence-free), sphere radius 3, 5, 8 cells. Acceptance (his): max error in U_s 0.21,
     0.09, 0.05 of the stream speed; in a 0.15, 0.15, 0.12 of its windward value. Planted mistakes (≥6: sign of n,
     missing curvature factor, wrong erf width, wrong frame, normal-velocity mass error, sample-set error) must each
     fail the test. Separate continuity test of u_n on a curved surface.
   - isolated interfacial cell through `relax_igmix_max_ent_finite` with R_T from the rate: gap follows the class's
     exponential law (framework) to ≤1e-10.
2. User's "implement" → driver-dev (high) does the repo plumbing from the lead's exact spec (module, Make.package,
   hook, 1/vr, case keys); runner (medium) builds the case; lead reviews the diff.
3. Short smoke run (runner, foreground, scratch copy of the case, ≤10 min): no NaN, R_T finite, fallback fraction.
### S3 — implicit heat step (mode `implicit`)
1. driver-dev (high), standalone 1D/2D drivers of eq. 3 with the cap; tests with his acceptance numbers:
   flat slab aligned with the mesh (heat −1.6/−0.40/−0.06 % at 2/4/8 cells per gas diffusion length), tilted 1:2
   (−9.7/−4.2/−2.0 % at 1/2/4), gas filling 1e-3/1e-4/1e-5 of a cell (−1.6/−2.2/−32 %), networks of nearly empty
   cells (temperatures never leave the initial range up to diffusion number 5e4), heat budget (liquid gain = exchanged
   heat to ~1e-8), equal-pressure step on random states (admissible, energy to round-off).
   Run the same tests with the present path (explicit `conduct_mixed` + split-remix + framework R_T): this measures
   whether the implicit step is needed (his explicit version gave 760× the exact heat).
2. User's "implement" → repo plumbing (driver-dev), build (runner), smoke run.
### S4 — integration and handoff to PLAN 2
1. NASG liquid shock tube regression (exact Riemann; density order ≈ 0.8 in his code) — runner on an existing case if
   available, else skip with a note.
2. Cost per step of the fit (runner timing; his ≈ 8 %).
3. Lead fills tex sec. 8 (verification; sec. 7 = decisions list, add new choices there); updates RESUME.md; marks PLAN 1 done in
   `examples/gas_over_liq_drop/validation_handoff.md` START HERE.

### S5 — port into relaxation_framework (after PLAN 2 V4 is done and the user has approved the tex)
1. Lead: content map of the local-rate tex, line by line → target in the framework (like the framework's C1 port):
   theory as a body section after `algorithm` (or merged into `app_rates`; ask the user), verification and PLAN 2
   validation into `verification.tex`, appendix A (earlier closures) and B (old droplet-cloud/Stefan work) kept only if
   the user wants them. Check every symbol against the framework notation rules and `notation_table.md`.
2. Lead ports the text; bib entries into `ref.bib`; figures into `figures/`; the drivers and logs that the text cites into
   `drivers/local_rate/` (driver-dev makes them build from there, runner rebuilds and reruns them: same numbers);
   paper extracts from `notes/`, `papers/` into `~/Desktop/lit_extracts/` (framework convention).
3. Code facts not in the tex → `CODE_NOTES.md`; old → new labels → `C1_LABEL_MAP.md` (or a new map section).
4. Repo pointers (comments only, on the user's word): the new heat-rate module, amrmpcompstag, the gas_over_liq_drop
   case, NGA2 CLAUDE.md and `examples/gas_over_liq_drop/validation_handoff.md` cite framework labels/paths, no
   `local_rates` path left (grep the repo and ~/.claude memory).
5. runner builds main.pdf in a scratch copy (no undefined refs/citations); lead reports what is NOT ported and why.
6. Handoffs: the framework's PAPER_HANDOFF.md gets the local-rate status (START HERE) and the history; memory notes
   repointed to the framework. Then the user removes `~/Desktop/local_rates` (never we). Old run folders (`i3/runs`,
   `stag/`, `estimators/`): the user decides before deleting; list what they contain.

## 5. Decisions for the user (ask at the start of S1; record answers in RESUME.md)
- D1: heat step — implement both `framework` (default) and `implicit` (needed for an exact overlay)? Recommended: yes.
- D2: ask the advisor for the torrens resolved-flux code and the modeled-flux patch, plus the data of his Fig. 2–3.
  If they arrive, they override sec. 1 defaults.
- D3: keep the old film modes (bl, strain, hybrid) as options, or remove `film_coeffs` and its keys (results kept in
  appendix A). Recommended: remove after S2 works (less code in amrmpcompstag).
- D4: tex target = local_rates.tex rewritten (rate_closure.tex folded into appendix A). Recommended: yes.

## 6. Known risks (from the note and our runs)
- Our slowed gas layer next to the interface may be wider than torrens' (pure-gas cells sharing a face with an
  interfacial cell move with the liquid in our one-velocity solver): the fit may then read inside it. PLAN 2 measures it.
- Windward point under-predicted in his runs (local Nu 88 vs 116 at Re 1e4); high-speed recovery temperature not in the
  model; thin liquid films (fit may sample gas across the film). Report, do not patch.
- Pressure waves seen in gas_over_liq_drop (RESUME_history 2026-12-14 block): handled in PLAN 2, V0.
