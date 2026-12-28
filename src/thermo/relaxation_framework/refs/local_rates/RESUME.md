# >>> START HERE (2026-12-17): PLAN 1 — S1, S2, S3.1 DONE; PLAN 1 DONE except the open TL check below; next PLAN 2 <<<
Read: this block, then only the session section you are on in PLAN_local_rate_impl.md (sec. 0 rules + sec. 4 session).
Older blocks (inversion film, 2026-11-16 note): RESUME_history.md, by section on demand. Paths under ~/Desktop/local_rates/
unless absolute. Terminology: "interfacial cell", no coined labels.

## Why the switch (user, 2026-12-17)
Our film closures (inversion / strain / hybrid in amrmpcompstag `film_coeffs`) did not work: inversion Nu 7–13 at CPD64;
`bl` 22.6 / 29.9 / 31.1 at CPD 64/128/256 (Churchill–Bernstein 28.1), not converged at 256. The advisor implemented the
same idea in torrens and succeeded: `heat_flux_note.pdf` (resolved flux R_T = Σh with centroid distances; sub-grid layer
d_eff from Frössling/flat-plate δ; least-squares fit of the outer gas flow; implicit two-temperature heat step).
Task: implement his method exactly (split-remix kept), bring it into local_rates.tex, then validate (PLAN 2).
End state (user): when implementation, validation and tex are settled, port the tex into ~/Desktop/relaxation_framework
(PLAN 1 S5) and the user removes this folder; then relaxation + rate calculation live ONLY in relaxation_framework.

## State
- Relaxation framework rewritten by the user: ~/Desktop/relaxation_framework (main.pdf, CODE_NOTES.md). The repo class
  relax_igmix_max_ent_finite = coupled scheme; rates R_M, R_T, R_C are INPUTS (film model removed from the class).
  In amrmpcompstag, `film_coeffs` now feeds diagnostics only; R_T reaches the class through the per-cell amrdata field.
- No code written for the advisor's method yet. Plans: PLAN_local_rate_impl.md (this folder) and
  ~/Repositories/NGA2/examples/gas_over_liq_drop/VALIDATION_PLAN.md (handoff there: validation_handoff.md).

## Decisions (user, 2026-12-17)
D1 both heat-step modes (`framework` default, `implicit` in S3). D2 NO request to the advisor: use PLAN sec. 1
defaults. D3 remove `film_coeffs` + old film keys after S2 works (results → appendix A). D4 rewrite local_rates.tex
(rate_closure.tex → appendix A), scratch build, written for a mechanical S5 port.
D5 (implicit mode face conduction): explicit face flux computed once, g ≤ min(C_i,C_j)/(2·dim), exchange H implicit
(Eq. 3 with q_k explicit) — local, conservative, bounded, one pass. Replaces the "larger-side cap" default (chain).
S1 findings (verified, s1_checks/): (C,m) of the note = fit of Hiemenz/Homann over Pr 0.6–1 with a = tr A (hoop term
in); κ in Eq. 6 = MEAN curvature = curv/2 in 3D (curv in 2D); 3D u_n = −trA/(1+κη)² ∫₀^η erf (exact on spheres),
the plan's 3D u_n formula was wrong (6–30 % off); d_eff = δ g(2d_g/δ) exact for the exponential profile.
Split-remix (s1_checks/test_sr_rate.f90, real NASG max-ent finite class): code passes the cell R_T UNSCALED to the
reactor (amrmpcompstag ~l.3536; write-back l.3599) → heat ×vr. With R_T/vr: exact for gas-minor cells at all Δt;
liquid-minor cells saturate once Δt ≳ τ_r = (C_m⁻¹ + v_d/(v_m C_d))⁻¹/R_T (reactor holds only v_m/v_d of the gas):
VF=0.02, Δt=τ_c → 3 % of the whole-cell heat. Matches the linear formula to 1e-3.
D6 (user, 2026-12-17): work ONLY with `implicit` (whole-cell heat step, M-only relaxation around it; split-remix used
for M only) and validate ONLY in implicit mode. `framework` mode + the reactor saturation above: POSTPONED (open item).

## Done in S1 (2026-12-17)
- notes/advisor_note_extract.md (paper-reader, lead-checked vs PDF text). Lit: only Churchill–Bernstein 1977 in Zotero
  (no PDF); Frössling, Ranz–Marshall, Whitaker, Howarth/Pohlhausen NOT in Zotero → constants verified numerically instead.
  Zotero sqlite gave transient "malformed" errors (retry worked).
- Tex: old tex/pdf kept as local_rates_old.{tex,pdf}. local_rates.tex (elsarticle, framework notation.tex, xr
  \externaldocument{main} for framework labels, \lrlab{}, local eqs L1.. standalone only), lr_ref.bib (lr_note2026,
  lr_Bergman2011), sections/lr_*.tex. Build (runner): copy framework (main.tex, notation.tex, ref.bib, sections/,
  figures/) + local_rates.tex, lr_ref.bib, sections/lr_* into a scratch dir; latexmk main.tex, then latexmk
  local_rates.tex; copy the pdf to local_rates.pdf.
- Symbols approved by the user (sec. 1–3): Σ, h, k_l/k_g (not λ), d_l/d_g, C_{v,k} (framework), τ_T^V=1/(R_T K_TT)
  (K_TT of J_MT_block = note's eq. 2 capacity), ℓ (layer, not δ), d_{g,eff}, 𝒢(x) (not g), c_F/n_F (Frössling), a,
  U_s, L, ν_g, Pr, κ_c (κ_note = κ_c in 2D, κ_c/2 in 3D); also used: T_I, T_∞, η (all free / as in app_rates).
  Avoid: y (NASG appendix), K alone, A (framework σA / bold A), δ, g, α (=VF), λ, C, m, q_l.
- Symbols approved (sec. 4–5, 2026-12-17): n (into gas), x_I, r=x−x_I, η, r_t (note's s), t / t1,t2, U_s vector
  (U_s=|U_s|; plain bold U = modal matrix), Λ (note's A; a=max(0,trΛ)), Ψ(η)=erf(η/2Δx), κ1,κ2 (mean = κ_c/2),
  𝒩 samples, x_f, e_f, u_f, u_max, r_max; ΔT_l/ΔT_g, 𝓗_I=R_TΔt (note's H), 𝓗_{k,f}, w_{k,f}, d_{k,f}, cells i, i_f,
  ΔE_k^cond (note's q_k). Sec. 6 adds Sc (approved).

- Sec. 4–7 written 2026-12-17 (one 7.7 pt overfull in lr_subgrid l.18, left). New checks s1_checks/s1_checks_fit_heat.py → results_fit_heat.txt: D1 closed
  form ∫erf (5e-14); D2 2D quadrature needs 6-pt Gauss–Legendre (1e-6 for −0.2≤κ_cΔx≤1); E1 heat step closed form
  (gap/(1+Δt/τ_T^V) + C-weighted mean) satisfies Eq. 3 to 4e-16 — a generic 2×2 solve is off by 4e-3 of T
  (𝓗/C to 1e14): CODE MUST USE THE CLOSED FORM; E2 random 2D/3D networks (1.7e5 interfacial cells, VF to 1e-6,
  diffusion no. 1e5, Δt/τ 1e8): bounds never violated, energy 4e-16.
- ALL decisions/departures APPROVED by the user 2026-12-17 and listed in tex sec. 7 "Decisions and departures"
  (sections/lr_decisions.tex, 23 numbered items, labels lr_dec_*, each cited in the text as "decision N"). Any new
  choice → add an item there + cite it. Summary: sample box 0<η≤2.5Δx, |r_t|≤2.5Δx in ±3 stencil;
  frame = cell velocity; Λ symmetric (note's count 5); safeguards |𝒩|≥2×unknowns, singular → resolved, concave
  κ_cΔx≤−0.4 (2D)/−0.8 (3D) → resolved, U_s≤u_max, a≤u_max/r_max; cap 𝓗_{k,f}≤min C/(2 dim); w_{k,f} = smaller of
  the two cells' PLIC wetted fractions; d_{k,f} along e_f between phase barycentres; k_k harmonic mean.
- Sec. 6: R_C = ν exactly (same force, units); old direction = d_C − v_l d_M − b d_T, same step when I⊇{M,T},
  differs with finite R_T; Sherwood analogue (Sc for Pr, RC_film with A_I=Σ) as hypothesis.

- Tex layout now: 1 purpose, 2 resolved, 3 sub-grid, 4 fit, 5 coupling, 6 chemical, 7 decisions, 8 verification
  (stub, lr_verification.tex), 9 validation (stub); App. A closures, B old (stubs). 17 pp, clean build (recipe above;
  scratch copy was /private/tmp/claude-501/s/641133324277/scratchpad/lr_build, may be gone: rebuild per recipe).

## S2.1 DONE (2026-12-17): drivers in s2_drivers/ (SPEC_S2.md, results_s2.txt round 3, `make results`)
- Module s2_drivers/heat_rate_tools.f90 (pure, precision only) = the code to port: lr_H, lr_inv_ell, lr_L, lr_deff,
  lr_rate, lr_un, lr_fit. Rate formulas round-off; u_n continuity 1e-11 (3D)/5e-8 (2D); fit algebra 6e-15.
- User decisions 2026-12-17 (tex lr_fit.tex + decisions 8, 9, 14 updated): fit in SURFACE coordinates on the osculating
  circle/sphere of κ_c (eq. lr_frame), NO U_s/a limiter, stencil ±4 (9³ scan, 4 ghost cells).
- Sphere fit vs note acceptance: all pass except e_U at R=5: 0.095 vs 0.09 (5.6 % over; reported, not tuned).
  All 12 planted mistakes caught (some only by C1/C2/driver B). Jet-type test flow fits badly (report only).
## S2.2–S2.3 DONE (2026-12-17, uncommitted): src/amrmpsolvers/heat_rate_tools.f90 + interface_heat_rate.f90
  (get_heat_rate, ±4 stencil, reflect BC mirrored), Make.package, gas_over_liq_drop key `Heat rate : fixed|resolved|
  modeled` (input has `fixed`), HR diag (10 comps, amrviz). Spec: s2_drivers/SPEC_S2_plumbing.md. Smoke (2D, 400 steps,
  modeled): no NaN, 534 interfacial cells, R_T 5e6–3e10 finite, nfit median 15, fallback 3.4 %. mu_g constant (case).
## S3.1 DONE (2026-12-17): drivers s3_drivers/ (SPEC_S3.md, results_s3.txt, notes_s3.txt, `make results` ~70 s)
- D5 (explicit faces, min-C cap) FAILED: slab with gas 1e-3/1e-5 of the interfacial cell lost 44/99 % of the heat at gas
  diffusion no. 1e-3. D7 (user, 2026-12-17) replaces it = method M4 (`net_heat_b4` in s3_drivers/heat_net.f90): face
  interfacial–pure implicit in the interfacial cell jointly with the exchange (a_k, b_k; Q = lr_exchange(a_l,a_g,b_l/a_l,
  b_g/a_g,H_I)), explicit in the pure cell, cap C_pure/(2dim); interfacial–interfacial faces explicit, min-C cap.
  Tex lr_coupling.tex sec. heat step + decisions 15–16 rewritten (eqs lr_Hf, lr_Econd, lr_heat, lr_heat_ab, lr_heat_sol).
- M4 results: aligned slab −1.54/−0.29/−0.03 % (N=2/4/8, note −1.6/−0.40/−0.06); tilted 1:2 mean −6.7/−3.3/−1.6 %
  (N=2/4/8; best offset matches note −4.2/−2.0); nearly empty gas or liquid 1e-3..1e-5: −2.3/−0.6/−0.17 %, independent
  of fraction and D (note −1.6/−2.2/−32). Networks: 0 violations (pure cells: range over their interfacial neighbours'
  rings), energy 6e-18; cap removed → violations. Isolated cell gap 1/(1+Δt/τ) to 1e-15; M-step reopens 3e-4 (note 4 %).
  210k random states + M step: all admissible, energy 2e-16. Present path (conduct_mixed + pT or framework R_T): −22 % on
  the half-filled slab, −99 % with nearly empty gas → the heat step is needed.
- Repo port: apply as ENERGY transfers (Q(3),Q(4)); pure cells after all interfacial cells (one pass, needs T+ of
  interfacial neighbours: ghost fill of T+ or compute fluxes per face from both sides' data).
## S3.2+S4 DONE (2026-12-17, uncommitted): heat step in the repo
- apply_heat_step (interface_heat_rate.f90), lr_kface/lr_Hface/lr_exchange/lr_face_frac (heat_rate_tools.f90), case key
  `Heat step : off|implicit` (input has off), field HQ, monitor <case>_heatstep. get_heat_rate: cycle if kl or kg ≤ 0
  (kg=0 at VF≈0.99998 gave NaN R_T). Smoke 400 steps (scratchpad glod_smoke): clean, ~534 interfacial cells, heat-step
  energy residual 5e-17 relative. Cost: implicit 0.52 s/step vs off 0.36 (+46 %: 2nd relaxation + heat step per
  sub-iteration). S4.1 shock tube skipped (heat step never acts in single-phase cells).
- OPEN for PLAN 2 V0: implicit run TL max 336 K (intermittent, < TG max 351), rhoL min 892 in the same cells; likely
  tiny-liquid interfacial cells equilibrating with the gas (whole-cell exchange; the old reactor path could not, S1),
  but check VF, p, T of those cells vs NASG before trusting it. Timing not yet in tex sec. 8.
## Next: PLAN 2 (examples/gas_over_liq_drop/VALIDATION_PLAN.md, START from validation_handoff.md).
## Open questions for the advisor (NOT sent: D2 = no; kept for reference)
torrens code/patch; data of Fig. 2–3; gas properties of the stream runs (γ, Pr, μ, k, constant or variable); domain,
BCs, start and averaging window for Nu; erf width rationale and the exact sample set; 3D stagnation constants;
face-conductance cap formula; velocity frame of the fit.

(The R_C translation to-do of the journal-task block below is DONE: tex sec. 6, R_C = ν.)
# <<< end START HERE >>>

# >>> JOURNAL-PAPER TASK (item 2 of 3), added 2026-12-07 — START HERE <<<
User request (2026-12-07): "A method for calculating/estimating local thermal and chemical relaxation rate. I don't want a
perfect method. The literature is desperate for this. So any attempt would be worth publishing. ... Desktop/local_rates
... needs you to work on. I think it's currently probably useless." Deliverable like item 1: a readable, honest,
evidence-based PDF (what the method is, what is verified, what is not, how it would be used in the 3D Ms 5.12
shock–drop journal study), plus an implementation proposal for NGA2 (code only after an explicit go).
Context: conference paper (~/Desktop/AIAA_SCITECH_2027/main.tex) estimated τ_T ≈ 1.4 D/U at 100 cells/D from a
stagnation Nusselt number (Nu ≈ 560, ℓ_g ≈ 0.5h, so τ_T ∝ h) and showed instantaneous T overestimates heat transfer
by >1000×; this is the motivating use. Items 1 and 3 live in ~/Repositories/NGA2/src/thermo/cavitation_framework/archive/onset/HANDOFF.md and
~/Desktop/relaxation_framework/PAPER_HANDOFF.md. Item 3 (simultaneous finite M,T,C) consumes the rates produced here.
To do (moved 2026-12-17 from finite_rate_framework/HANDOFF.md): translate the rate law ν·(g_l − g_v) used here into the
coupled-scheme form R_C(μ̂_l − μ̂_v) (liquid minus gas; R_C ≥ 0 is the input of relax_igmix_max_ent_finite).
Status 2026-12-07: NOT started in the journal-task sessions; the 2026-11-16 note below is the last technical state.
Next steps: (1) read local_rates.pdf + this note; (2) honest assessment (is it useful? what is missing for the
shock–drop: compressible/shocked gas film, bow shock, unresolved δ_g ≈ 4 um vs h ≈ 18 um at 100 cells/D);
(3) rewrite local_rates.tex as a readable document (intro via introduction-writing skill, Zotero sources);
(4) propose the NGA2 implementation. Rule: update this block before the session's context runs out.
# <<< end of journal-task block >>>
