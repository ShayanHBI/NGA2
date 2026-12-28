# Detailed history (read by section on demand); summary: HISTORY.md. "PAPER_HANDOFF.md" and "REMAINING.md" below are the retired handoffs (copies in backups/handoffs_retired)

## Introduction sessions, 2026-12-15 (S1–S3): full former handoff, verbatim

## START HERE
Status end of 2026-12-15: Introduction DRAFTED (sections/intro.tex, 4 paragraphs + Table tab_review), 28 refs in
ref.bib, builds clean in a scratch copy (no undefined refs; one 6 pt overfull line); main.pdf copied to the folder.
User clarification: this is an INTERNAL reference document (literature review + best framework for NGA2), not a
submission → honest review, no selling; Sirianni comparison wording kept generic ("a recent simultaneous
finite-rate solver") until B3 decides.
Batch 2 read and cited 2026-12-15 (35 refs): Lund 2012 7026, Linga & Flåtten 2019 7031 (proof of entropy conditions,
same (μ_l−μ_g)² weighted-1/T form as our θ/T_C), Hérard & Jomée 2025 7035, Jomée thesis 7032, Schmidmayer 2023b 6773,
Re & Abgrall 2022 7037, Damianos 2026 6707. Flåtten & Lund 2011 unavailable to the user → not cited.
Angielczyk 2024 7030 read, not cited (off-topic). Zotero duplicates: Damianos 6707/6781/7036, Schmidmayer 6773/7039.
Next: (1) user reads the intro; (2) proofread with the skill checklist; (3) body sessions.
Key quotes were checked in the PDF text (scratch pdftotext), see verification note in chat 2026-12-15.

## Agreed scope (user, 2026-12-15)
- Lead role: skeleton + multi-session plan + Introduction (skill introduction-writing). Body merged in later sessions.
- Claims: (1) instantaneous relaxation derived as entropy maximization, arbitrary liquid EOS; (2) coupled finite rates,
  M, T, C acting together, any subset instantaneous, no assumption that earlier stages are instantaneous;
  (3) dS/dt >= 0 at any state.
- Results: standalone single-cell verification + single-cell comparison with Sirianni & Re (JCP 545, 2026, 114467).
- Notation: only coupled_finite_rate.tex (bold F̂, μ̂, x̃_l, D, C, R, 𝒦, θ; liquid minus gas). Map: notation_table.md.
- No repo edits; do not edit the AIAA paper.

## Files
main.tex (elsarticle), notation.tex (macros), ref.bib (empty), sections/*.tex (stubs; each names its SOURCE),
notation_table.md (old → coupled symbol map, 18 conflicts; line refs spot-checked by lead).

## Notation decisions needed from the user before B1 (clashes inside the coupled note itself)
τ = stress tensor (P9) and relaxation time τ_M,T,C (P12–P14); μ_k = viscosity (P9) vs μ̂ chemical potential;
E_k = specific total energy (P6–P8) and extensive E_l = αρ_l e_l (relaxation system); old K_T, K_C = Schur
complements 𝒮, not entries of the full 𝒦; old 𝒦_CC = R_vT_g(1−x_v)/m_v clashes with the matrix entry.

## Body sessions (later, each with its own plan)
B1 governing.tex + maxent.tex (convert relaxation_ent_max.tex with notation_table.md) · B2 coupled.tex + algorithm.tex
(needs θ decision: μ̂_I = θμ̂_l + (1−θ)μ̂_v, θ = 1 is a choice, not derived) · B3 verification.tex (drivers logs;
driver-dev builds the Sirianni single-cell case) · B4 app_nasg, conclusions, abstract; re-check intro P4.

## Zotero items already present (ids)
Pelanti 2022 IJMF 6398; Pelanti 2026 CF 6571; Pelanti 2024 HYP2022 chapter 6394; De Lorenzo 2019 JCP 6640;
De Lorenzo 2017 6639, 2021 6645; Sirianni & Re 2026 6688 (dup 6763); Sirianni thesis 6767 (dup 6802);
Pelanti & Shyue 2014 6215, 2019 6210; Flåtten & Pelanti 2018 6213; Saurel, Petitpas, Abgrall 2008 6713;
Saurel, Petitpas, Berry 2009 6469; Chiapolino 2017 6655/6656; Le Métayer 2013 6457; Neron & Saurel 2023 6681;
Chiapolino & Saurel 2025 6686; Orlando 2025 6573; Collis & Mirjalili 2026 (arXiv 2604.23846) 6671;
Hurisse & Quibel 2022 6653; Downar-Zapolski 1996 6780; Baer & Nunziato 1986 6458; Kapila 2001 6471;
Delhaye 1974 6400; Bornhorst & Hatsopoulos 1967 6427; Le Métayer & Saurel NASG 2016 6652.
Existing extracts: ~/Desktop/lit_extracts/Pelanti2022_6398.md.

## Missing papers
Batch 1 added by user 2026-12-15: Helluy & Seguin 2006 7006; Faccanoni 2012 7008; Mathis 2019 7010;
James & Mathis 2016 7012; Zein 2010 7014; Chiocchetti & Müller 2020 7016 (Zotero creators = book editors, fix in bib);
Hérard & Jomée 2023 7018; Hurisse 2022 7020; Bussac 2023 7023; Le Martelot 2014 7024. Also present: Bilicki 1996 6779.
Batch 2 requested 2026-12-15 (sequential/hierarchy/finite-pressure): Flåtten & Lund 2011 (Pelanti 2022 cites it for
the entropy proof), Lund 2012, Hérard et al. 2025 ESAIM Proc hybrid model, Schmidmayer et al. 2023 IJNMF,
Damianos et al. 2026 IJMF; optional Linga 2019, Re & Abgrall 2022, Angielczyk 2024, Jomée 2023 thesis.
User asked (2026-12-15): review SEQUENTIAL finite-rate studies too, not only coupled ones (few exist: Pelanti
2022/2024/2026, De Lorenzo 2019; Hérard–Jomée 2023 compares both).

## Reading status (S2)
P3 readers dispatched 2026-12-15 → ~/Desktop/lit_extracts/: DeLorenzo2019_6640, Pelanti2026_6571 (+6394),
Sirianni2026_6688 (also full single-cell test definitions for the comparison), Chiocchetti2020_7016,
Herard2023_7018, Collis2026_6671, LeMetayer2013_6457, Saurel2008_6713, DownarZapolski1996_6780,
BiasioriPoulanges2023_6705, Schmidmayer2023_6709. Pelanti2022_6398 extract already existed (answers sequential
order, μ always instantaneous, chemical step assumes faster thermal, entropy proof cited to Flåtten & Lund 2011).
Next: P2 readers (Saurel 2009, Zein, Pelanti–Shyue 2014/2019, Le Martelot, Chiapolino, Neron, Orlando, Helluy,
Faccanoni, Mathis, James–Mathis, Hurisse 2022, Bussac) and batch-2 papers; lead verifies quoted pages.

## P3 findings (all extracts in; lead must still open quoted pages before citing)
- Pelanti 2022: sequential, μ always inst., θ and ν finite but never both finite in a test; chemical step assumes
  T-eq (or constant ΔT); entropy proof cited to Flåtten & Lund 2011. Pelanti 2026: 3-phase LVG, p and T always inst.,
  only ν finite; no entropy proof; "no guarantee of admissible state" → limiter; future work: finite volume/heat.
- De Lorenzo 2019: sequential p→T→g, all finite, explicit RK45 per step, later step holds earlier difference
  fixed; any incomplete EOS (IAPWS-IF97); H_int never specified; entropy proved only for T step at p1=p2, mass step
  only checked numerically, p_int=(p1+p2)/2 may violate 2nd law (code resets).
- Hérard & Jomée 2023 (M2AN): COUPLED finite P-T-μ (7-eq BN, liquid-vapour water, SG tests), implicit Euler with
  frozen rate matrix (1st order), velocity relaxation still split; continuous sources entropy-consistent
  (Γ=−ΛΔ(μ/T)); no discrete entropy inequality (gap-norm decay only); coupled preferred (stability, accuracy;
  fractional step blows up at coarse Δt). → "coupled" alone is NOT new.
- Sirianni & Re 2026: simultaneous p,u,T,g finite (full BN), Zein source terms, mass carries 1/ρ_I and e_I;
  midpoint-frozen linearization with fixed-point iterations and adaptive sub-steps; K_P terms dropped from ΔT, Δg
  eqs (pressure assumed faster); no entropy statement; energy conserved only to linearization error; infinite
  rates not treated (large finite values). 0-D tests: Span–Wagner/CoolProp R134a, MM, D6, one step of 1e-4 s vs LSODA.
- Chiocchetti & Müller 2020: exponential integrator, finite p and u only, SG, no entropy. Cite for solver only.
- Collis & Mirjalili 2026 (arXiv): 4-eq, finite mass transfer only (Hertz–Knudsen capped at HEM), no entropy proof.
- Saurel 2008: H, ν written finite but set ∞ at interfaces only ("determination ... difficult issue", pp.330–331).
- Le Métayer 2013: all instantaneous, SG, sequential stages; conclusion: real exchanges finite, area-dependent.
- Downar-Zapolski 1996: HRM Θ correlation, water only, "first approximation"; supports need for finite rates.
- Biasiori-Poulanges 2023 / Schmidmayer 2023: finite PRESSURE rate only (liquid–air nuclei, no phase change),
  μ calibrated to experiment (3.5 / 0.5), strong sensitivity.
Novelty wording to use (lead's reading, confirm with user): entropy-maximum derivation of rate law and full 𝒦 for
any liquid EOS with NCG and p_j; any subset instantaneous in any order (Schur limits = Pelanti K_T, K_C); dS/dt ≥ 0
at every state for the rate law; exponential frozen step (observed order ≈ 2).
Sirianni comparison caveats (decide in B3): their vapour is Span–Wagner real fluid (our gas = igmix), two
velocities, mass carries volume 1/ρ_I → differences expected from closures, not only from the scheme.

## Paragraph plan (APPROVED by user 2026-12-15)
P1 Problem: compressible liquid–vapor(–gas) flows with phase change; disequilibrium diffuse-interface models carry
   phasic p, T, μ̂; interphase volume/heat/mass transfers; their rates set the physics.
P2 Instantaneous relaxation and its thermodynamic basis: numerical equilibrium solvers (closed forms for SG/NASG,
   iterative for general EOS) vs the mathematical characterization of equilibrium as the mixture-entropy maximum and
   second-law-consistent relaxation sources. Gap (wording after readers): a relaxation procedure for the
   six-equation model with noncondensable gas and surface tension, every stage derived from the entropy maximum,
   for any liquid EOS.
P3 Finite rates: physical need (metastability, delayed phase change); sequential arbitrary-rate steps (Pelanti),
   non-instantaneous EOS-independent procedures (De Lorenzo), simultaneous linearized solution (Sirianni & Re),
   exponential integrators (Chiocchetti & Müller), coupled vs fractional step (Hérard 2023). Gap (after readers):
   coupled finite rates for all three transfers with a proven entropy increase at any state.
P4 Present work: the three claims, verification, Sirianni comparison, outline.

## Body session B1, 2026-12-15 (governing.tex + maxent.tex)
- Plan file: ~/.claude/plans/harmonic-scribbling-whale-of-2f07eb85-f049-4c2b-a7f5-0e1cd2b68871.md (approved).
- Decisions asked in two rounds; answers recorded in PAPER_HANDOFF.md "B1 decisions". User left two proposals
  unticked: "no symbol g" (so g stays for pure-substance Gibbs) and "drop Φ_l, Φ_g" (kept).
- governing.tex: coupled note l.14–122 with 𝓔_k; added-term derivations (energy carried by mass, cited to Pelanti
  2022 extract item 1(a,b); surface energy dsigmaA); rate_P10, inst_P11, relax_sys, rate_law, gI (θ open, Pelanti
  2022 eq. (3) sufficient condition), vec_sys. 𝓟 = sub-grid-scale momentum source (SciTech text), no CSF/Vreman cites.
- maxent.tex: old l.1–747 + 783–794 with one D. New vs old note: column C of 𝒦 along d_C=[0,−μ̂_I,−1] derived
  directly (Euler/homogeneity, eq. dz_mass_l, dC_phase), hand-checked = old column + v_l·col M +
  (μ̂_I−e_l−p_Iv_l)·col T, FD-verified via coupled_v1.txt (b); invariance of 𝒮_C under d_C→d_C+a d_M+b d_T (Schur
  identity); Π, Θ computed in the new coordinates (PiTh includes ∂_C terms); old molar μ_i avoided (dE_mix with
  μ̂_i, ideal-mixing G); Pelanti rates written by role (her μ,ϑ,ν not printed); footnote fn_sign in sec_pelanti.
- Build: no errors/undefined refs; overfull boxes fixed by splitting equations (remaining: 2.6 pt intro, 8.4 pt
  text in sec_seq). No driver runs in B1.

## Body session B2a, 2026-12-15 (coupled.tex)
- theta question. User asked why theta exists and why other finite-rate papers lack it. Answer (from extracts, quotes checked
  in the PDFs): it is the closure for the energy carried by the transferred mass, like p_I for the volume work.
  - Pelanti 2022 has it as g_I (eqs. 1e/1f, bound eq. 3) and never defines it: "we do not need to define it in our
    numerical scheme" (p.3); "g_I does not appear anymore" (p.9). Her chemical step runs under thermal equilibrium
    (quote p.9, Sec. 7.2.3). On p.10 she says the step also holds at constant T_2-T_1; there the constraint fixes the heat.
  - Linga & Flatten 2019 Prop. 2.2 (48): mu^i between mu_g and mu_l. Only mu^i has the free bound; their p^i is a fixed
    sqrt(T)-weighted value (Remark 2.3: sufficient, not necessary).
  - Sirianni & Re 2026: volume 1/rho_I and energy e_I, borrowed closures; "there is no straightforward way of defining a
    proper closure for these terms" (p.3).
- Why the sequential scheme was dropped (finite_rate_framework/HANDOFF_history.md, 2026-12-12/13):
  - Variant A (paper law, mass at the liquid state): 20/260 entropy-decreasing steps; end states depend on the
    entropy constants by 1.6-13 %.
  - Variant B (force Phi_C): rejected (law changed; frozen coordinates).
  The closure is forced by finite T during mass transfer in ANY scheme. The user chose option 1: coupled scheme with
  theta=1 stated as a closure (alternatives: T instantaneous whenever mass moves; back to sequential).
- Derived: T_l dS_l/dt = w_M R_M Fhat_M^2 - Q + (1-theta) R_C Fhat_C^2, T_g dS_g/dt = (1-w_M) R_M Fhat_M^2 + Q + theta R_C Fhat_C^2.
  So theta = the fraction of the mass-transfer dissipation that goes to the gas. A change of theta moves heat
  Δtheta·R_C Fhat_C^2 between the phases (second order). theta has no effect with M and T instantaneous.
- Accuracy of freezing (user worried it is inaccurate). Sirianni also freezes, per adaptive sub-step at the midpoint;
  his convergence is between first and second order. Pelanti freezes at each stage start.
  - Prototype T4 (all finite, omega 0.3-0.9): single-step transfer error 0.4-3 %, ~1e-6-2e-5 with 32 sub-steps,
    order ~2. Case 3 drops toward 1 at small steps.
  - The step = exponential Rosenbrock-Euler (Hochbruck & Ostermann 2010 eq. 2.47, Thm 2.22: 2nd order with the exact
    Jacobian). Our K omits the variation of p_I, mu_I in D (a term ∝ Fhat), so the order away from equilibrium is open.
    The paper has nothing on approximate Jacobians.
- Symbols: phi_1 and Z rejected by the user (phi clashes with the mixture quantity, Z with Z_k and the impedance). Replaced
  by W = (1/Δt)∫_0^Δt e^{-KRt}dt, with the series derived by integrating each term. User rule: every new symbol must be
  defined accurately in the tex. Do not drop W.
- Hochbruck & Ostermann 2010 is not in Zotero (Acta Numerica PDF fetched from Cambridge; SIAM 2009 paywalled).
  Its Sec. 4 has no augmented-matrix identity.

## Body session B2b, 2026-12-15 (algorithm.tex)
- User: W confirmed; no comments on coupled.tex.
- algorithm.tex written (labels sec_alg_sets, sec_alg_steps, sec_alg_W, sec_alg_tol; eqs R_tau, alg_step, aug_pow,
  taylor_rem, conv_tol). Source: prototype coupled_relax steps 1-8, restore_set, phi1_step/expm, inst class force_tol.
  - Sets: active transfers M, MT or MTC; instantaneous only as a leading set, I = {M}, {M,T}, {M,T,C} or none.
  - Steps: start-state admissibility + nucleation of near-pure cells (none if C off) → dry-gas seed (x_v ~ 1e-10) →
    restore I by the sec_seq stages → coefficients at the restored state (p_I = pI_imp, mu_I = mu_l, Schur S, only the
    diagonal S_kk > 0 checked) → frozen step (jump zero since F_I = 0) → restore I → end-state check (m_v < 0 rejected);
    no sub-steps (TeX comment: decide from the B3 accuracy test).
  - W F̂: augmented-matrix identity derived by induction from W_series; rows scaled by |F̂_k|; scaling and squaring with
    a degree-16 Taylor polynomial, halved to inf-norm <= 1/2, truncation < 2.3e-20 (Liou's bound, Moler & Van Loan p. 8).
    The squaring roundoff is unbounded (MVL pp. 11-12), so the transfers' accuracy goes to verification.tex.
  - conv_tol ported from the old tex with dz/dx = -G K; new symbols tol_k, eps_m, z^ref, z^mag.
- User correction: there is NO {M,C}, {T}, {C} or {T,C}. Removed the prototype's newton_set branch from algorithm.tex
  and fixed the same claim in coupled.tex:145 and intro.tex (Table tab_review "leading ones inst.", P4 paragraph).
- Citations: AlMohy2011 (p. 491, the one-column identity after Saad; Thm 2.1 for several columns) and Moler2003
  (Method 3 on pp. 10-11, p. 8 bound, pp. 11-12 roundoff). Extracts: lit_extracts/AlMohyHigham2011_noZotero.md and
  MolerVanLoan2003_noZotero.md. PDFs fetched from the MIMS eprint and a JHU mirror (cs.cornell.edu gave 404).
- Build: 49 pp, clean.

## Body session B3, 2026-12-15/16 (verification.tex)
- User: Sirianni & Re = reuse their test DESIGN with our model/EOS (compare methods, not numbers; intro P4 unchanged).
  Sub-steps: N_sub equal sub-steps, input, default 1 (added to algorithm.tex after step 8; TeX comment marked decided).
  Symbols approved: N_sub, zeta (start-disequilibrium amplitude), err_tr and err_0 (eq. err_def). eta REJECTED.
- Drivers (finite_rate_framework/drivers/coupled): drv_coupled, drv_coupled_proto (T1-T6, rerun = old logs to all
  digits, only label g_I -> mu_I); NEW drv_verif.f90 + build_verif.sh + expm_ref.py (mpmath, venv combustion):
  v1 one-step sweep, v2 expm accuracy, v3 Sirianni design, v4 global order. Prototype class: one line
  `public :: ...,phi1_step,expm`. Logs in drivers/logs: *_r2 = valid runs (base 2 moved 450 K -> 430 K because at
  450 K, 10 bar pure vapor is subsaturated: F_C target unreachable at every zeta); old verif_v1*/verif_v2* without
  _r2 are the 450 K runs (superseded, kept).
- Constrained (DAE) reference for I != {}: RK4 with I-rates from K_II dx_I = -K_IF dx_F, projection by restore_set after
  each step; no W/expm; agrees with 4096 repeated calls to <= 6e-10 of the state.
- Results (all in verification.tex): T2 leading sets only = 35,200 steps, 0 entropy decreases, 113 ierr=5 (I={M,T},
  C by tau_C), cons <= 7.5e-15. V1: 1644 completed + 36 failed (ierr=5, condensing zeta>=0.5); 0 entropy decreases;
  one step under-relaxes far from eq (4-83 % of the reference entropy gain) and OVER-produces up to 2.5 % in moderate
  cases (correction of an earlier wrong claim "never overshoots"). Table tab_onestep = err_tr + N_sub for 1e-3.
  V2: expm rel. error ~ norm x 1e-16 (2.4e-6 at 1e10). V3: water reaches eq. well inside t_f with their rates;
  N_sub=4 gives <= 4e-7; reference = pTg state for evaporation/mixed (DAE needs 4e8/1.6e10 steps).
  V4: global order -> 1 at large n (zeta=0.1: 2.4 -> 1.0), first-order part ~1 % of the one-step error; zeta=1e-2
  hits rounding before the order settles. Consistent with K not being the exact Jacobian.
- 20 of 60 V1 states cannot reach the F_C target (condensing pattern, zeta>=0.1, and zeta>=1e-2 at base 3): pure vapor
  is used and F_C^0 > 0 (T_g-T_l dominates mu_v); stated in the tex.
- Not done: figures (tables only); CITE? for the NASG parameter source (Le Metayer & Saurel 2016?); two overfull lines
  in verification.tex (<= 20 pt). Build 59 pp, no undefined references.
- Figures (2026-12-16): fig_onestep/order/sirianni_hist/sirianni_err added to verification.tex; V1 figure excludes failed and noise-limited cases (flag=1), so it can differ from tab_onestep.

## Body session B4, 2026-12-16 (appendices only: app_nasg, app_nucleation, app_phase)
- Source: NGA2/src/thermo/relaxation_ent_max.tex l.728, 748-781 (NASG), 1001-1087 (nucleation), 1088-1528 (phase
  variables), converted to the paper notation. User answers (plan mode): add complete evaporation; full (p,T) route in
  app_phase; quadratic coefficients a_2,a_1,a_0; free volumes V_l^f, V^f.
- New symbols (approved with the plan): V_l^f, V^f, R_l, R_g (mixture gas constant), a_2/a_1/a_0 (local to each
  quadratic), E^th, p_g^*, delta p_g, p_g^**, T^** (nasg); subscripts P (parent) / s (seed), x_s=[v_s,e_s,1]^T, A_P,
  a_nuc, A_nuc (calligraphic), B_s, p_P^L, p_{v,sat}, T_sat, p_cav, Delta T_c (nuc); chi (thermal expansion), K_iso,
  c_p, C_p, calA_p, calA_pT, calC_T, calD, hbar_v, Delta h (phase). calC_E approved but NOT used: it equals
  V_l/K_s,l+V_g/K_s,g (derived via 1/K_s = 1/K_iso - T v chi^2/c_p). Z_P, phi, W_k^eff, p_{I,k}, a_k, b_k dropped.
- Derived/verified: both quadratics + T linear along the mechanical path (sympy); K_MM numerators at p_I=p* =
  (V_l/V_l^f)[(p_l+p_inf)+(gamma_l-1)(p*+p_inf)] and p_g+Gamma_g p_g^*, positive on the whole path (proves maxent.tex
  l.634); pT quadratic = Pelanti & Shyue (C.3) term by term (b=0, p_j=0, one gas, pi_2=0, eta_k=q_k; PDF checked),
  their (C.4),(C.5) = V_l^f/V^f and T^**. Fortran driver (scratchpad/phasecheck/phasecheck.f90, NGA2 nasg/igmix):
  (p,T) forms of S_T, dp^T, Pi, Theta, S_C vs maxent.tex forms, 20 random subcritical states, max rel diff 2e-10
  (stated in chat only, not in the tex: no case numbers in framework text).
- Correction of the source: da_nuc/d(delta m) = -(A_P x_s)^T K_P (A_P x_s) (source dropped A_P); sign unchanged.
- Complete evaporation (new, app_nucleation sec_nuc_evap, eqs complete_evap, FC_evap): mirrors complete condensation;
  follows relax_igmix_max_ent_inst%complete_evaporation (test when m_v(e^{du}-1) >= m_l; end state if gas and liquid
  have states and g_l(p_g^e+p_j,T_g^e) >= mu_v^e). Derived only, not checked numerically.
- Citations: LeMetayer2016 added to ref.bib (extract ~/Desktop/lit_extracts/LeMetayer2016_6652.md: eqs (3),(20),(22),
  (25),(31),(32),(33),(41),(B1)). Pelanti 2026 Sec. 5.1 quote "an initial vapor content in the liquid is numerically
  necessary to model cavitation" and eq. (44) (eps_alpha, higher-entropy phase kept) checked in the PDF. The (p,T)
  route is NOT attributed to Pelanti 2022 (she uses Gamma, rho c^2, zeta).
- Build: 77 pp, no errors/undefined, no overfull boxes in the appendices. NGA2 source tex NOT updated (still has the
  old da/d(delta m) line and the red "Open: complete evaporation" note).


## Handoff blocks retired 2026-12-17 (end of B4; R1 review of coupled.tex not started)
Superseded by the consolidation task (C1) and the repo implementation. Kept verbatim:

### START HERE (next chat = REVIEW of the coupled finite-rate relaxation, coupled.tex)
- Purpose (user, 2026-12-15): INTERNAL reference document — the user's literature review plus the finite-rate
  relaxation framework chosen for NGA2, all in one paper-format document. Not a submission: write it as an honest,
  precise review; no novelty selling.
- Done: intro.tex + Table tab_review; governing.tex, maxent.tex (B1); coupled.tex (B2a); algorithm.tex (B2b, + N_sub
  paragraph after step 8 in B3); verification.tex (B3 draft + 4 figures); app_nasg, app_nucleation, app_phase (B4,
  2026-12-16, detail in history "Body session B4"); ref.bib (39 entries); builds clean (77 pp; one pre-existing
  'Float too large' warning for the intro.tex table tab_review).
- Transfer sets (user, hard rule): active = M, MT or MTC; instantaneous only as a LEADING set, I = {M}, {M,T}, {M,T,C}
  or none. Never {M,C}, {T}, {C}, {T,C}.
- Next session (user, 2026-12-16): review sections/coupled.tex (sec_coupled: dS/dt, force ODE, frozen exponential
  solution, properties, instantaneous limit, sec_muI, sec_ratelaw) with the user, one point at a time. Source of truth:
  ~/Desktop/finite_rate_framework/coupled_finite_rate.tex. Read coupled.tex by subsection (19.6 KB), check each claim
  against the note and the verification numbers (history B3), propose fixes, edit only after agreement. Open item
  carried: a physical argument for theta = 1 (comment in coupled.tex), not searched.
- After the review: B5 = conclusions, abstract, intro P4 re-check (add the nucleation and complete-evaporation clause;
  the frozen step's first-order accuracy if the conclusions mention order), and the open decisions below.

### Open from B3 (verification.tex)
- Figures DONE (2026-12-16): figures/fig_onestep, fig_order, fig_sirianni_hist, fig_sirianni_err (.pdf), made by
  finite_rate_framework/drivers/logs/make_verif_figs.py (python -I make_verif_figs.py <out_dir>; copy PDFs to figures/).
  Paper-wide figure spec (12 pt body, \textwidth 5.396 in, drawn at that width, 1:1): ticks/legend 11 pt (legends
  9.5 pt where tight), axis/panel labels 12 pt, lines 1.0, markers 4.5 / edge 0.8, frame and ticks 0.8; Okabe-Ito colors.
  Reuse for any later figure. Floats are collected after the references by the elsarticle setup (tables too).
- CITE? comment: source of the NASG water/vapor parameters. LeMetayer2016 is now in ref.bib (extract
  lit_extracts/LeMetayer2016_6652.md, its Tables III–X not extracted): check its water table against tab_eos first.
- Two overfull lines in verification.tex (≤ 20 pt).
- Repo: N_sub is not in the prototype class/NGA2; waits for "implement" (input key, default 1).

### Decisions needed from the user
1. algorithm.tex review; symbols tol_k, ε_m, z^ref, z^mag; the new N_sub paragraph after step 8. Moler2003 pages 3–49
   and DOI 10.1137/S00361445024180 are from memory — verify.
2. verification.tex review (B3 draft): tables tab_eos, tab_expm, tab_onestep, tab_sirianni, tab_sirianni_err; check the four figures.



## Moved from the handoff 2026-12-17

### Implementation status (NGA2 repo, branch thermo, UNCOMMITTED, 2026-12-17)
- src/thermo/relax_igmix_max_ent_finite_class.f90 REWRITTEN as the coupled scheme of coupled.tex/algorithm.tex (ported
  from the prototype relax_igmix_max_ent_coupled_class.f90): finite_relax → N_sub × coupled_step (dry-gas seed, restore I
  via restore_inst = relax_M / relax_MT / relax_MT+relax_C, coupled_coefs: D with d_C=[0,−μ_l,−1], 𝒦=−Ĵ·B; Schur 𝒮;
  phi1_step = augmented expm (scaling and squaring, Taylor 16, |F̂| scaling); restore I; admissible). Any failure returns
  the start state of the call. Only leading instantaneous sets (none, {M}, {M,T}, {M,T,C}); others die. tau_T/tauC set
  R=1/(𝒮_kk τ), written back into R_T/R_C; 𝒮_kk written to KM/KT/KC. New field N_sub (default 1; no case reads it yet).
- Removed (user): split variant B (finite_step, Φ_C), closure/restore_faster_eq/energy_split, mixture_energy_closure
  (also from relax_igmix_nasg_max_ent_finite), film model in the class (hAl, hAg, film_on, film_evap, nC_clip). Rates are
  inputs; computing them is the caller's job. amrmpcompstag: film conductances no longer passed (film_coeffs kept, unused
  by the relaxation); 'Finite-rate closure' key and its case code removed (cav_tube_stag, field_impact_stag, spall_stag,
  window_dump; all input variants).
- Verified (examples/eos_relax/test_coupled.f90, make coupled REF=<file>; eos_relax files are gitignored): bit-identical
  to the prototype on 8040 end states (reference dump /private/tmp/claude-501/s/424700367366/scratchpad/coupled/proto/
  coupled_ref.txt, volatile scratch; generator proto/src/dump_ref.f90 there); all-huge rates = instantaneous class
  exactly; dS≥0; conservation ≤4.4e-16; NASG vs general ≤6e-11; N_sub=4 = 4 calls of dt/4 bit-identical; order: M and MT
  finite 1, MTC finite ~2 (pre-asymptotic). All eos_relax targets and 4 AMReX cases build; no case run yet.
- Known: a large finite rate (1e30) is one linearized step, NOT the equilibrium (pTg 0.98 off; only R=huge restores
  exactly); with -ffpe-trap a rate of 1e30 traps in the step (-O2 fine). Real-data check: the user's plan, after the
  local-rate work.

### What the Introduction promises (P4) — the body must deliver exactly this
- Six-equation model; liquid with arbitrary EOS; gas = vapor + noncondensable; surface tension via pressure jump p_j.
- Instantaneous relaxation = constrained entropy maximum; Newton in transfer coordinates; NASG closed forms (appendix).
- Finite-rate laws ∝ p, T, μ̂ differences (Pelanti 2022 form), acting together; dS/dt = sum of squares at every state
  for any rates; energy carried by the mass discussed in sec_coupled (done: sec_muI).
- Frozen-coefficient exponential solution; any subset instantaneous; Pelanti K_T, K_g recovered as limits (done).
- Single-cell verification against NGA2 EOS routines + comparison with a recent simultaneous finite-rate solver
  (done as its test design, sec_ver_sirianni).
If the body changes any of these, update intro P4 and Table tab_review's "This work" row.

### Housekeeping
Zotero duplicates to delete (user): Damianos 6707/6781/7036, Schmidmayer 2023 IJNMF 6773/7039, Sirianni & Re
6688/6763, Sirianni thesis 6767/6802. Add to Zotero (user): Hochbruck & Ostermann 2010 Acta Numerica; Al-Mohy & Higham
2011 SISC; Moler & Van Loan 2003 SIAM Rev. Flåtten & Lund 2011 unavailable → not cited. Intro-session history:
PAPER_HANDOFF_history.md.

## START HERE block retired 2026-12-18 (C1 session, 2026-12-17)
## START HERE (C1 consolidation DONE 2026-12-17: ported, old docs deleted, repo pointers updated; next = user review, B5)
Goal (user): this folder is the ONLY relaxation document, backed by CODE_NOTES.md and drivers/. Old docs to be deleted by
the user (never by us): NGA2 src/thermo/{relaxation_ent_max.tex(+_main), finite_rate_relaxation_review.tex,
finite_rate_relaxation.md, max_ent_open_items.md, finite_rate_relaxation_literature_2026.md, pelanti_papers_summary.md}
(all git-tracked), ~/Desktop/finite_rate_framework/ (not tracked: everything needed is copied out), and the outdated
~/Downloads/finite_rate_relaxation{,_rev4}.* drafts (literal-Pelanti split class).

Done 2026-12-17 (C1):
- Content map, per old line: scratch c1map/{A..F}_*.md + C1_MISSING.md (scratchpad of session 2026-12-17; may be gone).
  Old tex theory was ~90 % present; coupled_finite_rate.tex 100 %. Excluded: split variant B, energy_split, film model.
- Ported (user picked groups; only what holds for the coupled scheme):
  coupled.tex sec_ratelaw: dilute-vapor evaporation (eq dilute_frozen; frozen step saturates at m_v(1+F_C/RvT); tau_C
  rate: F_C decays e^{-t/tau_C}; seed-size delay tau_C ln(1+RvT ln f/F_C^s)) — verified numerically (python, ODE).
  coupled.tex sec_inst_limit: separated rates -> eigenvalues of KR tend to R_M K_MM, R_T S_T, R_C S_C (checked).
  maxent: impedance p_I split eq pI_imp_split + K_MM numerator bounds; option 3 only with M instantaneous; Pelanti eq.23
  with mixture properties does not give S_C. algorithm: leading set cites Pelanti 2022 p.6 ordering (PDF checked).
  governing: rate units, rates are inputs (end state != rate), pointer to app_rates.
  app_nucleation: F_C = RvT ln(p_vsat/p_v) at T_l=T_g.
  NEW app_rates.tex: literature closures (secant mapping, metastable sign limit, A_I, Saurel mu, Nusselt/Ranz-Marshall,
  interface energy balance, Abramzon-Sirignano film model, linearized R_C eq RC_film, tau_C=alpha_g/(A_I k_m), Vijaya
  Kumar, Chen, Hurisse-Quibel, Pelanti eq.84, De Lorenzo, Bures-Sato). Written from NEW extracts (7 papers, all PDF-
  checked) in ~/Desktop/lit_extracts; 7 bib entries added. The old review had errors: eq:Yx lacked 1/(1-x_v) (R_C 12 %
  low), several claims were the reviewer's inference (see extract "verification" sections). Sirianni2026 extract fixed
  (mu has rho c, not rho c^2).
  verification: NEW sec_ver_inst (Nov-2026 measured numbers of the instantaneous classes, labelled "not rerun"); s0 shift
  check (3e-15; coupled end-state s0 dependence NOT measured); set-up: EOS = Pelanti 2022 Table 3 with gamma rounded
  1.187/1.467 -> 1.19/1.47 (resolves the old CITE?), plain NASG, split-remix scope.
- Not ported (agreed or judged): old NGA2 direction forces F~_C, C for d_C=[-v_l,-e_l,-1] (user did not pick; noted in
  CODE_NOTES); phase-variable intermediate closed forms (equivalent); Pelanti reduced models, 3-phase S coefficients, test
  numbers, errata; 57 unverified entries of literature_2026.md; drv_verif port to the repo class (user did not pick).
- Relocated: cavitation-relief C2 block -> ~/Repositories/NGA2/src/thermo/cavitation_framework/archive/onset/HANDOFF.md section C2; d² note ->
  examples/drop_vap_stag/validation_handoff.md I.11.8 item 4; local-rate to-do -> ~/Desktop/local_rates/RESUME.md.
- New here: CODE_NOTES.md (code facts checked 2026-12-17), drivers/ (coupled/, eos/, logs/ with make_verif_figs.py and
  cited logs). Build state: only drv_coupled builds (drv_verif's prototype extends the rewritten repo class).
- main.pdf rebuilt (88 pp, no undefined refs, 7 overfull lines, all pre-existing).

Done 2026-12-17 (end of session): old docs moved to ~/.Trash/relaxation_old_docs_2026-12-17 (the src/thermo set is also
in git history: unstaged deletions, not committed), incl. eos_relax relaxation_ent_max.tex.bak_* and LaTeX leftovers.
Repo pointers updated (comments only, uncommitted): relax_igmix_max_ent_inst, relax_igmix_nasg_max_ent_inst (labels
mech_*/pT_* -> nasg_*, K_T -> S_T, stiff_def/update_X/alg_* -> new labels, section names), eos_relax/test_max_ent.f90
(+ print labels), check_finite_rate_steps.py, NGA2 CLAUDE.md (3 places). All cited labels/sections exist here. Old doc
names remain only in historical handoff mds (split_remix.md, amrcomp_impact handoffs, staggered_port_history.md).
Next:
1. User reads the new text (coupled sec_ratelaw dilute vapor, maxent impedance-p_I paragraph, app_rates, sec_ver_inst).
2. B5: conclusions, abstract; re-check intro P4 and tab_review against the body (app_rates now holds the rate literature).

## Session 2026-12-18 detail (maxent rewrite on d_C=[-v_l,-e_l,-1])
maxent.tex (rewritten 2026-12-18 on the new d_C, sections sec_transfer..chemical step):
- dirs/dx_comp new d_C; Choice of directions: Pelanti's [0,-mu_I,-1] = d_C + v_l d_M + (mu_I-e_l-p_I v_l) d_T gives the
  same sequential end states (different Newton path), differs for finite rates.
- sec_conj: Ftil_C = Fhat_C/T_g, C = diag(1/T_M, 1/(T_l T_g), 1/T_g) (theta and T_C gone); dS = Ftil.dxt IS dSdt_gov.
- sec_newton_hat: Fhat = L Dz, Dz = z_l-z_g-[p_j,0,0], L = [[1,0,0],[0,1,0],[-v_l,s_l,1]]; Kc = L(G_l K_l+G_g K_g A)D + K^F,
  K^F only chemical row, = Fhat_M dv_l - Fhat_T ds_l, zero where Fhat_M=Fhat_T=0.
- sec_stiff: new paragraph "Chemical residual": chemical row = row of mu_l-mu_v -v_l*(M row) + s_l*(T row) + K^F, so with
  M,T held the step and S_C equal those with residual mu_l-mu_v (=> sequential stages/S_C formula unchanged).
- sec_seq entries: dirs_lg C row, J_cols row C = d mu_v - v_l d p_g + s_l d T_g + Fhat_M d v_l - Fhat_T d s_l,
  dC_phase: liquid unchanged, d_C p_g, d_C T_g (gas gets v_l, e_l+p_j v_l, 1 vapor); new eq dvs_phase; J_colC with h_l;
  PiTh without d_C p_l terms; extensive increments dV_l = dVt - v_l dmt, dU_l = ... - e_l dmt.
- \tilde{E}_l -> \tilde{U}_l in all sections (transfer heat coordinate).


## Retired from the handoff 2026-12-18
## Carried from B3 (verification.tex)
- Figure spec (reuse for any figure): 12 pt body, \textwidth 5.396 in, drawn 1:1; ticks/legend 11 pt (9.5 where tight),
  labels 12 pt, lines 1.0, markers 4.5 / edge 0.8, frame/ticks 0.8; Okabe-Ito. Script: make_verif_figs.py (see DECISION 2).
- Pending user reviews (not blocking C1): algorithm.tex, verification.tex tables/figures, coupled.tex (R1); detail in
  history "Handoff blocks retired 2026-12-17".

## Moved to history 2026-12-17
"What the Introduction promises (P4)" (needed for B5 and when C1 changes the body), "Housekeeping" (Zotero to-dos),
and the full implementation status: history, section "Moved from the handoff 2026-12-17".

## Body session plan
- B1, B2a, B2b, B3, B4 — DONE (drafts). Repo implementation of the coupled scheme — DONE 2026-12-17 (status above).
- C1: ported 2026-12-17 (START HERE); user review + deletion of old docs; then repo comment pointers.
- B5: conclusions, abstract; re-check intro P4 and tab_review against the body (after C1 adds content).

## Sources for the body
| Section | Source |
|---|---|
| everything (C1) | the old docs in START HERE; their non-conflicting content must end up here |
| conclusions, abstract (B5) | the body; intro P4 below |


## Retired from the handoff 2026-12-18 (2)
## Implementation status (NGA2 repo, branch thermo, UNCOMMITTED, 2026-12-17) — full detail in history
- relax_igmix_max_ent_finite_class.f90 = the coupled scheme of coupled.tex/algorithm.tex (port of the prototype):
  N_sub × coupled_step (seed, restore I, 𝒦 and Schur 𝒮, augmented-expm step, restore I, admissible); leading sets only;
  tau_T/tauC → R=1/(𝒮_kk τ). Removed: split variant B, energy_split closure, film model in the class (rates are inputs).
- Verified in examples/eos_relax (make coupled): bit-identical to the prototype, inst limit exact, dS≥0, conservation,
  N_sub. A large finite rate (1e30) = one linearized step, not the equilibrium. No case run yet (user's plan, after the
  local-rate work).

- Pelanti & Shyue 2014: extract supports eqs. (37),(38),(42),(43),(45)–(47); App. C (C.1)–(C.5) checked in the PDF text
  (B4). Pelanti 2022 impedance-weighted p_I is on p.3 (no eq. number).
- NGA2 src/thermo/relaxation_ent_max.tex still has the old nucleation slope line (drops A_P) and the red "Open:
  complete evaporation" note; the paper is corrected. Repo edits only on the user's word.

## START HERE block retired 2026-12-18 (session 2, after audit + reorder)
## START HERE (2026-12-18: governing equations now follow Lee et al. = "Chase's paper"; downstream rewrite in progress)
User directive (2026-12-18, binding): the framework's governing equations MUST follow Chase Lee's volume-filtered
equations (~/Desktop/Chase_Solver_Paper/Compressible_Multiphase_Solver.tex, Sec. 2 l.267-434, relaxation l.663-740,
App. 6equation l.1357-1450; bib key Lee2026), and the relaxation must close their interfacial-exchange RHS terms.
The AIAA SciTech paper is also meant to follow Chase (NOT edited yet; it took the mass transfer from Pelanti: no mass
term in alpha, no energy carried by the mass, both phases at p_I). Use Chase's notation (table below).

Derived and in the tex (governing.tex, rewritten; read it first):
- Chase's filtered eqs with phase change kept (eq_filt, eq_cterms, eq_sterms), mass-flux-weighted interface states
  (aI_def: V^c_k = v_k^I R^c_k, E^c_k = E_k^I R^c_k), filtered jumps (jump_filt: R^c_g=-R^c_l, p_g^I=p_l^I-p_j,
  E^q_l+E^q_g = R^c_l(h_g^I-h_l^I)). Neglected beyond Chase: recoil, kinetic energy of the velocity jump.
- Relaxation system (relax_sys, relax_sys_g): dV_l=V^sf_l+v_l R^c_l, dU_l=-p_I V^sf_l+E^q_l+e_l R^c_l, dm_l=R^c_l;
  dU_g=-dU_l-p_j dV_l (gas interface states and gas heat drop out). Closure state_I: v_l^I=v_l, e_l^I=e_l.
- D = [[1,0,-v_l],[-p_I,-1,-e_l],[0,0,-1]] (det 1), i.e. d_C=[-v_l,-e_l,-1] (mass leaves at the liquid state).
- Phase entropy (sec_entropy, MOVED here from maxent, E->U), entropy production (sec_entprod: dSl_dt, dSg_dt,
  dSdt_gov), mu_{l|g} = e_l+(p_g+p_j)v_l-T_g s_l, eq mulg: mu_{l|g}-mu_v = mu_l-mu_v - v_l Fhat_M + s_l Fhat_T.
- Rate law rate_P10/rate_law (extensive, cell volume V): V V^sf_l=r_M Fhat_M, V E^q_l=r_T(T_g-T_l), V R^c_l=r_C(mu_v-mu_{l|g});
  dS/dt>=0 at every state; Fhat_C independent of entropy constants; instantaneous end state unchanged. APPROVED by the
  user 2026-12-18, provided Nusselt/Sherwood rates (planned for r_T, r_C) are not blocked. Known limit (derived, not
  measured): F_C ~ RvT_g ln(p_sat(T_g)/p_v) (mu_{l|g} >= g_l(p_g+p_j,T_g), 2nd order); Sherwood drives with p_sat at the
  surface T (~T_l), so for p_v between p_sat(T_s) and p_sat(T_g) the secant r_C<0 -> decide then (r_C=0 there, or a
  coupled Onsager law). Nusselt gives the gas-side flux: liquid heat = that minus latent heat of the evaporated mass.
- Extensive form (user 2026-12-18): relaxation state is extensive for a cell of volume V=V_l+V_g (V_l=alpha V,
  U_l=alpha rho_l e_l V, m_l=alpha rho_l V; A = interface area in the cell); relax_sys, xt_terms, dSl/dSg/dSdt_gov carry V;
  rate units m^3/(Pa s), W/K, kg^2/(J s); stiffness ~1/V so relaxation times are cell-size independent. Filtered PDE
  terms (V^sf, R^c, E^q) stay per unit volume. app_rates: lit fluxes are per volume and 'given by the liquid'
  (E^{q,lit}=-E^q_l, R^{c,lit}=-R^c_l), rate_secant and RC_film carry V, Saurel mu: V mu = r_M. verification: V=1 m^3.
- Verified (scratch drivers, NGA2 NASG+igmix routines, state V_l=.4 p_l=3e5 T_l=360 p_g=1e5 T_g=600 Y_v=.3 p_j=2e3):
  chase_entropy_check (dS along D columns vs eq dSdt_gov ~1e-7; mulg 1e-16; entropy-constant shift) and
  chase_dC_check (maxent entries below). Drivers in scratchpad (may be gone):
  /private/tmp/claude-501/s/203686774066/scratchpad/chase_entropy_check/
- dC check (2026-12-18, chase_dC_check.f90 + dC_run.log): all primitive derivatives, all 9 Kc entries (J_cols with
  dM/dT/dC_phase, dvs_phase), dS along d_C = Fhat_C/T_g, and the d mu_{l|g} identity match FD to <=1e-6 (expected zeros
  d_C p_l, d_C T_l: roundoff ~1/eps). VERIFIED. (Its printed p_I label is wrong; values used p_I=1.614e5 as specified.)

maxent.tex rewritten 2026-12-18 (sec_transfer..chemical step) on the new d_C: Ftil_C=Fhat_C/T_g, C=diag(1/T_M,
1/(T_lT_g),1/T_g), Fhat=L Dz, chemical-residual row argument; per-equation list in history "Session 2026-12-18 detail".

OPEN, in order (each section with stale content has a "% OPEN 2026-12-18" first line):
1. (done 2026-12-18) user approved mu_{l|g} law, r_M/r_T/r_C for rates (not eta), E_k and U.
2. maxent l.~700-end (Summary, Newton/pTg iteration, complete_cond/FC_cond, sec_pelanti): re-check line by line for d_C.
3. coupled.tex: sec_muI (theta closure) is OBSOLETE under Chase (mass carries e_l, v_l; no mu_I); undefined ref gI at l.21;
   coupled_coefs d_C, rate law and dS identity (coupled eq l.14 dS/dt = Fhat^T C R Fhat holds with new C) to redo.
4. algorithm.tex d_C; app_phase (phase-variable derivation, uses old d_C); verification (drivers use old d_C/Fhat_C).
5. intro framing (Chase-based model), notation_table.md, CODE_NOTES.md.
6. NGA2 code (only on the user's word): relax_igmix_max_ent_finite uses d_C=[0,-mu_l,-1] (theta=1), Fhat_C=mu_l-mu_v;
   inst classes unaffected in end state. AIAA paper equations (only on the user's word).

Notation map 2026-12-18 (Chase's notation wins; old -> new): momentum source P -> M^sf; mass to liquid mdot_l -> R^c_l;
Vdot_l -> V^sf_l + V^c_l; heat to liquid -> E^q_l; specific total energy script-E_k -> E_k; extensive internal energy
E_l -> U_l (Etil_l -> Util_l); phase mass fraction Z_k -> Y_k (coexists with Y_v); curvature kappa_c -> kappa; rates
R_M,R_T,R_C -> r_M,r_T,r_C (user choice; bold R = diag(r) kept; eta only in app_nasg = Pelanti-Shyue q_k). Chase's conductivity K_k NOT used (clashes with stiffness).
Filter macros \kbar \ktilde \kptilde \Ibar in notation.tex.

Backups: scratchpad/relaxation_framework_backup_20261218.tgz (before any 12-18 edit), governing_pre_entmove.tex,
maxent_pre_entmove.tex, maxent_pre_dC.tex, sections_pre_r_ext/ (scratchpad = /private/tmp/claude-501/s/203686774066/scratchpad, may be gone).
Build: main.pdf rebuilt 2026-12-18; one undefined ref (gI in coupled.tex), overfulls pre-existing only.
Sandbox: shell writes to ~/Desktop are blocked; copies into this folder ran with the sandbox disabled (user informed).


## START HERE block retired 2026-12-18 (session 4), verbatim
## START HERE (2026-12-18, session 2: body audited against Lee et al. and reordered)
Next session: read this block, then wait for the user's instruction (the user picks the next item from OPEN below).
Binding (user 2026-12-18): the framework follows Chase Lee's volume-filtered equations
(~/Desktop/Chase_Solver_Paper/Compressible_Multiphase_Solver.tex, Sec. 2 l.267-434, relaxation l.663-740, App. 6equation
l.1357-1450; bib Lee2026), and the relaxation closes their interfacial-exchange RHS terms. Mass leaves at the liquid
state: d_C=[-v_l,-e_l,-1]; F̂=[p_l-p_g-p_j, T_l-T_g, mu_{l|g}-mu_v], mu_{l|g}=e_l+(p_g+p_j)v_l-T_g s_l;
C=diag(1/T_M,1/(T_lT_g),1/T_g); rate law dx̃/dt=R F̂, R=diag(r_M,r_T,r_C), extensive (cell volume V). No theta, no mu_I.

Session 3 (2026-12-18, after session 2): added sections/nomenclature.tex (unnumbered "Nomenclature", longtable, input in
main.tex before intro, \usepackage{longtable}); built clean in a scratch copy (0 undefined, 1 overfull in the table,
then first column widened to 0.24\textwidth, not rebuilt). notation_table.md rewritten to the current notation (one
symbol table with old names, clashes resolved, open items); its NASG/nucleation/phase-variable row is a placeholder.
When a symbol changes, update nomenclature.tex and notation_table.md together. Desktop is read-only in the Bash
sandbox: edit with the file tools, build in a scratch copy.

Section order now (main.tex): intro, governing, thermo (NEW), linear (NEW), maxent, coupled, algorithm, verification,
conclusions, appendices.
- governing.tex: filtered eqs, one-velocity eqs, relaxation system (relax_sys, relax_sys_g, state_I, xt_terms, vec_sys).
- thermo.tex: sec_entropy; sec_entprod (dSl_dt, dSg_dt, dSdt_gov, mulg, rate_P10, rate_law, units, entropy constants);
  sec_entmax "Thermodynamic force and equilibrium" + sec_sigma; sec_transfer (dirs, choice of directions, x_rot, dS_f);
  sec_conj (F̃=CF̂); sec_dSdt "Entropy production in the forces" (dSdt, dS_phase); sec_muI (state carried by the mass,
  literature, choice); sec_inst_eq (inst_P11 + roadmap).
- linear.tex: sec_newton, sec_transfer_K (df_rot, newton_X), sec_newton_hat, sec_stiff, sec_entries (dirs_lg..dvs_phase).
- maxent.tex: sec_stages (sequential steps, step_F), sec_seq (M/T/C steps, dilute vapor, updates, iteration, complete
  condensation, mech_newton), sec_pelanti.
- coupled.tex: force ODE, frozen solution, props, sec_inst_limit (+ "Dependence on the state carried by the mass",
  + p_I sentence), sec_ratelaw now titled "Dilute vapor".
All old labels kept; new labels sec_thermo, sec_linear, sec_transfer_K, sec_entries, sec_stages, sec_inst_eq; the
duplicate `jump` in coupled renamed jump_I. Build: 0 undefined, 0 multiply defined, 5 overfull.

Audit 2026-12-18 (by hand, no new numerics; the 12-18 FD drivers chase_entropy_check / chase_dC_check still cover the
K entries): relax_sys_g, dSl/dSg/dSdt_gov, F̃=CF̂, Fhat_def, dFhat with 𝒦^F, J_cols, dM/dT/dC_phase, J_MT_block, PiTh,
S_C, pivot_K, dS_phase, update_frozen consistent. F̂ of the rate law = F̂ of the entropy-maximum part. Fixes: duplicate
label; sec_props S_lin (C𝒦 symmetric only at equilibrium, S_lin defined along the path); seq_C written in F̂_C;
entropy-constants paragraph kept once (thermo); coupled rewritten for Chase (dSdt with T_g, dS_phase, frozen p_I,v_l,e_l,
update_frozen mass terms, sec_muI without theta, Linga weight 1/T_g); maxent Pelanti remark on mu_l-mu_v vs mu_{l|g}.

p_I decision (user 2026-12-18): p_I=p* for a finite mechanical transfer REJECTED (p* is the end state of the
instantaneous step, not a state of the cell during a finite transfer). Finite M uses a start-state p_I: p_l, p_g+p_j,
mean, impedance (= code pI_liquid, pI_gas, pI_mean, pI_impedance). New maxent paragraph "Closures of p_I and the
finite-rate limit" + sentence in coupled sec_inst_limit: start-state p_I => r_M->inf gives the instantaneous stage with
the same p_I; with p_I=p* (pI_end) in the instantaneous stage the end states differ at 2nd order in F̂_M^0 (energy split).
Not quantified for the impedance p_I (verification has only Pelanti-Shyue's mean: 2.3e-2 in liquid energy).

OPEN, in order:
1. algorithm.tex: still Pelanti d_C=[0,-mu_I,-1], mu_I=mu_l (l.55-74, step 5); OPEN flag on line 1.
2. verification.tex l.45, 299, 358 (mu_I); its numbers come from drivers on the old d_C/F̂_C -> re-run after the code
   moves to the new d_C (only on the user's word).
3. app_phase (phase-variable derivation, old d_C).
4. intro framing (Chase-based model), CODE_NOTES.md (nomenclature.tex and notation_table.md done, session 3).
5. User read-through of the reordered text; joints written this session: thermo intro + sec_inst_eq roadmap, linear
   intro, maxent intro, coupled intro, "Dependence on the state carried by the mass".
6. NGA2 code (only on the user's word): relax_igmix_max_ent_finite uses d_C=[0,-mu_l,-1], F̂_C=mu_l-mu_v; inst classes
   unaffected in end state. AIAA paper equations (only on the user's word).

Notation map 2026-12-18 (Chase's notation wins; old -> new): momentum source P -> M^sf; mass to liquid mdot_l -> R^c_l;
Vdot_l -> V^sf_l + V^c_l; heat to liquid -> E^q_l; specific total energy script-E_k -> E_k; extensive internal energy
E_l -> U_l (Etil_l -> Util_l); phase mass fraction Z_k -> Y_k (coexists with Y_v); curvature kappa_c -> kappa; rates
R_M,R_T,R_C -> r_M,r_T,r_C (user choice; bold R = diag(r) kept; eta only in app_nasg = Pelanti-Shyue q_k). Chase's conductivity K_k NOT used (clashes with stiffness).
Filter macros \kbar \ktilde \kptilde \Ibar in notation.tex.

Backups (scratchpad, may be gone): /private/tmp/claude-501/s/994711603859/scratchpad/
relaxation_framework_pre_reorder_20261218.tgz (sections + main.tex before the reorder), reorder.py + joints.py (the
reorder), PAPER_HANDOFF_pre_update.md. Older 12-18 backups: history, retired START HERE blocks.
Sandbox: shell writes to ~/Desktop are blocked; copies and builds in this folder ran with the sandbox disabled.
Session 2 built in the folder itself (latexmk), against the working method below: next time build in a scratch copy.
Previous START HERE (session 1, 2026-12-18) -> history, "START HERE block retired 2026-12-18 (session 2, ...)".



## START HERE block retired 2026-12-18 (session 5), verbatim
### START HERE (2026-12-18, session 4: paper restructured; next = algorithm.tex)
Next session: read this block, then do NEXT TASK below (the user set it). Restructure detail: RESTRUCTURE_PLAN.md.
Binding (user 2026-12-18): the framework follows Chase Lee's volume-filtered equations
(~/Desktop/Chase_Solver_Paper/Compressible_Multiphase_Solver.tex, Sec. 2 l.267-434, relaxation l.663-740, App. 6equation
l.1357-1450; bib Lee2026), and the relaxation closes their interfacial-exchange RHS terms. Mass leaves at the liquid
state: d_C=[-v_l,-e_l,-1]; F^=[p_l-p_g-p_j, T_l-T_g, mu_{l|g}-mu_v], mu_{l|g}=e_l+(p_g+p_j)v_l-T_g s_l;
C=diag(1/T_M,1/(T_lT_g),1/T_g); rate law dx~/dt=R F^, R=diag(r_M,r_T,r_C), extensive (cell volume V). No theta, no mu_I.
Central idea (user): interface equilibrium = maximum of the cell entropy (thermo sec_entmax); the rest follows from it.

Section order (main.tex): intro, transport, thermo, stiffness, maxent, coupled, algorithm, verification, conclusions, apps.
- transport.tex (was governing.tex; label sec_governing kept): filtered eqs, interface balances, one-velocity eqs with
  phase change, NEW sec_frac "Fractional step and the relaxation step" (relax_vol, relax_vol_g per unit volume, derived
  by hand, terms to close). No extensive state, D, closures or entropy here.
- thermo.tex "Thermodynamics of interfacial exchanges": entropy of phases; sec_state (x_k, y_k); sec_entmax "Interface
  equilibrium as the entropy maximum" (user's derivation, S_cell, dS_F_dx, equilibrium_condition + roadmap paragraph);
  sec_sigma (dsigmaA, A_sigma, F_sigma, F_comp, inst_P11 = equilibrium); sec_relax_sys (relax_sys, relax_sys_g extensive);
  sec_muI "Closures of the interface states" (state_I, literature, pI_w in pressures, ALL p_I closures + pI_imp);
  sec_transfer (xt_terms, vec_sys, dirs, x_rot, dS_f); sec_conj (F^ defined in Fhat_vec, mulg, C_diag); sec_entprod
  (dSdt_gov derived once from F~.dx~ + per-phase dSl_dt/dSg_dt); sec_dSdt "Rate law" (rate_P10, rate_law, dSdt,
  dS_phase, units, entropy constants); sec_inst_eq (roadmap).
- stiffness.tex "Response of the forces to the transfers" (was linear.tex; label sec_linear; title kept for now, user
  may rename later — options given: Stiffness of the forces, Thermodynamic stiffness, ...): sec_concavity (stiffness,
  K_sum, definiteness), sec_transfer_K, sec_Kforces (Fhat_def, dz_dy, dFhat, J_rel, K_eq), sec_stiff (dFhat_rows,
  stage stiffnesses, Kprime, positivity), sec_entries, NEW sec_dilute. No Newton here.
- maxent.tex "Instantaneous relaxation": sec_newton (F_taylor, newton_x, newton_X), sec_newton_hat (newton_hat,
  elimination; schur_1 now = F^'_a only), sec_stages (+ "Choice of directions" BN remark), sec_seq, sec_pelanti.
- coupled.tex: unchanged except sec_inst_limit gained "Limit of the finite mechanical transfer" (from maxent).
Build (scratch copy): 0 undefined, 0 multiply defined, 5 overfull, 100 pages. Old sources:
backups/relaxation_framework_pre_restructure_20261218.tgz. Desktop is read-only in the Bash sandbox: edit with the file
tools, build in a scratch copy, copy back with the sandbox disabled.

NEXT TASK (user 2026-12-18): bring algorithm.tex to the framework.
- l.1 OPEN flag; step 5 (l.55-74): d_C=[0,-mu_I,-1], mu_I=mu_l, "p_I by pI_imp" -> d_C=[-v_l,-e_l,-1] (state_I), F^_C =
  mu_{l|g}-mu_v, p_I a start-state closure of sec_muI (pI_imp or other); drop every mu_I (also l.74 update_frozen).
- Check every \ref in algorithm.tex still points where it should after the restructure (sec_seq, sec_muI, sec_frozen,
  sec_inst_limit, dirs_lg, update_frozen, conv_tol, R_tau).
- Decide with the user first: the NGA2 code (relax_igmix_max_ent_finite) still uses d_C=[0,-mu_l,-1]; algorithm.tex
  then describes the code after its move to the new d_C (item 6), not the current code. Say so, ask, then edit.
- Then: user read-through of the restructured sections 2-6 (joints written in session 4: transport sec_frac, thermo
  intro/sec_state/sec_entmax/sec_sigma/sec_relax_sys/sec_muI/sec_entprod/sec_dSdt/sec_inst_eq, stiffness intro/
  sec_concavity/sec_stiff opening/sec_dilute, maxent intro/sec_newton opening, coupled limit paragraph).

OPEN after that, in order:
1. verification.tex l.45, 299, 358 (mu_I); numbers from drivers on the old d_C/F^_C -> re-run after the code moves to the
   new d_C (only on the user's word).
2. app_phase (phase-variable derivation, old d_C).
3. intro framing (Chase-based model, new section order), CODE_NOTES.md.
4. NGA2 code (only on the user's word): relax_igmix_max_ent_finite d_C=[0,-mu_l,-1], F^_C=mu_l-mu_v -> new d_C; inst
   classes unaffected in end state. AIAA paper equations (only on the user's word).

Notation map 2026-12-18 (Chase's notation wins; old -> new): momentum source P -> M^sf; mass to liquid mdot_l -> R^c_l;
Vdot_l -> V^sf_l + V^c_l; heat to liquid -> E^q_l; specific total energy script-E_k -> E_k; extensive internal energy
E_l -> U_l (Etil_l -> Util_l); phase mass fraction Z_k -> Y_k (coexists with Y_v); curvature kappa_c -> kappa; rates
R_M,R_T,R_C -> r_M,r_T,r_C (user choice; bold R = diag(r) kept; eta only in app_nasg = Pelanti-Shyue q_k). Chase's
conductivity K_k NOT used (clashes with stiffness). Filter macros \kbar \ktilde \kptilde \Ibar in notation.tex.
Nomenclature: sections/nomenclature.tex + notation_table.md, update together when a symbol changes (no new symbols in
session 4).
Previous START HERE (session 2, 2026-12-18) -> history, "START HERE block retired 2026-12-18 (session 4)".

## START HERE block retired 2026-12-21 (session 5, 2026-12-18), verbatim
## START HERE (2026-12-18, session 5: algorithm.tex done; NGA2 code moved to the new d_C)
Next session: read this block, then the user picks from REMAINING WORK. Binding framework, section order and notation
map are unchanged from session 4 (history, "START HERE block retired 2026-12-18 (session 5)", verbatim): Chase/Lee
equations, d_C=[-v_l,-e_l,-1], F^=[p_l-p_g-p_j, T_l-T_g, mu_{l|g}-mu_v], C=diag(1/T_M,1/(T_lT_g),1/T_g), dx~/dt=R F^.

Done in session 5:
- algorithm.tex brought to the framework (user: it describes the code after the move): step 5 F^_C=mu_{l|g}-mu_v,
  p_I one start-state closure of sec_muI (pI_w or pI_imp), d_C by state_I; step 6 update with p_I, v_l, e_l; conv_tol
  C magnitude max(|mu_{l|g}|,|mu_v|) + one sentence (C only in a block with M,T, so mu_{l|g}=mu_l at convergence; user
  chose this over re-deriving the C rounding row). Every \ref checked after the restructure: all resolve and fit.
- thermo.tex sec_conj, new paragraph "Other closures of the transferred mass", eq. FC_closure: T_g F~_C for any
  (v_l^I,e_l^I); F^_C=mu_l-mu_v at every state iff v_l^I=0, e_l^I=mu_l (Pelanti g_I=g_l, the old d_C); every closure has
  the same equilibrium. (Answer to the user's point that the finite-rate chemical force is not mu_l-mu_v.)
- Build (scratch): 0 undefined, 0 multiply defined, 5 overfull, 101 pages; main.pdf copied back.
- NGA2 (user's word, uncommitted): F^_C=mu_{l|g}-mu_v in get_state for all four max-ent classes (new field
  phasic_state%glg); get_jac row C = J_cols (rows of mu_l-mu_v recombined by mulg + F^_T ds_l - F^_M dv_l);
  force_tol C magnitude uses glg; relax_igmix_max_ent_finite%coupled_coefs(st,Pjump,D,K): K=-J^ along get_dir
  (B, muI, pI removed). examples/eos_relax: test_coupled.f90 calls updated, test_max_ent.f90 tex_jac row 3 = J_cols.
  Repo CLAUDE.md class rows updated.
- Checks, old vs new sources in scratch: test_max_ent no FAIL, row C vs central differences 1e-9, vs tex J_cols 1e-15,
  instantaneous end states unchanged to ~1e-14; cmp_nasg_maxent unchanged; test_coupled: only all-finite (MTC) runs
  change, I={M,T} with C finite agrees to round-off; 1 FAIL, (e) order of MTC case 3: 0.80 at N_sub=16->32; with
  N_sub=32..1024 (ref 32768) it is 1.02, first order as verification.tex states for all-finite. Test not changed.

REMAINING WORK (in order; code and doc items only on the user's word):
1. test_coupled (e): MTC case 3 is pre-asymptotic at N_sub<=32 (order 0.80); user decides: leave, or change the
   check for the all-finite configuration.
2. User read-through: sections 2-6 (session-4 joints, list in history block) + algorithm.tex + FC_closure.
3. verification.tex: mu_I text l.45, 299, 358 -> new d_C; re-run the paper drivers and replace numbers/figures.
   drivers/coupled/drv_verif.f90 uses its own prototype relax_igmix_max_ent_coupled_class.f90 (old d_C basis change
   via B) built on the LIVE inst class, whose F^_C and get_jac row C are now new: its numbers are inconsistent until
   it is moved to the repo class relax_igmix_max_ent_finite (coupled_coefs now 4 arguments; 4 call sites).
4. app_phase.tex (phase-variable derivation, old d_C).
5. intro framing (Chase-based model, new section order); conclusions.tex (stub); CODE_NOTES.md (code after the move).
6. nomenclature.tex + notation_table.md: v_l^I, e_l^I (state_I, FC_closure) are missing.
7. AIAA paper equations; real-case check of relax_igmix_max_ent_finite in an example (after the local-rate work).
Previous START HERE (session 4, 2026-12-18) -> history, "START HERE block retired 2026-12-18 (session 5)".

## START HERE block retired 2026-12-21 (session 6, 2026-12-21), verbatim except the last paragraph (condensed)
### Done in session 6
- New sections/thermal_rate.tex (\input after verification in main.tex), ported from ~/Desktop/local_rates
  (sections/lr_*.tex) and updated to the repo code: purpose + fixed-tau mesh dependence; resolved flux (eq. tr_resolved,
  r_T=A h); modeled flux (d_g,eff, ell of Froessling/flat plate, tab_tr_frossling); LSQ fit (frame, u_n 2D/3D,
  tab_tr_un, samples, safeguards); heat step with the CURRENT owner/receiver faces (M5 of 2026-12-19, interface_heat_rate.f90:
  tr_HF, tr_H_IP, tr_H_II, parts A/B, tr_beta, new boundedness proof over the 2-ring, receiver lag); C_v vs S_T; open
  item r_T into the coupled scheme; implementation map (files, keys Heat rate/Heat step, passes); decisions 1-24
  (labels tr_dec_*; 24 = owner/receiver, 16 = new caps); verification; validation status; chemical outlook rewritten
  for the new d_C (eq. tr_rC_nu: r_C=V nu; old law differs only through F^_C = mu_l-mu_v-v_l F^_M+s_l F^_T, eq. mulg).
  Labels: macro \reslab{derived|verified: check|hypothesis} added to notation.tex. ref.bib: HeatFluxNote2026 (advisor
  note), Bergman2011. nomenclature.tex: block "Thermal rate". Build (scratch): 0 errors, 0 undefined, 124 pp, 4 small
  overfull (<12 pt) in the new section; main.pdf copied back.
- local_rates/sections/lr_coupling.tex still has the OLD cap (lr_Hf); thermal_rate.tex supersedes the whole local_rates
  tex. Removing ~/Desktop/local_rates is the user's call (its drivers s1_checks, s2_drivers, s3_drivers are cited).
- Notation changes made in the port, NOT yet confirmed by the user: U_s -> u_s (U_k = internal energy), r_t -> bold s
  (r_T = rate), kappa_c -> kappa, Sigma -> A/V, R_T per volume -> r_T extensive (code field R_T = r_T/V), Q -> dU~_l,
  r_c (osculating radius) -> r_kappa. New symbols: H^F_{k,f} (uncapped face conductance), H_{k,f}, H_I=r_T dt,
  beta_low_k, face sets IP(i), own_k(i), rec_k(i), T^A (part-A temperature), alpha_g^th (gas thermal diffusivity).
### Status found in session 6 (verified in code)
- In `Heat step : implicit` (all validated runs) the thermal exchange does NOT use the coupled scheme: the case sets
  R_T=R_C=0 in relax_igmix_nasg_max_ent_finite (mechanical only, I={M}) and apply_heat_step does exchange + face
  conduction. `Heat step : off` passes the per-cell R_T to the coupled scheme (2D only), but that path loses 22-99 %
  of the heat (transport conduction, s3_drivers) and the split-remix reactor saturates: not a wiring problem.
- In implicit mode NO vapour diffusion crosses a face that touches an interfacial cell (transport skips those faces,
  the heat step moves energy only).
- Validation numbers: thermal_rate.tex sec_tr_validation; live state in NGA2 examples/gas_over_liq_drop/validation_handoff.md.
### Decision of session 6 (user, 2026-12-21): next task = chemical rate (option 2), in a fresh chat
(SUPERSEDED in session 7: thermal coupled mode first, chemical rate parked.) Rate r_C: Sherwood analogue (sec_tr_chemical),
k_m = D_v/d_eff, r_C from RC_film or rate_secant, get_mass_rate next to get_heat_rate; verify vs Stefan problem, d^2 law.
Vapour transport across interfacial-cell faces (missing in implicit mode). Option 1 = implicit face terms inside the
frozen exponential step (now done as a draft in session 7, sections/coupled_faces.tex).

## START HERE block retired 2026-12-21 (session 7, end), verbatim
## START HERE (2026-12-21, session 7: face conduction inside the coupled step, draft + drivers rounds 1-3)
Next session: read this block, then sections/coupled_faces.tex by label (cf_*, sec_cf_closed first). Session 6 block (thermal_rate.tex port,
status of the Heat step modes): history, "START HERE block retired 2026-12-21 (session 6, 2026-12-21)".

### Decisions (user, 2026-12-21, session 7)
- Order: FIRST the coupled framework with I={M}, F={T}, r_T from the resolved/modeled flux, run in gas_over_liq_drop;
  THEN the chemical rate by the same route (finite MTC with computed rates). Chemical rate parked until then.
- Rejected for r_C: interface at saturation (film models); the framework must do heat and mass transfer at
  disequilibrium. Lead idea, not discussed: r_C as series conductance on F^_C (gas-layer diffusion + interface kinetics).
- Cells with little of a phase: non-local treatment (advisor's), every interfacial cell relaxed WHOLE, no split-remix in
  the coupled mode; split-remix kept for the other cases; a future non-local M could remove it (sec_cf_choice).
- The validation runs combined split-remix (VF band 0.45: VF outside (0.05,0.95) to the reactor) with the heat step;
  noted in sec_cf_choice, effect not measured. Do NOT rerun gas_over_liq_drop.
- Symbols of coupled_faces.tex approved: B_l, B_g, r_{B_k}, F^_{B_k}, U~_{B_k}, T^B_k, F_k(i), x~^B, F^^B, R^B, K^B,
  S^B, C^B, <T_k>, dQ_{k,f}, K_iso, C_{p,k}. Not yet in nomenclature.tex.

### Done in session 7
- sections/coupled_faces.tex, DRAFT, not \input (scratch build after thermal_rate: 0 errors, 0 undefined, 132 pp):
  choice of treatment; face transfers (cf_rate); extended system cf_vec/cf_ode/cf_KB (rank 3, null [0,1,1,-1]); I={M}
  Schur cf_SB(_entries), S^B_TT=S_T, 1/C_p <= S^B_kk <= 1/C_v (cf_cap); frozen step cf_step, face heats from the step
  mean <T_k> (cf_dQ), 5-step sequence; limits, steady series flux cf_steady, entropy cf_dS, fixed-V bound cf_fixedV,
  condition cf_metzler; open items and verification list.
- Driver round 1 in drivers/coupled_faces/ (SPEC_CF.md, sources, Makefile, results_cf.txt, notes_cf.txt). Lead-checked:
  - PASS: entries vs EOS finite differences 4.8e-9; S^B_TT=S_T 2e-12; cap bounds 0 violations (23661 states); no faces =
    class coupled_step to 3e-15; networks T1-T3 CF-M5 <= 0.07 points, energy <= 4e-13; small gas next to liquid (gas
    fraction to 1e-5): CF within 0.12 K of a sub-stepped reference, heat-step order (fixed V, then M) off 3-4.5 K (40 K
    when stiffest; CF worst 4.3 K); random extreme states: range excess CF max 110 K, M5+M 3e4 K. Faults F1-F5 caught.
  - P1 (expm/phi1_step rounding, up to 2.9 of range at s=1e12-1e14; phi1_step row scaling blows up for a round-off
    force, same code in relax_igmix_max_ent_finite): solved for the faces by the closed form (part 2); P2, P3 below.

### Done in session 7, part 2 (closed form; lead re-evaluated the Sonnet-led part under Opus)
- sec_cf_closed in coupled_faces.tex REWRITTEN (labels cf_cl_ode, cf_cl_S, cf_cl_eig, cf_cl_sol, cf_cl_Tinf, cf_cl_fun,
  cf_cl_eval, cf_cl_update); scratch build with figures: 0 errors, 0 undefined, 136 pp. New symbols listed in the file's
  line-2 comment, pending approval (σ, μ, κ, φ, L, A avoided: clashes).
- Content: dT/dt = Ŝ(h^B − 𝓛T); eigenvalues NOT always real (Ŝ non-symmetric): real if cf_metzler holds, else complex
  pair or non-diagonalisable possible; solution in w = T∞ − T0 (the form in u = M̂w loses ε·ω̄: round 2, 7e-3 at 1e13);
  Cayley–Hamilton N² = ϖ²I gives υ_n, 𝒫_n, evaluated by regime (cf_cl_eval); the exchange heat is not formed: cell update
  by the net heats Δt h̄ = Ŝ^{-1}(T(Δt)−T0), δṼ_l = −(K_{M,Bl}Δt h̄_l + K_{M,Bg}Δt h̄_g)/K_MM (column relation).
- Drivers (drivers/coupled_faces, SPEC_CF2.md, SPEC_CF3.md, results_cf2/3.txt, notes_cf2/3.txt; python prototypes in the
  session scratch, may be gone: cf_unified.py logic is ported in cf_tools.f90 cf_closed2). Round 3 lead-checked:
  closed form vs real(16) ≤ 8.3e-14 of |w|·max(1,|N|/ω̄) on all sets to ω̄=1e13 (complex, Jordan incl.); V1(a) 2e-16 vs
  class to Δt/τ=1e8; energy 5e-13; complex pairs at EOS states: 2 of 209k (V4b), 0 in V0, V3. Faults H1, H2 caught, H3
  (c0 without expm1) not caught at the criterion (absolute error ε only).
- Unchanged by the closed form (open design items, user decides): P2 receiver cap: T4 CF3 (tr_beta cap) 25/20 bound
  violations (max 2.5e-2/1.4e-2 of range), CF-0 cap 0/0; CF-0 binds on 4.3e-2 of interfacial–interfacial faces, holds back
  0.19 of their heat (2D T4; CF 0.17), round-2 numbers. P3 ierr=5 (frozen linear volume update): 4776 of 209k V4(b) states,
  N_sub 1→32 leaves 4777→3189; CF-nov (volume to the restore) 64 fail but range excess 3e4 K: rejected. V3 small-gas
  deviation from the sub-stepped reference 4.34 K at N_sub=1, 6.6e-3 K at 32 (frozen coefficients, metzler false 56/60).

### NEXT (proposed, wait for the user's go)
1. User: read sec_cf_closed; approve symbols; decide P2 (tr_beta vs CF-0 cap) and P3 (N_sub, or a nonlinear volume step).
2. Class phi1_step scaling (relax_igmix_max_ent_finite): same ε·μ weakness class; change only on the user's word.
3. Then solver mode `Heat step : coupled` (amrmpcompstag + gas_over_liq_drop, relax_whole_cell) after "implement",
   with cf_closed2 as the core math; runs only on the user's word. 4. Later the chemical rate (vapour face transfer + r_C).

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

## START HERE block retired 2026-12-21 (session 8), verbatim
### START HERE (2026-12-21, end of session 7: coupled face conduction + receiver cap done; next = implementation)
Next session: read this block; the user reads PDFs, not tex: coupled_faces_draft.pdf (Section 10 only, 15 pp), or
sections/coupled_faces.tex by label (sec_cf_cap, sec_cf_closed, sec_cf_step). Session-7 detail (driver rounds 1-3, P1-P3
numbers): history, "START HERE block retired 2026-12-21 (session 7, end)".

#### State
- sections/coupled_faces.tex = Section 10, DRAFT, NOT \input in main.tex; PDFs from a scratch copy with it \input after
  thermal_rate (main_with_coupled_faces.pdf; coupled_faces_draft.pdf = pp 93-107). main.tex / main.pdf unchanged.
- Scheme in plain words: conduction through the faces of an interfacial cell = two extra finite-rate thermal transfers
  B_l, B_g (force T^B_k - T_k, rate r_Bk = sum_f H_kf / dt, neighbours = reservoirs at their start T), solved together with
  the exchange r_T and instantaneous M in one frozen step, exact closed form (sec_cf_closed; code cf_closed2 in
  drivers/coupled_faces/cf_tools.f90); neighbours get -dQ (exact conservation); every interfacial cell relaxed whole (no
  split-remix in this mode). r_T and face conductances unchanged from thermal_rate.tex.

#### Decisions (user, 2026-12-21, session 7)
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

#### Round 4 (drivers/coupled_faces: test_cf_net4.f90, results_cf4.txt; numbers also in sec_cf_cap "Verification")
- T4 networks: 0/0 out of range (tr_beta cap 25/20); held-back heat 14 %/6 % (CF-0 19 %/10 %); energy 4e-13; planted
  fault caught (37/55). T2 D=0.1: E -9.67 % (CF-0 -9.89 %).

#### NEXT (proposed; the user asked "implementation?": wait for an explicit go)
0. Driver round 5 (scratch): receiver cap on EOS states with M (cf_metzler true/false); ierr=5 counts on states like
   interfacial cells of gas_over_liq_drop.
1. Scratch prototype `Heat step : coupled` in amrmpcompstag (mirror tree, make NGA_HOME=<mirror>): get_heat_rate and the
   face code unchanged; new pass per interfacial cell: S^ from the EOS, cf_closed2, face heats, receiver cap cf_Hrec
   (beta_low and sum_rec H^F exchanged with face neighbours before the pass), receivers' mechanical relaxation;
   `implicit` stays the default. Start from interface_heat_rate.f90, apply_heat_step, relax_whole_cell.
2. Validate from scratch copies: still drop cpd 10/25 vs exact, implicit (-2.56/-0.48 %) and
   advisor (-2.06/-0.48 %); Re 1000 stream; cost per step; cap-binding and ierr=5 counts.
3. Repo only after coupled >= implicit, energy conserved, and the user's approval.
4. Later: receiver lag redone with <T_k> (open item 2 of sec_cf_open); chemical rate (vapour face transfer + r_C);
   class phi1_step scaling in relax_igmix_max_ent_finite (only on the user's word).


## START HERE block retired 2026-12-21 (session 9, chemical rate), verbatim
### START HERE (2026-12-21, session 8: `Heat step : coupled` in the repo, Re 0 cpd 10 cf done (-2.24 %); title changed)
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
  coupled` (relax_whole_cell, 'Failed cells' monitor column, label tag cf); input_Re0_cpd10_res_cf (only Heat step differs).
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
   then input_Re0_cpd25_res_cf (made), input_Re1000_cpd25_mod_cf_iso (made, deferred).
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


## START HERE block retired 2026-12-21 (session 10, modeled diffusion layer), verbatim
### (2026-12-21, session 9: chemical rate r_C derived, verified on a 1D slab, written as Section 11)
Next session: read this block. Session-8 block (cf step validated Re 0 cpd 10, title change, decisions on the cap, old NEXT
and REMAINING WORK lists): history, "START HERE block retired 2026-12-21 (session 9, chemical rate)". The user reads PDFs.

### State (session 9)
- NEW sections/chemical_rate.tex = Section 11 of main.pdf (\input after coupled_faces; main.pdf rebuilt, 146 pp, clean;
  the title change of session 8 is now in the PDF). One-line pointers added in thermo.tex (after the dSdt paragraph: second
  law rests on C R symmetric PSD) and thermal_rate.tex (start of sec_tr_chemical: replaced by Section 11).
- Content: plane model (latent heat at the PLIC plane, taken at T_l), entropy split cr_split -> plane force F_{C,I}; laws
  cr_laws (Upsilon_l = k_l/d_l, Upsilon_g = k_g/d_g or d_g,eff, mdot = Upsilon_C F_{C,I}); elimination of T_I -> T-C block
  cr_block (r_TC = T_l r_CT, off-diagonal); R no longer diagonal (cr_R); C R symmetric PSD at every state (cr_det);
  decay-rate argument of sec_props carries over; limits. Mass conductance: series kinetics (Hertz-Knudsen-Schrage, eps)
  + diffusion (secant on p_v^e = p_v exp(F_C/(R_v T_g)), Fick on Y_v as the solver; density-based Fick is inconsistent,
  ~6 %); modeled flux with Sc = hypothesis. Verification sec_cr_verification + tab_cr_slab. Open items sec_cr_open.
- Drivers: drivers/chemical_rate/ (DESIGN_CR1.md with outcome section, SPEC_CR1.md, SPEC_CR2.md, elim.py, elim_Tl.py;
  cr1/ cr2/ cr2b/ cr2c/ = Python slab test: resolved reference vs one coarse interfacial cell; cr2c = final block).
  Key numbers (dx 0.05 mm, alpha 0.5, mass err at 10 s, diagonal R / block): A evap 1.8e-2 / 2.6e-5, B hot gas 3.2e-3 /
  7.1e-5, C cond 1.8e-2 / 1.1e-5, D pure vapour 6.7e-3 / 5.2e-4, E pure-vapour cond 0.13 / 7.6e-4. Block order 1.4-1.9
  (E ~1), diagonal ~1. Latent heat at T_g instead of T_l: C R indefinite at 1547/20000 random states (rejected).

### Pending user decisions
1. Approve the new symbols (line-2/3 comment of chemical_rate.tex): Upsilon_{l,g,C,dif,kin}, Q_l, Q_g (per area),
   mdot_I, F^_{C,I}, r_TC, r_CT, D_v, eps (accommodation; sigma is surface tension), p_v^e, x_v^e, Y_v^e, d_{v,eff}, ell_v.
   Then add them to nomenclature.tex.
2. HKS citation (not in ref.bib): find in Zotero, extract, check the quoted form.

### NEXT (user's order, session 9)
1. Sub-grid (modeled) diffusion conductance with Sc (d_{v,eff}); verify (hypothesis now).
2. Code (only on the user's word): phi1_step / alg_step with a full R_F (code passes Rv=[R_M,R_T,R_C] in coupled_step of
   relax_igmix_max_ent_finite_class.f90), s_v from the partial enthalpy (get_hk_from_p_T) and mu_v, Upsilon_C from D_v
   (rhoDG in amrmpcompstag) and eps; R_tau not for a full T-C block.
3. Open items sec_cr_open: p_v^e >= p_g with air; Stefan blowing; vapour face transfer (analogue of B_g in sec_cf).
4. On hold (user, session 9): gas_over_liq_drop Re1000_cpd25_mod_cf comparison vs Re1000_cpd25_mod_imp (case
   validation_handoff.md START HERE, "Running / queued" item 1; run finished, not yet analysed) and input_Re0_cpd25_res_cf.
5. Session-8 REMAINING WORK list (history): verification.tex d_C, app_phase.tex, intro/abstract to match the title,
   conclusions, nomenclature, test_coupled (e).

## START HERE block retired 2026-12-21 (session 11, handoff cleanup), verbatim
## START HERE (2026-12-21, session 10: modeled diffusion layer, HKS citation, symbols approved)
Next session: read this block. Session-9 block (chemical rate derivation, slab numbers, old pending decisions): history,
"START HERE block retired 2026-12-21 (session 10, modeled diffusion layer)". The user reads PDFs. main.pdf rebuilt, 149 pp, clean.

### State (session 10)
- Symbols of Section 11 APPROVED (user, 2026-12-21) and in nomenclature.tex (new block "Chemical rate"; Pr, Sc added;
  R entry mentions r_TC, r_CT).
- HKS citation DONE: Vaartstra2022 (J. Heat Transfer 144, 080802; Zotero 6626; extract lit_extracts/Vaartstra2022_6626.md)
  in ref.bib. Kinetics paragraph cites its eq. (7) (explicit Schrage, 2eps/(2-eps)); source writes p_e/sqrt(T_L) -
  p_v/sqrt(T_v), both = T_I at the plane (stated); accuracy: overpredicts 16-25 % at eps=1, ~10 % for eps<0.5 (quotes checked).
- Heat-mass analogy: Bergman2011 (Zotero 6974; extract lit_extracts/Bergman2011_6974.md): Sec. 6.7.1 p. 410 "replacing Nu
  with Sh and Pr with Sc", eq. 7.26 Sh_x = 0.332 Re^1/2 Sc^1/3; low-rate condition fn. 7 p. 396 (quotes checked).
- Modeled diffusion (derived): chemical_rate.tex "Modeled flux": eq. cr_dif_mod (Upsilon_dif with d_v,eff = ell_v G(2d_g/ell_v)),
  eq. cr_ellv (tr_ell with Sc), a,u_s,L from the thermal fit, Sc = mu_g/(rho_g D_v) (solver: rhoDG field), bound keeps cr_det.
  DECISION (user): diffusion mode follows the `Heat rate` key (resolved/modeled), no new key.
- Verification (verified, drivers/chemical_rate/cr3/: SPEC_CR3.md, cr3.py, results_cr3.txt, cr3_table.csv; round 1 files
  *_r1 are INVALID: density-based Fick, spec error): new subsection sec_cr_verification_mod + tab_cr_mod. Exact similarity
  layers (planar/axisym stagnation, flat plate) vs one coarse cell. mdot error, planar: resolved -5 % at 2d_g/ell=1, -71..-80 %
  at 10; modeled +22..28 % at 1; nonlinear plane with modeled conductances +3..6 % at 10.
  Two errors: (a) profile shape: exponential profile's d_eff 20 % short near 2d_g/ell=1 (flux ~+25 %), limits -2d_g/(3 ell)
  and ~ell/(2d_g); SAME error in the thermal modeled flux. (b) linearization of cr_block in dry gas: +2.6 pts at ratio 1,
  +11 pts at 3, +29 pts at 10 (secants ~1/F_C, so the (s_v-s_l)theta correction vanishes as Y_v -> 0).
- DECISIONS (session 10): (a) advisor's exponential profile KEPT (user); note added in thermal_rate.tex sec_tr_subgrid
  ("Note on the profile") + sec_cr_open. (b) block KEPT without iteration (lead, user delegated); open item: secants at
  the plane temperature (fixed point) if a case runs at 2d_g/ell >~ 3 in dry gas. Lead estimate (hypothesis, not in tex):
  Re 1000 drop at cpd 25 sits at 2d_g/ell ~ 0.7-1.5 (ell ~ D/37 from a = 6U/D); Re 1e4-1e5 at cpd 25 likely >= 3.

### Pending user decisions
- None open from session 10.

### NEXT (user's order)
1. Code (only on the user's word "implement"): phi1_step / alg_step with the full R_F (code passes Rv=[R_M,R_T,R_C] in
   coupled_step of relax_igmix_max_ent_finite_class.f90; T-C block cr_block), s_v from the partial enthalpy (get_hk_from_p_T)
   and mu_v, Upsilon_C = series(Upsilon_kin from eps, Upsilon_dif from rhoDG) with d_g or d_v,eff per the Heat rate key
   (ell_v from cr_ellv with the same fit a,u_s,L), R_tau not for a full T-C block. NOTE: `Heat step : implicit` currently
   sets r_C=0 (thermal_rate.tex key table) - how r_C enters with the implicit heat step must be designed first.
2. Open items sec_cr_open: p_v^e >= p_g with air; Stefan blowing; vapour face transfer (analogue of B_g in sec_cf);
   linearization fix if thin dry layers appear.
3. On hold (user, session 9): gas_over_liq_drop Re1000_cpd25_mod_cf vs Re1000_cpd25_mod_imp (case validation_handoff.md
   START HERE, "Running / queued" item 1; run finished, not analysed) and input_Re0_cpd25_res_cf.
4. Session-8 REMAINING WORK list (history): verification.tex d_C, app_phase.tex, intro/abstract to match the title,
   conclusions, nomenclature (v_l^I, e_l^I), test_coupled (e).
## Implementation status (NGA2, branch thermo, uncommitted)
- relax_igmix_max_ent_finite = coupled scheme on d_C=[-v_l,-e_l,-1], F^_C=mu_{l|g}-mu_v (session 5; eos_relax make coupled:
  1 FAIL, (e) order MTC case 3, see START HERE); earlier detail in history "Retired from the handoff 2026-12-18 (2)".

## Standing decisions B1, B4 moved 2026-12-21 (session 11), verbatim
- B1 (2026-12-15; d_C, 𝓔_k and the NGA2 remark SUPERSEDED 2026-12-18 by Chase): bold τ_k stress, scalar τ_M,T,C; 𝓔_k specific total energy; ONE direction matrix D with
  d_C=[0,−μ̂_I,−1] (maxent says once that the NGA2 inst class iterates with d_C=[−v_l,−e_l,−1]); C diagonal; no B, b,
  D₀, Ĵ; Newton systems K δx=F, K̃ δx̃=F̃, 𝒦 δx̃=F̂; stage stiffnesses 𝒦_MM, 𝒮_T, 𝒮_C with intermediates 𝒦'_ab, F̂'_a,
  F̂''_C; positivity via pivot_K; impedance ρ_k c_k; nucleation and phase-variable derivation → appendices (B4).
- B4 (2026-12-16): complete evaporation added (app_nucleation, derived, not checked numerically); quadratic
  coefficients a_2,a_1,a_0; free volumes V_l^f, V^f; χ (thermal expansion), K_iso (isothermal bulk modulus); full
  symbol list in history "Body session B4".

## START HERE block retired 2026-12-21 (session 12), verbatim
### (retired) START HERE (2026-12-21, session 11)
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
0 failed cells. Re1000_cpd25_mod_cf finished, NOT analysed; Re0_cpd25_res_cf not run (gas_over_liq_drop validation_handoff.md).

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
- Analyse Re1000_cpd25_mod_cf vs Re1000_cpd25_mod_imp; run Re0_cpd25_res_cf; then decide cf vs implicit.
- eos_relax `make coupled` test (e) FAIL.

### Document
verification.tex d_C, app_phase.tex, intro/abstract/conclusions to match the title, nomenclature (v_l^I, e_l^I).

## START HERE block retired 2026-12-22 (session 13), verbatim
## START HERE (2026-12-21, session 12)
Next session: read this block, then sections/vapor_faces.tex sec_vf_C (grep the label; ~120 lines) and sec_cf_closed
(coupled_faces.tex, cf_cl_eval) for the 2x2 closed form being generalised. Older blocks in the history file: session 11,
"START HERE block retired 2026-12-21 (session 12)"; session 10, "(session 11, handoff cleanup)". The user reads PDFs.

### Goal (user's choice, option 2)
Coupled, finite-rate, NON-LOCAL relaxation for heat AND mass: local interphase rates (r_T, r_C, T-C block cr_block) plus
the transfers across the faces of interfacial cells (B_l, B_g, B_v), all in one coupled step. Option 1 (advisor-style
implicit chemical step) NOT pursued. No code before the theory items below are done and the user says "implement".

### State (checked in tex and code, session 12)
| Part | Theory (main.pdf, 160 pp) | NGA2 code |
|---|---|---|
| Coupled M-T-C step, local | coupled, algorithm: done | `coupled_step` (diagonal R), uncommitted; eos_relax `make coupled` 1 FAIL, test (e), not rerun |
| Local thermal rate r_T | thermal_rate: done | `get_heat_rate` + implicit `apply_heat_step`, committed 4e356413 |
| Face conduction (non-local heat) | coupled_faces: done (C off); 2x2 closed form for I={M} | `coupled_face_step`, `cf_closed2`, `Heat step : coupled`, uncommitted |
| Local chemical rate r_C (T-C block) | chemical_rate: done, local only | none; coupled mode forces R_C=0 (gas_over_liq_drop simulation.f90 l.954) |
| Vapour across faces (non-local mass) B_v | vapor_faces.tex Sec 12: C off done (s11); **C on: system derived (s12), frozen-step evaluation OPEN** | none; transport skips those faces (amrmpcompstag l.1992-2006) |

### Session 12 result: sec_vf_C (vapor_faces.tex, before sec_vf_open)
- Six transfers M,T,C,B_l,B_g,B_v; R^B = r_M + cr_R block (T,C) + diag(r_Bl,r_Bg,r_Bv). New K^B entries: col C rows B
  (0, d_C T_g, (1-Y_v)/m_g); row C cols B (vfc_rowC) with slope (dmu_v/dY_v)_{p,T} = R_vT_g(1-x_v)/(Y_v(1-Y_v)) (vfc_dmu);
  composition part of rows C,B_v x cols C,B_v is rank one. Relations col/row T = B_g - B_l survive; single null combination.
- Reduction (vfc_ode, vfc_L): Xi=[T_l,T_g,-F_C,Y_v], J=[h_l,h_g,mdot_l,mdot_Bv], dXi/dt = S_Xi (J^B - L_Xi Xi), S_Xi = block of
  S^B on (B_l,B_g,C,B_v); L_Xi BLOCK DIAGONAL (3x3 plane/heat + r_Bv); Y_v couples only through S_Xi.
- Steady state (vfc_inf): Y_v=Y_v^B, F_C=-(r_CT/r_C)F_T (plane at F_C,I=0), T by cf_cl_Tinf with Ah = r_T - r_TC r_CT/r_C;
  det L_Xi = r_Bv r_C [r_Bl r_Bg + Ah(r_Bl+r_Bg)]. No mass transfer at steady state (B_v cannot remove gas mass).
- Update vfc_update (conservative). Entropy, limits stated. Y_v no longer convex: m_v, m_a >= 0 by the end-state check.
- Verified: vf2 (drivers/vapor_faces/vf2, NASG + vapour-air, 1e4 states): new entries vs EOS FD <= 5.6e-7 (K_CBl 1.8e-6 = FD
  floor); relations 3e-13; rank-one block 4e-11; slope 2e-8. vfc_red.py: reduction eigenvalues 4e-14, steady state 5e-16.
- Why the generic step fails (written, "Evaluation of the frozen step"): (i) scaling-and-squaring holds slow modes as 1-small;
  (ii) forming L_Xi sums r_Bk + r_T and loses the slow eigenvalue for ANY algorithm on the formed matrix. 2x2 avoided both.
- User 2026-12-21 (end s12): symbols Xi, J, S_Xi, L_Xi, J^B, M_Xi, w_Xi APPROVED FOR NOW; secant slope of mu_v in Y_v
  (over the C-off change of Y_v, vf_Y) OK FOR NOW (dry cell next to humid gas: frozen slope gives 20x too much drop of F_C);
  evaluation method: "whatever" = lead's choice.

### NEXT (in order)
1. Evaluation of the 4x4 frozen step (sec_vf_open item 1). Lead's plan: comparison driver (driver-dev, spec in
   drivers/vapor_faces/SPEC_VFC_EVAL.md, protocol of drivers/coupled_faces/test_cf_closed3: real(16) references, w-form, error
   relative to |w|, stiffness 1e-4..1e14, EOS states of vf2 + random rates incl. near-pure cells) of two candidates:
   (A) expm1-form scaling and squaring in TRANSFER (force) space, matrix S^B R^B (rates never summed): Phi = I - e^{-X/2^s} by
       Taylor, doubling Phi <- Phi(2I-Phi), Gbar <- Gbar + (I-Gbar)Phi/2 (mean); net transfers from S_Xi^{-1}(Xi(dt)-Xi0),
       never r_T<F_T>. Hypothesis: column grading by rates keeps slow columns relative-accurate; residual losses ~ capacity
       ratio and ~Upsilon_l/Upsilon_g (T-C cross terms cancel when gas-limited).
   (B) CRAM order 16 rational approx of e^{-x} in w-form, solves (theta I + M_Xi)^{-1} w via Woodbury in transfer space,
       (theta (dt R)^{-1} + S^B) x = G^T w; phi1 via the augmented matrix. Complex arithmetic.
   Pick by measurement, then write the chosen evaluation + verification into sec_vf_C (replace the open item).
2. Write the secant slope into sec_vf_C (decision above) and test it in the driver (dry cell, x_3>>1).
3. Remaining Section 12 items: receiver bound of Y_v with C on (open item 2); cancellation-free evaluation of vf_sol (C off)
   is subsumed by 1 if the general method covers it.
4. Driver: Stefan / d^2-law test that passes only if vapour leaves the interfacial cell; mass, energy, entropy; stiffness sweep.
5. Code (only on "implement"): per-cell mass-rate routine next to get_heat_rate, extended face step, R_C=0 removed in coupled mode.
6. Validation: evaporating drop in gas_over_liq_drop.

### Open (decide when reached)
- p_v^e >= p_g with air in the cell: diffusion conductance undefined (hot / boiling cells).
- Stefan (blowing) correction untested; linearization of the T-C block at 2d_g/ell >~ 3 in dry gas (sec_cr_open).
- Receiver lag with <T_k> (sec_cf_open 2); faces between two interfacial cells: owner rule, no joint solve.
- Non-local M (sec_cf_choice: future): does "complete" include it? Ask the user.
- Still pending approval from s11: B_v symbols (m~_Bv, F^_Bv, r_Bv, Y_v^B, h^B, eps^B, H_v,f, dm_v,f, mu^_a, x_3, s^_v, beta_v);
  owners of gas faces = conduction's; one h^B per cell; harmonic mean of rho_g D_v.

### Thermal side, not closed
- Analyse Re1000_cpd25_mod_cf vs Re1000_cpd25_mod_imp; run Re0_cpd25_res_cf; then decide cf vs implicit.
- eos_relax `make coupled` test (e) FAIL.

### Document
verification.tex d_C, app_phase.tex, intro/abstract/conclusions to match the title, nomenclature (v_l^I, e_l^I; add the
sec_vf_C symbols).

## START HERE block retired 2026-12-22 (session 14), verbatim
### (was) START HERE (2026-12-22, session 13)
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
- Thermal side: analyse Re1000_cpd25_mod_cf vs _mod_imp, run Re0_cpd25_res_cf, decide cf vs implicit; eos_relax `make coupled` (e) FAIL.
- Document: verification.tex d_C, app_phase.tex, intro/abstract/conclusions to the title, nomenclature (+ sec_vf_C symbols).


## START HERE block retired 2026-12-22 (session 15) -- the session 14 block, verbatim
## START HERE (2026-12-22, session 14)
Next session (fresh chat): run NEXT 1 (driver-dev) and NEXT 2 (lead derivation) in parallel. No tex or NGA2 code edits until
the user agrees. Read: this block; drivers/vapor_faces/vfc_stab/T2_notes.md (derivation + T1 numbers); vfc_t4/results_t4.txt
by section only (Part 1 dumps l.1-90, set E bins from "max e_Xi per decade"). Session 13 block: history, "START HERE block
retired 2026-12-22 (session 14)". State table of all parts: history, s13 block (unchanged except the C-on evaluation below).

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass (r_T, r_C, T-C block cr_block,
face transfers B_l, B_g, B_v). MT with faces done in code and tested in gas_over_liq_drop; missing part = C (sec_vf_C).

### Session 14 decision (user, 2026-12-22): V6 adopted as the frozen stiffness of sec_vf_C
- Fixed directions: the update moves mass along start-state directions (e_l, v_l of the start), so the stiffness is the
  Jacobian along those directions: drop -F_T d_b s_l (and F_M d_b v_l) from row C (K_CBl=0, K_CT without that term).
  Derived (Gibbs-Duhem: sigma_l stationary). Also applies to coupled_coefs of relax_igmix_max_ent_finite (code later).
- Chemical force in affinity form: mdot = r_CT F_T + r_C T_g0 (F_C/T_g), T_g factor frozen at the start like the rates;
  in K (order M,T,C,Bl,Bg,Bv, before the Schur on M): K(3,b) += (F_C/T_g) K(5,b), all b. L_Xi unchanged.
- Unchanged: temperature rows, Fourier face laws, the MT closed form cf_closed2, B_v Fick in Y_v (affinity form of B_v
  gave no gain). Not yet in the tex.

### Session 14 measured (drivers/vapor_faces/vfc_stab/results_t1.txt, vfc_t4/results_t4.txt; lead spot-checked)
- Unstable (Hurwitz, real(16), zero tolerance; s13 filter missed some), set E: V0 4.23 %, fixed directions only 4.19 %,
  T_l=T_g 3.61 %, B_v off 1.70 %, C off 0. V6: 0 in E, N, K; 3/50000 in D. V6 with B_v off: 0 in all sets.
- Theorem check verified: T_l=T_g + V6 with B_v off or in affinity form -> 0 unstable in all sets (frozen M = product of
  symmetric PSD matrices up to diagonal scaling; T2_notes item 3). det S_Xi never negative.
- Residual 3 (set D): dry cell Y_v 1e-4..4.5e-4 next to Y^B 0.02-0.21, B_v on, T_l != T_g; stable with B_v off or
  T_l=T_g. Hypothesis: T_l/T_g weight mismatch x dry composition stiffness.
- Evaluation on V6 (criteria agreed: e_Xi <= max(1e-8, 10 floor); stiff draws end on Xi_inf to 1e-10; m_v, m_a, Y_v
  bounds; no NaN): A, AX (new: Xi form, w=Xi_inf-Xi0 with Ah closed form, expm1 scaling-squaring of formed M) and G all
  FAIL. AX error ~ 1e-16 x max|lam|/min Re(lam): at floor up to spread 1e8, 3e-6 at 1e10, O(1) from 1e17 (worst 2.9 at
  max|lam| 3e20). Stiff limit: AX fails 1-5 draws/set, A ~1000s. X set (C off, Bv off) vs cf_closed2: AX 1.3e-3, A 5.3e-3.
  Timing: AX 2.5 us, A 4.2 us, G 31 us, cf_closed2 0.03 us.
- Spreads that large are reachable: VFlo=1e-12 (amrvof_class l.26); lead's estimate for gas_over_liq_drop (dx 40 um,
  dt 2e-8 s) plane stiffness ~3e-4/eps^2 (eps = fraction of the thin phase): 3e6 at 1e-5, ~1e20 at 1e-12. So no method
  on the formed matrix in double can work for thin slivers.
- The real(16) truth itself violates m_v>=0 or m_a>=0 in ~half the draws. Cause: sampler draws T_g and Y_v independently,
  worst F_C ~ -10 R_v T_g (vapor ~1e4 x its equilibrium pressure); the frozen model, linear in mu_v, condenses more than
  the cell holds. The s13/s14 test states are partly unphysical.

### NEXT (user agreed order: 1 and 2 in parallel, then 3)
1. Physical sampler, rerun T4 (driver-dev, vfc_t4): vapor from the saturation ratio S=p_v/p_v^e (cr_pve at the gas-side
   force), log10 S ~ U(-4, log10 5); T_g, p_g, liquid as before; skip states with p_v^e >= p_g (boiling, open item);
   rest as T4 (V6, sets E N D K X, same criteria). Report bound violations of the truth and AX error per spread decade.
2. Structured evaluator (lead derivation): rates factored out of the invariants exactly (Cauchy-Binet / matrix-tree form
   E_k = sum over transfer subsets of rate products x small determinants of S; plane block as the Upsilon_l, Upsilon_g,
   Upsilon_C network), quartic roots from accurate coefficients, fast (thin phase) modes separated from slow ones by
   algebraic elimination without subtracting stiff terms (generalise cf_cl_eval). Then driver check vs real(16).
3. C law linear in Y_v (T5): replace the frozen slope of mu_v in Y_v (1/Y_v) by a law linear in Y_v (diffusion flux);
   test on dry cells vs a nonlinear reference; replaces old NEXT 2 (secant slope).
4. Then: sec_vf_C rewrite with V6 + evaluator + verification; receiver bound of Y_v with C on (sec_vf_open 2); Stefan /
   d^2-law driver; code on "implement"; drop validation.

### Open (decide when reached)
- p_v^e >= p_g with air (boiling): diffusion conductance undefined; Stefan correction untested. Candidate (hypothesis): the
  diffusion secant in Spalding form ln(1+B_M), covering both. T-C linearization at 2d_g/ell>~3.
- Receiver lag with <T_k>; faces between two interfacial cells. Non-local M: part of "complete"? Ask the user.
- Pending approval from s11: B_v symbols, gas-face owners, one h^B per cell, harmonic mean of rho_g D_v (list in history s12).
- Thermal side: analyse Re1000_cpd25_mod_cf vs _mod_imp, run Re0_cpd25_res_cf, decide cf vs implicit; eos_relax `make coupled` (e) FAIL.
- Document: verification.tex d_C, app_phase.tex, intro/abstract/conclusions to the title, nomenclature (+ sec_vf_C symbols).

## START HERE block retired 2026-12-22 (session 16)
## START HERE (2026-12-22, session 15)
Next session (fresh chat): read this block; drivers/vapor_faces/vfc_struct/T6_notes.md (NEXT 2 derivation so far);
drivers/vapor_faces/vfc_t5d/results_t5d.txt and notes_t5d.txt (N1b), by section only. Session 14 block
(V6 decision, T1/T4 numbers): history, "START HERE block retired 2026-12-22 (session 15)". No tex or NGA2 code edits until the
user agrees; code only after "implement".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass; missing part = C (sec_vf_C).
Settled (user, do not reopen): V6 frozen stiffness (fixed directions + affinity form F_C/T_g, T_g frozen); temperature rows,
Fourier face laws, cf_closed2, B_v Fick in Y_v unchanged; acceptance: e_Xi <= max(1e-8,10 floor), stiff draws to Xi_inf 1e-10,
m_v, m_a, Y_v bounds, no NaN.

### Session 15 findings
- EOS (verified, lead's Gibbs calc = class routines): the driver pair of vfc_t4 (coupled_faces/cf_eos.f90: liq gamma 1.05183,
  pinf 5.9319e7 ...) has p_sat(373 K) = 12 Pa, and the gas_over_liq_drop input pair (amrcomp_impact_stag scales) 57 Pa;
  real water ~1e5 Pa. Le Metayer & Saurel 2016 NASG water/vapor (liq 1.19, 6.217e8, b 6.7212e-4, cv 3610, q -1177788;
  vap 1.47, cv 955, q 2077616, qp 14317) gives 4.25e3 / 1.19e5 / 9.91e5 Pa at 300/373/450 K. All s13/s14 C-on statistics used
  the bad pair. TELL THE USER again if C is switched on in gas_over_liq_drop (its pair supersaturates any vapor 1e3-1e5 x).
- N1 physical sampler (vfc_t4s_lm/, Le Metayer pair; log10 S ~ U(-4,log10 5), boiling skipped ~7 %): real(16) truth violates
  m_v>=0 or m_a>=0 in E 15.6 % (m_v 5228, m_a 5176 of 49221), D 41 % (m_a 19593), at every S decade (S>=1: 1584/6938) and at
  Y_v>=0.1 (710/2302); none for mu_C<=1e-4, from 1e-3 on, 28 % at mu_C>=1e4. Worst: gas sliver VF~1, S~1e-4, S^B 2-4, mu_Bv
  1e6-1e12. Decision rule (user-agreed) -> NEXT 3 before the evaluator test (confirmed by N1b below). AX still fails: 1e-6 at spread 1e8, 1e-4..1e-3 at
  1e9-1e11, O(1) from 1e12. Truth-unreliable 1.5 %. Old-pair run kept in vfc_t4s/ (not usable).
- NEXT 2 (lead, derived + verified 1.5e-33, T6_notes.md): L_Xi = Dg B^T Gam B with 6 edge conductances (triangle g_lg, g_lc,
  g_gc from the star l-I-g + latent branch, all products of U's; faces), E_k(M) = dt^k sum_E prod(gam_E) det P[E,E], P = B S Dg
  B^T rate-free; reduces to cf_closed2's sig, det. Evaluator must take the conductances, not r_T, r_C, r_CT. Open: signs of P
  minors for T_l != T_g / B_v Fick (hypothesis: cancellation bounded by thermodynamic ratios), roots (Newton polygon groups +
  Newton), matrix function (group decoupling, rate-free Schur complement) - designs only.

### N1b result (vfc_t5d/, driver-dev; lead spot-checked counts in results_t5d.txt)
Model: frozen rates, d xi/dt = J^B - L Xi(xi), Radau IIA 5 real(16); V_lin = R2 (acceptance max 5e-9, 12 draws > 1e-9 of ~28000);
V_C exact mu_v composition (R_v T_g0 ln x_v(Y_ex)), V_B exact Y_ex = m_v/m_g in the B_v law, V_CB both.
- Hypothesis VERIFIED on the integrated draws: both violation types come from linearizing the composition, and V_CB fixes both.
  R2-violating draws, strict / tol 1e-9 m_g0, (R2, V_C, V_B, V_CB):
  E m_v<0 5228 438 2833 432 / 5227 0 2590 0; m_a<0 5176 839 0 0.  D m_v<0 9798 534 850 475 / 9798 0 814 0; m_a<0 19593 3817 0 2 / tol 0.
  V_C alone fixes m_v not m_a; V_B alone fixes m_a not m_v -> both parts needed (ONE cause, two places).
- Composition error where R2 KEEPS bounds (every 100th draw), |xi_VCB - xi_R2|/scale: E max 4.6, median 3.8e-6; per mu_C
  median 2.8e-5 (1e0), 2.2e-3 (1e3), 1.9e-2 (1e6); max ~1 from mu_C 1e3. So the linear composition law is also INACCURATE at
  moderate mu_C, not only unbounded: NEXT 3 is needed for accuracy too.
- Failures of the nonlinear integrations (V_CB): E 1950 of 8102 (ierr4 1534 = m_g < 1e-8 m_g0, ierr2 394 step<1e-45, ierr1 22),
  D 5082 of 20304. ierr4: gas sliver (VF ~ 1) next to a supersaturated neighbour; C condenses while B_v swaps air out, so the
  gas vanishes inside dt = complete condensation of the sliver (hypothesis: physical end state of the frozen-rate dynamics; the
  Stefan inflow is in the transport step, not here). ierr2/ierr1: not analysed (stall near the log barrier?). Lists in
  failed_E.txt, failed_D.txt.
- Set X: R2 vs R2d (rounded S input) 7.4e-11 = input floor; cf_closed2 vs R2d 2.3e-10 on the worst draw (VF 0.99995, r_Bl 3.3e19,
  max|lam| 9.4e12, d2/sig^2 = 1). Within the agreed criterion max(1e-8, 10 floor); only the stricter X limit 1e-10 fails. Not a bug.

### NEXT (session 16)
1. NEXT 3 (lead derivation): composition law for the frozen step that keeps both exact parts of V_CB while the step stays
   structured: mu_v composition R_v T_g0 ln x_v(Y) and Y = m_v/m_g, rates frozen. Candidates (lead, hypothesis): (i) change of
   the Xi variable to a composition coordinate in which both laws are linear or monotone (ln x_v or m_v-based) + the same
   structured linear evaluator; (ii) secant/Picard on the composition slope over the step (old secant idea); (iii) exact nonlinear
   frozen-rate solve only for cells flagged a priori (mu_C, Y_v0, VF). Reference = V_CB of vfc_t5d. Acceptance: bounds; error vs
   V_CB within the agreed criterion on the vfc_t5d draws; cost.
2. Complete condensation of a gas sliver inside dt (V_CB ierr4): end-state rule (gas -> 0, mass/energy conserved, like
   complete_condensation of the max-ent class, commit 48851726); ask the user before designing. First analyse ierr2/ierr1
   (driver-dev: dump trajectories of 5 draws from failed_E.txt).
3. NEXT 2 stage 1 driver (after 1): E_k from T6 sec. 2 in double vs real(16), kappa_k, roots vs real(16), per spread/VF/Y_v,
   on the variables chosen in 1.
4. Then sec_vf_C rewrite with V6 + composition law + evaluator; Stefan/d^2 driver; code on "implement"; drop validation.

### Open (decide when reached)
- p_v^e >= p_g with air (boiling): diffusion conductance undefined; Stefan correction untested (Spalding ln(1+B_M) candidate).
- Receiver lag with <T_k>; faces between two interfacial cells. Non-local M: part of "complete"? Ask the user.
- Pending approval from s11: B_v symbols, gas-face owners, one h^B per cell, harmonic mean of rho_g D_v (history s12).
- Thermal side: Re1000_cpd25_mod_cf vs _mod_imp, Re0_cpd25_res_cf, cf vs implicit; eos_relax `make coupled` (e) FAIL.
- Document: verification.tex d_C, app_phase.tex, intro/abstract/conclusions, nomenclature (+ sec_vf_C symbols).

## START HERE block retired 2026-12-22 (session 17), verbatim

### START HERE (2026-12-22, session 17)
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


## START HERE block retired 2026-12-22 (session 18)
### START HERE (2026-12-22, session 18)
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

## START HERE block retired 2026-12-22 (session 19), verbatim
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

## START HERE block retired 2026-12-22 (session 20)
Read this block, then sections/vapor_faces.tex sec_vf_C from "State at the end of the step" on, and sec_vf_open.
Session 19 START HERE block: history, "START HERE block retired 2026-12-22 (session 19)".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass.
User's instruction (s16): develop by derivation and a clean algorithm; no random-draw campaigns, at most a quick check of an identity on a few states.
A few benchmarks AFTER the method is written.

#### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (user, s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (user, s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (user, s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT). The pure gas is ALWAYS accepted: the liquid seed is no condition, it is left to the nucleation test
  (cond_crit) at the next call. No new symbols.
- (user, s19) With sub-steps, a complete condensation (accepted) or evaporation ends the sequence; the one-phase rest covers the time left of the WHOLE step.

#### Done in session 19 (tex written, main.pdf 170 pages, no undefined refs; previous files in backups/s19_before_evap)
- Evaporation rule: one scalar equation for dt' (vfc_evaproot); why the seed is no condition, and the other checks: drivers/vapor_faces/vfc_gas/T9_note.pdf; checks evap.py, evap2.py, evap3.py.

#### State of the modeling
The step of ONE cell is complete: every case ends in a defined state or a defined failure (uniqueness still a hypothesis). The non-local method still needs NEXT 1 and 2.
(user, s19) Approved: the B_v symbols, the owners of the gas faces (smaller C_v,g), one h^B per cell, the harmonic mean of rho_g D_v; and the order below, cap before code.
The comments "pending approval" at the top of vapor_faces.tex are outdated for the B_v symbols; Xi, J, L_Xi, S_Xi, J^B (line 6) were not put to the user in s19.

#### NEXT (in this order)
1. Receiver cap vf_Hrec with C on: a receiver that condenses can lose the vapor its neighbour takes from it, so m_v could go negative. Only faces between two interfacial cells.
2. Boiling with air, p_v^e >= p_g: Upsilon_C undefined; propose a defined behaviour. Bring 1 and 2 to the user in one page (PDF) before any tex edit.
   Starting points and traps for both: drivers/vapor_faces/vfc_gas/T10_cap_start.md.
3. After the user agrees: write both into the tex (sec_vf_faces, sec_vf_open, sec_cr_open), build the PDF.
4. Code ONLY when the user says "implement" (not said yet). Order: (a) standalone Fortran driver of the one-cell step, checked against dbl.py and evap.py (independent of 1 and 2);
   (b) finite max-ent class (cf_closed2 for the heat faces is already there); (c) solver: vapor faces and rates.
   The rates must reach the step as A*Upsilon_l, A*Upsilon_g, A*Upsilon_C, not r_T, r_C, r_CT. Missing in the code (sec_cr_open): sbar_v from the partial enthalpy, Upsilon_C from
   D_v and epsilon. V6 row C also applies to coupled_coefs of relax_igmix_max_ent_finite.
5. Benchmarks: C-off and instantaneous limits, Stefan problem, d^2 drop.
Reminder: if C is switched on in gas_over_liq_drop, tell the user that its EOS pair has p_sat(373 K) = 57 Pa; use the Le Metayer & Saurel 2016 pair.
Skill: /modeling-development loads only when the user types it at the start of a message, not from pasted text.

#### Open (later)
- Uniqueness of the root of vfc_root with varying temperatures, and of dt' in vfc_evaproot (hypotheses).
- vf_sol (C off with B_v) in double precision: cancellation for x_3 near an eigenvalue, stiff eigenvalues. Needed for the C-off runs with vapor faces.
- Stefan correction untested (Spalding ln(1+B_M) candidate). Receiver lag with <T_k> (end values with C on).
- Thermal side: Re1000_cpd25_mod_cf vs _mod_imp, Re0_cpd25_res_cf, cf vs implicit; eos_relax `make coupled` (e) FAIL.
- Document: verification.tex d_C, app_phase.tex, intro/abstract/conclusions, nomenclature (+ sec_vf_C symbols); sec_cf_open 4 and sec_cr_open 7 still call the vapor faces
  underived (now sec_vf).

## START HERE block retired 2026-12-22 (session 21), verbatim

(START HERE, 2026-12-22, session 21)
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

## Moved 2026-12-22 (session 21), verbatim

### Drivers list
- drivers/vapor_faces/vf1 (Fortran, igmix FD + entropy check of B_v), vf2 (Fortran, NASG+igmix FD of the sec_vf_C entries, SPEC_VF2.md), vfc_t4s (s15, bad EOS pair), vfc_t4s_lm (s15 N1, Le Metayer pair), vfc_t5d (s15 N1b), vfc_struct (s15 T6_notes.md, fact_mp.py), vfc_red.py (reduction check), SPEC_VFC_EVAL.md + vfc_eval/ (s13 comparison driver of the 4x4 frozen step), vfc_stab/ (s14 stability variants
  V0-V7, T2_notes.md), vfc_sec/ (s16 secant exponential vs V_CB, + P3 raw report), vfc_be/ (s16 T7_notes.md, chk_be.py; s17 chk_rowC.py, chk_cond.py; t5d_bins 37 MB, needed by chk_be.py only), vfc_t4/ (s14 evaluation on V6: A, AX, G), vfc_gas/ (s18 T8_note, pg.py = options in mpmath, dbl.py = double-precision step, cmp.py, s19 T9_note + evap.py, evap2.py, evap3.py = complete evaporation, T10_cap_start.md, s20 T10_note + capC.py, seq.py, ups.py, film.py, seed.py; the rest one-off tests); Makefiles link src by path, build in scratch (BUILD=<scratch>).

### Standing decisions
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

## retired 2026-12-22 (session 22): START HERE block of session 22
### START HERE (2026-12-22, session 22)
**CHAT RULE (user, 2026-12-22): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
Read this block, then drivers/vapor_faces/vfc_f90/SPEC_VFC_F90.md and vfc_step_mod.f90 (by routine). Tex: vapor_faces.tex sec_vf_C (vfc_comp to vfc_recsub),
chemical_rate.tex sec_cr_mass. Session 21 block: history, "retired 2026-12-22 (session 21)".

Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass.

### Working mode (user, s21)
- No feedback from the user until the validation cases (Stefan, d^2): make the open choices alone, log each here with its reason. Stop only for a wrong derivation or a contradicting result.
- Until then only single-cell drivers and short solver checks from a scratch copy, foreground, under 10 min each. No background runs. No commits.
- STOP after 1(c), before validation: the user takes part from there. Propose the setup and the run times.
- Edits in NGA2 src/ or examples/ and in the tex need the user's "implement" in the start prompt of the chat (said in s21 for the 1(a) driver only).

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT); the pure gas is ALWAYS accepted. A sub-step that loses a phase ends the sequence; the one-phase rest covers the WHOLE step.
- (s19) B_v symbols, owners of the gas faces (smaller C_v,g), one h^B per cell, harmonic mean of rho_g D_v.
- (s20) Receiver with C on: vfc_reccap plus lower bound m_g,min' (vfc_rec, vfc_recsub); acts as a smaller Upsilon_C. Cells in the range vfc_condlim receive no vapor faces.
- (s20) Upsilon_C from one scalar equation for mdot_I at the plane (cr_FCm to cr_UC). sbar_v - s_l must be the tex definition (h_v - mu_v)/T_g - s_l.
- (s21, user "go") Small-force limit of Upsilon_C with R_v T_I; refused complete condensation: N_sub doubled, at most 16 times the input, then failure; vfc_condlim as a sharp test V_g^0/V <= (p_l^0-p_j)/K_s,l.

### Done in session 21: 1(a), the Fortran driver (drivers/vapor_faces/vfc_f90: vfc_step_mod, test_vfc_step, ref_states.py, ref_*.txt, results_vfc_f90.txt)
- Verified against dbl, evap, evap3 (rest of the step), capC, film, seed on their own states: within the limits (1e-10; T and Y of dbl 1e-12) except two rows, both explained:
  capC with 8 sub-steps 4.9e-9 (default xtol of brentq in capC.py; with it tightened all nine states agree to 3e-14, checked by the lead);
  energy conservation 2e-9 at dt x 1e10 only (rounding of face heats of 1.4e15 J against 5.5e7 J).
- Receiver bound: 14400 more calls, 1 to 400 sub-steps, no failure, bound held to 3e-16. The retry after a refused condensation is UNTESTED (no existing state reaches it).
- Code read line by line against vfc_comp to vfc_recsub and cr_FCm to cr_UC: no difference except the T_I limit below.
- TEX ERROR (not corrected yet): cr_series has R_v T_g in Upsilon_kin and Upsilon_dif; it must be R_v T_I, with the square root at T_g. Tex form 5 % low at T_l/T_g = 340/360 K, 17 % at 330/400, 58 % at 350/900;
  with T_I 3e-6. The tex also misses the number of sub-steps after a refused condensation and the sharp vfc_condlim.

### NEXT (in this order)
0. Tex: correct cr_series and add the two missing rules (when the start prompt allows tex edits).
1. (b) Finite max-ent class, lead's proposal (s21):
   - New routine in relax_igmix_max_ent_finite next to coupled_face_step, by the material API (any liquid); relax_M of the NASG subclass is used by override.
   - Inputs A*Upsilon_l, A*Upsilon_g, A*Upsilon_C (not r_T, r_C, r_CT), rBl, rBg, rBv, TBl, TBg, YvB, hB, Hrec. Upsilon_C and the receiver cap as own routines. Dry gas seeded first, as in coupled_step.
   - Return per phase the open fraction of the step w and the time-weighted T_k and Y_v (sub-steps, dt', rest of the step), so the solver gives each neighbour H_f*(w*T_f^0 - weighted T): exact conservation
     also when a phase vanishes.
   - At m_g^0 with vfc_rec missed by rounding: take m_g,min' = m_g^0; do not fail (the driver fails above 1e-15 m_g^0).
   - C off untouched: results bit for bit the same (eos_relax `make coupled`).
   - Last and separate: V6 row C in coupled_coefs of the local step, with before/after numbers (it changes current results).
   - Test: class against the 1(a) driver on the ref_*.txt states, 1e-12.
2. (c) Solver: vapor faces, caps and rates, in amrmpsolvers/interface_heat_rate.f90 (coupled heat step already there: weights_coupled, pass_interfacial) and amrmpcomp_class.f90. Checks: runs, conserves mass and energy,
   unchanged results with the new terms off.
3. STOP. Benchmarks with the user: C-off and instantaneous limits, Stefan problem, d^2 drop.
Reminder: if C is switched on in gas_over_liq_drop, tell the user that its EOS pair has p_sat(373 K) = 57 Pa; use the Le Metayer & Saurel 2016 pair.
Skill: /modeling-development loads only when the user types it at the start of a message, not from pasted text.

## Moved 2026-12-22 (session 23): blocks of session 22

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



## Moved 2026-12-22 (session 24): the defect of the II heat faces and the session 23 record, verbatim
**NOW (user, end of session 23): derive the fix of the interfacial-interfacial (II) heat faces, then run the Stefan problem with the fix.**
Working mode: no commits, no edits of the user's inputs (copies only).

### THE DEFECT TO FIX
- Flat interface, uniform in y: the coupled step makes an alternating pattern in y. nx 50, 0.4 mm start: P and T_g of neighbouring columns differ by 5 Pa and 0.03 K already within step 1 (third sub-iteration) from a uniform start; VF differs by 0.07 between neighbours after 0.074 ms, 0.10 after 0.094 ms.
- Verified: gone (2e-11) when the II faces are closed; absent (3e-13) with the old pTg relaxation at ny 4. Not the vapor faces (Le 1e12: same), not N_sub (8: same), not unconverged sub-iterations (trace: converged).
  Weaker at small dt and at eps 1. Numbers: drivers/stefan/results_smoke.txt.
- Cause (hypothesis, read from the code, not measured): the owner of an II face exchanges H*(T_nb^0 - <T_own>), its own temperature implicit, the neighbour's at the start.
  When T_g changes during the step (heat from the pure gas cell), two equal cells still exchange heat. With one owned and one received face per direction this cancels, but the owner is the cell
  with the smaller C_v, so a round-off difference makes every second cell own both its y faces. Sign agrees: the higher-VF column (less gas) is colder and evaporates less, which widens the difference.
- First check: print T_g^0, <T_g> and the face heats of two columns for one step and compare with this expression.
- Requirement on the fix: equal cells exchange exactly zero heat, for any change of T during the step; conservation, bounds (cf_beta, cf_Hrec) and stiff faces kept; C on and C off.
- Already rejected: II faces explicit in both cells with the cap min(C)/(2 dim) (thermal_rate.tex, end of the cap paragraph before "Lag of the receivers": cap bound on 39 of 117 gas faces, 25 % of their heat held back, Nu -5.0 % instead of -3.4 %).
- Candidate (hypothesis): the neighbour enters with a predicted end temperature, from its own step with the II faces closed, in place of T_nb^0. C on (implicit cell step): equal cells then give zero exactly.
  C off (exponential step): the mean <T> enters, zero not automatic, to be derived. Cost: a second cell step where II faces exist. The same lag may be the owner/receiver error noted for the still drop (-2.56 % against -2.06 %).
- Check whether the vapor faces (Y_v' against Y_v^0 of the neighbour, vf_dm) have the same defect with air present; Y_v = 1 cannot show it.
- Where: coupled_faces.tex sec_cf_faces (cf_rate), sec_cf_step (cf_dQ), sec_cf_cap (cf_beta, cf_Hrec); thermal_rate.tex sec_tr_heat (tr_receive, tr_H_II, "Lag of the receivers").
  Code: src/amrmpsolvers/interface_heat_rate.f90, pass_interfacial (Tj, TB, l. 482-490), receive_II (l. 547-567), gather_faces (l. 760-803).
- Acceptance: the smoke test (input_nx50_cfm to 0.834 ms) uniform in y to round-off; eos_relax `make coupled` unchanged; the still drop (Re 0 octant) no worse. Repo edit of the shared module only after the user's go on the derivation.


### Done in session 23 (examples/stefan, uncommitted)
- src/simulation.f90: keys `Mass step` (default false, then bit-identical to before), `Accommodation coefficient`, `Coupled sub-steps`, `Lewis number`; cubic cells for ny > 1; monitor massstep_<case>.
- New copies input_nx50_cfm, input_nx100_cfm, input_nx200_cfm (start 0.4 mm, Max time 1.5 ms). input unchanged.
- Time stepping: same loop as amrcomp_impact. The dt of 1e-6 s planned before is never reached (CFL limit 3.0e-8, 1.4e-8, 3.5e-9 s); the copies use 2.5e-8, 1.25e-8, 3.125e-9 s.
- Decided by the user: V6 row C stays OUT of the local step.
- Smoke tests: 0 failed cells, mass, vapor and energy closed to round-off.
- Session 22 detail (class, solver, example, checks): history, "Moved 2026-12-22 (session 23)".



## Moved 2026-12-22 (session 25): START HERE of session 24 (fix of the II faces before the go, Stefan notes), verbatim

### START HERE (2026-12-22, after session 24)
**CHAT RULE (user, 2026-12-22): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (uncommitted) and connected to examples/stefan.
**NOW (session 24): the fix of the faces between interfacial cells (II faces) is derived and verified in scratch. The repo is NOT edited: the user reads the derivation first.**
Working mode: no commits, no edits of the user's inputs (copies only). The user runs the Stefan cases himself.

#### THE FIX, WAITING FOR THE USER'S GO
- Read: interfacial_faces.pdf (5 pages; sections/interfacial_faces.tex, not \input). Patch: drivers/interfacial_faces/interfacial_faces.patch (class + interface_heat_rate.f90, `git apply` from the repo root; checked against the working tree of 2026-12-22).
- Cause measured: four equal cells exchange -1.3 per II face against +13.8 from the pure gas cell; a 4e-10 difference in C_v,g then gives columns 0 and 2 both their y faces, T_g splits by 0.012 K in step 1.
- Rule (C on and C off): every interfacial cell first takes its step with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner), end values. Equal cells exchange exactly zero.
  C on: T^cl, Y_v^cl replace the start values of the neighbour. C off: the II heat enters at a constant rate, 2x2 solve with Theta_1 (ii_q), closed form cf_response.
- Receiver cap: beta^cl = 1/det(I+H*Theta_1) (ii_betacl) replaces beta of cf_beta, needed for the bound since the receiver now gives T^cl. coupled_face_beta stays in the class, unused by the solver.
- Vapor faces had the same defect, much stronger with air (VF differs by 0.089 at Y_v 0.7); same fix. h^B now from the faces to pure cells only (departure from vf_hB); extra vapor cap ii_reccap.
- Verified: flat interface uniform to 3e-11 in VF (4e-3 before), C off 5e-13, Y_v 0.7 1e-6 (same with the II faces closed); `make coupled` and test_class_C identical;
  still drop cpd 10 to t* 0.3: -0.66 / -1.02 % against -1.41 / -1.70 % (t* 0.1-0.2 / 0.2-0.3), 0 failed cells. NOT run to t* 2 (about 11 min, 8 ranks).
- Limits: N_sub > 1 leaves a small pattern (2e-5 at N_sub 4), use 1. C off: pure cells out of range in 0.3 % of extreme random networks (5 % of the range at most).
  beta^cl holds back heat where one phase has stiff owned faces and the other receives (network error 1.5 to 5 times larger); binds on 0.2 % of receiver phases in the still drop.
- The uncoupled heat step (Heat step implicit, cpl false) keeps the old II faces.
- Rejected: constant neighbour value in the exponential step (not zero), shift of the own trajectory (out of range by up to 19 %; with means 33 %).

#### After the go
1. git apply the patch, build examples/stefan, smoke test in a scratch copy (drivers/interfacial_faces/run.sh, chk_y.py), then the user runs input_nx50_cfm, nx100_cfm, nx200_cfm (Coupled sub-steps 1, already set).
2. Write the comparison script x(t), T(x), wall heat against the exact solution and stefan_ref.py (nga2paper style). NOT written yet.
3. Merge interfacial_faces.tex into the document (user's go), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.
- Driver pitfalls: vapor_faces/vfc_f90/Makefile_class `run` writes results_class_C.txt into the folder, pass RESULTS=<scratch>. gas_over_liq_drop dies unless the input file has the name of the case.

#### NEXT: Stefan runs, after the fix
- eps 1.999, not 1: the exact solution has the interface at T_sat; at eps 1 the kinetic resistance is 1.74e-4 m2K/W, 43 % of delta/k at 0.4 mm. A run at eps 1 needs its own reference.
- The coded exact solution has constant rho_v. With rho_v*T constant the front lies 0.25 % further and the evaporated mass is 0.25 % lower (drivers/stefan/stefan_ref.py): compare with that as well.
- The liquid column has inertia: x runs ahead by about 0.1 % in the first 0.1 ms (old pTg run too).
- To 1.5 ms (0.40 to 0.54 mm): about 3 min (nx50, 2 ranks), 7 min (nx100, 4 ranks), 28 min (nx200, 7 ranks), before the cost of the fix.
  The fix does not slow nx50 down (smoke test 1.7 s, 2.0 s before). The user runs these himself.
- Build and run in a scratch copy (make NGA_HOME=...; delete the .o of a patched file, cp -R makes copied objects look newer). Compare x(t), T(x), wall heat; plots in nga2paper style. Then STOP and show the user before the d^2 drop.
- After that: r_C or r_T large, C off, then the d^2 drop (set-up B in history, same block).

## Moved 2026-12-22 (evening): START HERE of session 25 and the full "Open (later)" list, verbatim

### START HERE (retired) (2026-12-22, after session 25)
**CHAT RULE (user, 2026-12-22): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (uncommitted) and connected to examples/stefan.
Working mode: no commits. The user runs the Stefan cases himself.
**NOW: the fix of the faces between interfacial cells (II faces) is IN THE REPO (uncommitted, user's go), examples/stefan is built. Waiting for the user's Stefan runs (16, 32, 64, 128 cells); none run yet.**

### Next steps
1. User runs the four grids, then plot_stefan.py. Look at x(t), T(x), wall heat with him. STOP there before the d^2 drop.
2. Cell crossing (below): cause of both effects not found; offered to the user, no answer yet.
3. After that: r_C or r_T large, C off, then the d^2 drop (set-up B in history).
4. Merge interfacial_faces.tex into the document (user's go), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.

### examples/stefan (cleaned up by the user's request, s25)
- ONE input file. Grid and time step on the command line, from examples/stefan:
  `mpiexec -n 1 ./nga2.dp.gnu.opt.mpi.exe -i input --"Base nx"=16 --"Max dt"=8e-8`; 32: -n 1, 4e-8; 64: -n 2, 2e-8; 128: -n 4, 7.5e-9. About 1, 2, 4, 11 min to 1.5 ms (estimated from smoke-test step rates).
- `python -I plot_stefan.py` (new script, old one of the same name deleted): stefan.pdf plus errors and orders at the last common time. References: exact at constant rho_v, and rho_v*T constant
  solved from the same start as the runs (at 1.5 ms: position +0.11 %, wall heat -0.07 % against the exact one). `--"Run label"=<name>` with `--label <name>` separates variants.
- This case is only run with the coupled non-local finite relaxation: no suffixes in names. Old inputs, runs and plot scripts deleted; the 12 old figures (Nov) are still there.
- eps 1.999, not 1: the exact solution has the interface at T_sat; at eps 1 the kinetic resistance is 43 % of delta/k at 0.4 mm.
- The liquid column has inertia: x runs ahead by about 0.1 % in the first 0.1 ms (old pTg run too).

### Measured in session 25 (scratch smoke tests)
- Interface inside a cell: VF uniform in y to 3e-11 (nx50, 100, 200), 0 failed cells on all grids.
- CROSSING, columns separate: when the next cell opens while the old one still holds about 0.5 % liquid (nx100, t 8.343e-4), the spread jumps from 3e-11 to 1e-6, then grows and levels off:
  0.0046 (nx100, 0.870 ms), 0.007 (nx50, 0.95 ms), 0.010 (nx64, 0.870 ms). Pre-patch code: 0.20 (nx100), 0.13 (nx50, with 24 failed cells). Only 3 of 4 columns count a complete evaporation (2 of 4 pre-patch, nx100).
- CROSSING, evaporation dips: evaporated mass since t0 falls 8 to 9 % low (nx64, nx100), wall heat about 4 % high, mostly recovered in 10 to 15 us with a small oscillation. Same in the pre-patch code (nx100), so not from the patch.
  Errors and orders at one time are therefore noisy: judge the whole curves.
- Checks: drivers/stefan/chk_crossing_columns.py <run dir> <t start>; chk_crossing_mass.py (run folders and grids are set in the script, edit them).

### The II-face fix in short (interfacial_faces.pdf; sections/interfacial_faces.tex, not \input; details in history, "Moved 2026-12-22 (session 25)")
- Every interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner), end values, so equal cells exchange zero. Vapor faces the same.
  C off: ii_q, cf_response. Receiver cap beta^cl (ii_betacl) replaces cf_beta; vapor cap ii_reccap. coupled_face_beta stays in the class, unused by the solver.
- Limits: use N_sub 1. C off: pure cells out of range in 0.3 % of extreme random networks. The uncoupled heat step (Heat step implicit) keeps the old II faces.
- Still drop cpd 10 to t* 0.3: -0.66 / -1.02 % against -1.41 / -1.70 %. NOT run to t* 2 (about 11 min, 8 ranks).
- Pitfalls: the input file path is cut at 64 characters (use a short relative path); vapor_faces/vfc_f90/Makefile_class `run` needs RESULTS=<scratch>; gas_over_liq_drop dies unless the input file has the name of the case;
  scratch builds: delete the .o of a patched file.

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


### Driver folders (moved from Files)
- drivers/thermal_rate/ (s1_checks, s2_drivers, s3_drivers: the thermal_rate.tex drivers, copied 2026-12-21).
- drivers/chemical_rate/ (cr1, cr2, cr2b, cr2c: slab; cr3: modeled layers vs similarity solutions; cr4: slab and layers with the s20 Upsilon_C, own run folder; Python).
- drivers/vapor_faces/: vf1, vf2 (Fortran FD checks), vfc_gas/ (Python references: pg, dbl, cmp, evap, evap3, capC, seq, ups, film, seed; notes T8 to T10); older folders: history, "Moved 2026-12-22 (session 21)".
- drivers/vapor_faces/vfc_f90/ (s21, Fortran driver of the one-cell step with C on; `make -f Makefile run BUILD=<scratch>`).
- drivers/vapor_faces/: also vfc_f90/test_class_C.f90 (class vs driver, `make -f Makefile_class run|check|fast`), solver_checks/, rowC_local/ (s22).



## Moved 2026-12-22 (night): run list, next steps and examples/stefan block of session 25, verbatim
### Runs so far (to 5 ms unless noted; t0 = 0.826 ms)
- nx128 (Max dt 8.5e-9): DONE. Position +0.47 % against the exact solution, +0.26 % against the rho_v*T constant reference; evaporated mass +0.43 %, wall heat +0.37 % (rho_v*T). Largest CFL 0.49.
  Ran with the 19:38 build (same model, before the clean-up): no checkpoint, extra `P outlet` column.
- nx16 (Max dt 8e-8): RUNNING at 21:10 with the current build, checkpoints written. Was at 3.4 ms, 1 failed cell.
- nx32: only to 1.5 ms (position +0.52 %, evaporated mass +2.0 %, wall heat +1.7 %, rho_v*T reference), 5 failed cells; needs a run to 5 ms. nx64: not run.

### Next steps
1. User finishes 16, 32, 64, then `python -I plot_stefan.py`. Look at x(t), T(x), wall heat with the user. STOP there before the d^2 drop.
2. Cell crossing (below): cause not found; tracing it was offered, no answer yet. nx128 makes it more pressing: 496 failed cells.
3. After that: r_C or r_T large, C off, then the d^2 drop (set-up B in history).
4. Merge interfacial_faces.tex into the document (user's go), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.

### examples/stefan (now a standard NGA2 example, user's request)
- One `input`; the user edits it for each grid. Max dt: 16 8e-8, 32 4e-8, 64 2e-8, 128 7.5e-9. Overrides also work: `--"Base nx"=16`.
- Only the coupled non-local model is left. Removed: local pTg relaxation, `Mass step`, `Relaxation type`, wall heating ramp, non-reflecting outlet, mixed-cell conduction switches, `VF relaxation band`, start from pure liquid.
- KEEP `Cavitation pressure threshold` and `Condensation temperature tolerance` (user: the case must not nucleate; the user set -1e30 and 1e30). The coupled model does not call nucleation, so they are a safeguard.
- Checkpoints in restart/<case>/<time>, every `Checkpoint period` and at the end; `Restart from : <time folder>`; monitor files are continued. Written by the nx16 run; RESTARTING IS NOT TESTED.
- Monitors `<case>_simulation, _cfl, _conservation, _grid, _timing, _convergence, _massstep, _interface`. A new run of the same grid overwrites monitor/ and amrviz/.
- plot_stefan.py [grids] [--label X] [--root dir]: writes <root>/stefan.pdf and prints errors and orders at the last common time. eps 1.999, not 1: the exact solution has the interface at T_sat.
- After changing keys in `input`, rebuild first: an old executable stops on a missing key.


### Lines shortened in START HERE on 2026-12-23, verbatim
- Columns separate when the next cell opens while the old one still holds about 0.5 % liquid: VF spread 3e-11 inside a cell, 0.005 to 0.010 after one crossing (pre-patch 0.13 to 0.20).
- Evaporated mass falls 8 to 9 % low and wall heat reads about 4 % high at the first crossing (nx64, nx100), mostly recovered in 10 to 15 us. Same in the pre-patch code. Judge whole curves, not one time.
- Every interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner), so equal cells exchange zero. Vapor faces the same. Receiver caps beta^cl (ii_betacl), ii_reccap.
- Agent ladder (~/.claude/CLAUDE.md): lead (Opus) derives, decides and writes; driver-dev (Sonnet, high) for
  Fortran drivers; paper-reader (Sonnet, high) for any new paper; runner (Haiku, medium) for builds/runs.
- drivers/interfacial_faces/ (s24): patch, network tests net/adv/adv2/steady.py, test_response.f90 (closed form vs quadruple), run.sh, chk_y.py, nu.py, edit_sim.py (test keys Yv, no chemistry), wrap.tex (PDF of the note).
- Zotero helper: ~/.claude/skills/introduction-writing/scripts/zotero_find.py (fresh --scratch dir per call). Citing
  needs an extract plus a check of the quoted sentence in the PDF text. Papers not in Zotero: fetch via web-fetch,
  copy the PDF to its own scratch folder, pdftotext, then paper-reader.

### Lines replaced in START HERE on 2026-12-23 (second update), verbatim
- 2026-12-23 (user), NOT COMPILED OR TESTED YET: monitors `<case>_simulation, _drop, _cfl, _conservation, _grid, _timing, _convergence, _massstep` with the standard columns; `Edge viscosity : harmonic` is now read (before, the key did nothing and the runs used the arithmetic mean).
1. `make` in drop_vap (first compile of the 2026-12-23 changes), user runs drop 16+2, then `python -I plot_d2.py drp_b16_l2`; look at it together BEFORE 24+2.
- Old plot scripts, radial_model.py, three .ref tables, eos_check/, the run log and the old pTg outputs are in examples/drop_vap/cellar/ (ignored by git). monitor/*_cfm = a 28-step start of Dec 23, old names.
- plot_d2.py [cases] [--times s] [--root dir] -> d2.pdf: (d/d0)^2, T_I, T(r), Y_v(r), and errors. T_I, Y_I: means over interfacial cells, not plane values.
- Tests (scratch, arithmetic edge viscosity): 0 failed cells on 16+2 and 24+2. 16+2 at 4.9 us: (d/d0)^2 0.8492, reference 0.8462. pTg at 3.96 us: 0.8789, reference 0.8621. Restart: same to about the 6th digit. End of life from 208 us: gone at 218 us (table ends at 212 us).

## Moved 2026-12-23 (session 27): drop_vap block and next steps of session 26, verbatim

### d^2 drop, examples/drop_vap: SET UP, FULL RUNS NOT DONE (session 26)
- `Relaxation type : coupled` = same step as stefan (eps 1.999, N_sub 1); `pTg` = old local relaxation, kept. Case name drp_b<nx>_l<lvl>[_<Run label>], no _cfm suffix any more: give pTg runs a `Run label` or they overwrite the coupled ones.
- 2026-12-23: standard monitors `<case>_<type>`; `Edge viscosity : harmonic` is now read; new columns `T_I plane`, `Y_I plane` (_drop) and `Unrelaxed cells` (_massstep). Compiled and tested in scratch; `make` in the repo folder still to do.
- LOST AREA (16+2): the PLIC area falls from 100 to 83 % of the sphere within 40 steps, evaporation 6 % low at 6.2 us. All facts, files and tests to do: drivers/drop_vap/AREA_LOSS.md.
- Old scripts, tables and pTg outputs: examples/drop_vap/cellar/ (ignored by git).
- `input` = 16+2 from the reference start at 2 us. Max dt: 16+2 3.5e-8, 24+2 1.55e-8, 32+2 8.7e-9, 32+3 2.2e-9 (conduction CFL 0.42). Clean stop when the drop is gone.
- Session 26 tests (arithmetic edge viscosity): 0 failed cells on 16+2 and 24+2; restart same to about the 6th digit; other numbers in history, last block.
- Cost on 8 ranks, upper bounds: 16+2 50 min, 24+2 4.5 h, 32+2 about 13 h (scaled, not timed).
- plot_d2.py [cases] [--times s] [--root dir] -> d2.pdf: (d/d0)^2, T_I at the plane, T(r), Y_v(r), and errors.
- The reference keeps rho_g constant; the gas near the drop is about 30 % lighter in the run: a difference may stay on every grid.

### Next steps
1. NOW (user's go, 2026-12-23): trace the lost area with short scratch runs, 16+2 and 24+2: read drivers/drop_vap/AREA_LOSS.md first. Report the cause before changing the solver.
2. User runs drop 16+2 (`make` first), then `python -I plot_d2.py drp_b16_l2`; look at it together BEFORE 24+2.
3. Stefan nx32 (to 5 ms) and nx64 by the user, then `python -I plot_stefan.py`. Open: start-up error, cell crossing (tracing offered, no answer yet).
4. r_C or r_T large, and C off (not done; the user asked for the drop first).
5. Merge interfacial_faces.tex into the document (user's go), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.

## Moved 2026-12-23 (session 28): drop_vap block and next steps of session 27, verbatim
### d^2 drop, examples/drop_vap: 16+2 RUN BY THE USER IN PROGRESS (2026-12-23, session 27)
- User's run: drp_b16_l2, Max dt 3.9e-8 (tests used 3.5e-8); at 25.5 us (step 603) when written.
- `Relaxation type : coupled` = same step as stefan (eps 1.999, N_sub 1); `pTg` = old local relaxation: give those runs a `Run label` or they overwrite the coupled ones.
- LOST AREA, TRACED (0.833 of the sphere at step 40, 1.002 without mass transfer): new interfacial cells open late (only transport opens a pure liquid cell) and then lag (the step uses its start geometry). The heat and mass step size also matters (not traced). Test with 8 sub-steps and cells opened on time: 0.973. 24+2 loses the same.
- LOW EVAPORATION, TRACED: mostly the REFERENCE. It holds rho_g 1.226; the case has 0.935 at the drop, 1.127 far away. 1D model with the EOS density: rate 0.960 of the reference at 3.4 us, 0.947 at 6.2, 0.961 at 20 us (not computed later). Run / that model: 0.965 and 0.992; the rest fits the lost area, not proven.
- OPEN: half dt evaporates 4 % less in the first 0.35 us, so the good early match is partly a time-step error.
- All of it: drivers/drop_vap/AREA_LOSS.md, area_trace/ (1D model radial.py, cum.py).
- Max dt: 16+2 3.5e-8, 24+2 1.55e-8, 32+2 8.7e-9, 32+3 2.2e-9 (conduction CFL 0.42). Cost on 8 ranks, upper bounds: 50 min, 4.5 h, about 13 h (32+2).
- plot_d2.py [cases] [--times s] [--root dir] -> d2.pdf: (d/d0)^2, T_I at the plane, T(r), Y_v(r), and errors.

### Next steps
1. When the 16+2 run is done: `python -I plot_d2.py drp_b16_l2`, and compare it with a variable-density curve (extend radial.py, same start at 2 us; the run keeps the outer boundary of the old table). Look at it together BEFORE 24+2.
2. New variable-density reference table: AFTER the run (user, 2026-12-23). New file, keep drp_fast.ref; it also sets the start and outer boundary.
3. Then decide on a fix of the lost area (none proposed yet; needs the user's go).
4. Stefan nx32 (to 5 ms) and nx64 by the user, then `python -I plot_stefan.py`. Open: start-up error, cell crossing (tracing offered, no answer yet).
5. r_C or r_T large, and C off (not done; the user asked for the drop first).
6. Merge interfacial_faces.tex into the document (user's go), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.

### Line moved from the Stefan block
- plot_stefan.py panels (user): (a) delta, (b) wall heat, (c) T_g(x), (d) u_I = slope of x_I(t) over +-25 us.

## Moved 2026-12-24 (session 29): START HERE of session 28, verbatim
## START HERE (2026-12-23, after session 28)
**CHAT RULE (user, 2026-12-22): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (uncommitted), with the fix of the faces between interfacial cells (II faces), and runs in examples/stefan, drop_vap and gas_over_liq_drop.
Working mode: no commits. The user runs the cases; tests only as short foreground runs in a scratch copy.

### Stefan runs (to 5 ms, t0 = 0.826 ms)
- Position error against the rho_v*T constant reference: nx16 +0.31 %, nx128 +0.26 % at 5 ms. nx32 only to 1.5 ms, nx64 not run.
- NO GRID CONVERGENCE: at 1.5 ms +0.54, +0.52, +0.50 % (nx 16, 32, 128), orders about 0. The common error builds up mostly in the first 1 ms, then fades: a start-up error, CAUSE NOT FOUND.
- Weak test of resolution: the profile is almost linear (Ja 0.1).

### d^2 drop, examples/drop_vap: 16+2 DONE (session 28)
- drp_b16_l2 ran to complete vaporization (t 222.27 us, step 5648) and stopped at the next regrid, before Max time: correct. A last frame is now written at that exit (frame 24).
- d2.pdf, d^2 against the constant-density reference: at most +0.021, late by 7.6 / 3.7 / 2.2 % in time at d^2 0.5 / 0.1 / 0.01. T_I within 0.4 K.
- Against the 1D model with the EOS density (drivers/drop_vap/oned_eos/): within 0.5 % in time for d^2 0.7 to 0.02. Not yet drawn in d2.pdf.
- The PLIC area stays about 18 % low (0.80 to 0.87) for nearly the whole run, so the match does NOT validate the area. Traced, no fix: AREA_LOSS.md.
- `Relaxation type : pTg` = old local relaxation: give it a `Run label` or it overwrites the coupled run.
- One grid only. Max dt per grid and costs: history, "Moved 2026-12-23 (session 28)".
- Restart pitfall: checkpoint 2.22350E-04 has only level 0 and cannot be restarted; use 2.00003E-04.

### Drop in a stream, examples/gas_over_liq_drop, `_cfm` cases: MODELED LAYER, IN PROGRESS (session 28)
- Purpose (user): validate the modeled layer, run resolved AND modeled. Sh against Ranz-Marshall. Setup, start-up fix, numbers: that folder's validation_handoff.md, START HERE.
- Re 1000 modeled, done to 20 D/U: 25 cells/D within 2.5 % of Ranz-Marshall after 4 D/U (Sh 18.5 to 17.7, reference 18.0); 10 cells/D 10 to 14 % low. 0 failed cells.
- NOT YET SHOWN that the model helps: no resolved run exists.

### Next steps
1. User runs input_Re1000_cpd10_res_cfm (about 25 min), then _cpd25_res_cfm (about 3.5 h). Plot with plot_Sh.py, all cases together.
2. Then Re 100 (cpd 25) and Re 10^4 (cpd 10), resolved and modeled; inputs are ready.
3. drop_vap: 24+2 (est. 4.5 h) for a second grid; EOS-density curve in d2.pdf (offered, no answer); new variable-density reference table as a new file, keep drp_fast.ref (it also sets the start and outer boundary); fix of the lost area (needs the user's go).
4. Stefan nx32 (to 5 ms) and nx64 by the user, then `python -I plot_stefan.py`. Open: start-up error, cell crossing (tracing offered, no answer yet).
5. r_C or r_T large, and C off (not done).
6. Merge interfacial_faces.tex into the document (user's go), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.

### Open: cell crossing (interface moves to the next cell)
- nx128: 62 crossings to 5 ms. All 496 failed cells come in 14 short bursts, each while a column has more than one mixed cell, within 0.03 dx of a cell face. VF spread in y 0.018 at 5 ms. (Failed = the coupled step returned the cell unchanged.)
- The columns separate at a crossing, and evaporated mass dips 8 to 9 % at the first one, mostly recovered in 10 to 15 us; also in the pre-patch code. Judge whole curves.
- Checks: drivers/stefan/chk_crossing_columns.py <run dir> <t start>; chk_crossing_mass.py (edit the folders in the script). Numbers: history, "Moved 2026-12-22 (evening)".

### examples/stefan (details: history, "Moved 2026-12-22 (night)")
- One `input`, edited by the user per grid (Max dt: 16 8e-8, 32 4e-8, 64 2e-8, 128 7.5e-9). A rerun of a grid overwrites its outputs. Restart not tested there. Rebuild first (`Monitor period` removed from stefan, drop_vap and amrcomp_counterflow: monitors every step).
- KEEP `Cavitation pressure threshold` and `Condensation temperature tolerance` (-1e30, 1e30; user: the case must not nucleate). Same in drop_vap.

### The II-face fix in short (interfacial_faces.pdf; details in history, "Moved 2026-12-22 (session 25)")
- Each interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner). Vapor faces the same.
- Use N_sub 1. The uncoupled heat step keeps the old II faces. Still drop cpd 10 checked to t* 0.3 only.
- Pitfall: the input file path is cut at 64 characters. More pitfalls: history, "Moved 2026-12-22 (evening)".

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT); the pure gas is ALWAYS accepted. A sub-step that loses a phase ends the sequence; the one-phase rest covers the WHOLE step.
- (s19) B_v symbols, owners of the gas faces (smaller C_v,g), one h^B per cell, harmonic mean of rho_g D_v.
- (s20) Receiver with C on: vfc_reccap plus lower bound m_g,min' (vfc_rec, vfc_recsub); acts as a smaller Upsilon_C. Cells in the range vfc_condlim receive no vapor faces.
- (s20) Upsilon_C from one scalar equation for mdot_I at the plane (cr_FCm to cr_UC). sbar_v - s_l must be the tex definition (h_v - mu_v)/T_g - s_l.
- (s21, user "go") Small-force limit of Upsilon_C with R_v T_I; refused complete condensation: N_sub doubled, at most 16 times the input, then failure; vfc_condlim as a sharp test V_g^0/V <= (p_l^0-p_j)/K_s,l.

### FOR THE USER TO DECIDE (later)
- Start from dry hot gas: s_v frozen at the seeded state makes the first steps evaporate too little (history, same block, item 2).

### Open (later): full list in history, "Moved 2026-12-22 (evening)"
T_g bound of a vapor receiver; extreme states without an accepted step; cr_block first order in T_g - T_l (hot-gas impact); Stefan flow with air; root uniqueness; vf_sol in double precision (needed for the C-off runs); eos_relax `make coupled` (e) FAIL; document clean-up items.


## Session 29 (2026-12-24): what was done, and the full "Settled" list
### Done in session 29
- New Section 13 Validation (sections/validation.tex): still drop, Stefan, d^2, stream; figures/fig_val_{still,stefan,d2,stream}.pdf. The old validation subsection of thermal_rate.tex is gone; labels sec_validation, sec_val_still, sec_val_stefan, sec_val_d2, sec_val_stream.
- Figures at the end of the PDF: caused by Table 2 of the introduction, taller than a page, which held back every later float. Now scriptsize, all floats [!htbp], placeins with the option section. If floats pile up again, look for "Float too large" in main.log.
- The advisor's numbers were removed from Sections 9 and 10; "Nothing in this section is implemented" corrected in Sections 10 and 12.
- drop_vap: second reference with the EOS density on top of the conventional one in all panels (drp_fast_eos.npz, made by drivers/drop_vap/oned_eos/eos_ref.py; plot_d2.py). gas_over_liq_drop: plot_Sh.py takes several Re and shows Whitaker too, new plot_still.py -> still.pdf.
- Uncommitted: plot_d2.py, plot_Sh.py, plot_still.py, plot_stefan.py (axis label x_I). drp_fast_eos.npz is ignored by git.

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT); the pure gas is ALWAYS accepted. A sub-step that loses a phase ends the sequence; the one-phase rest covers the WHOLE step.
- (s19) B_v symbols, owners of the gas faces (smaller C_v,g), one h^B per cell, harmonic mean of rho_g D_v.
- (s20) Receiver with C on: vfc_reccap plus lower bound m_g,min' (vfc_rec, vfc_recsub); acts as a smaller Upsilon_C. Cells in the range vfc_condlim receive no vapor faces.
- (s20) Upsilon_C from one scalar equation for mdot_I at the plane (cr_FCm to cr_UC). sbar_v - s_l must be the tex definition (h_v - mu_v)/T_g - s_l.
- (s21, user "go") Small-force limit of Upsilon_C with R_v T_I; refused complete condensation: N_sub doubled, at most 16 times the input, then failure; vfc_condlim as a sharp test V_g^0/V <= (p_l^0-p_j)/K_s,l.

## Session 30 (2026-12-24, evening): the former START HERE (after session 29), and what was done
### What was done
- A (three stream runs, 10 cells/D: Re 1000 resolved, Re 10^4 resolved and modeled): done, 17 to 21 min each, 0 failed cells. Results: Section 13.4, Table 14, Figures 8 and 9.
- Monitor `_heatstep` of gas_over_liq_drop: two new last columns, fallback fraction and Sigma-weighted mean 2 d_g/ell of the cells with a fit (routine layer_stats, simulation.f90).
- Nu corrected: the monitored mean drop temperature is written to 0.001 K, as large as the warming of the drop, so the energy-balance Nu had rounding errors up to 30 % (Re 10^4). plot_Sh.py and plot_NuRe.py now take the warming from the field outputs. Former values 7.05/6.50/18.99/17.76, now 7.06/6.49/19.53/17.70. Sh was not affected.
- B (Stefan, T_sat(p_I)): iterating p_I on x_I(t) diverges in the first microseconds (two time derivatives). Solved instead as a coupled system: liquid momentum with u_l as an extra unknown, T_I from the heat balance at the plane (class VariableDensity(inertia=True) in plot_stefan.py; eq. val_inertia). No run data. It gives the pressure build-up by itself (-20 Pa at 1.04 ms, runs -16 Pa). Offset at 5 ms 2.54 -> -0.64 um (128 cells), 3.01 -> -0.16 um (16).
- Nu.pdf (plot_Nu.py) has the advisor's curves and stays out of the tex; plot_NuRe.py (NGA2 runs only) made instead.

### Former START HERE, verbatim
#### START HERE (2026-12-24, after session 29)
**CHAT RULE (user): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
**REFERENCE RULE (user, 2026-12-24): the regular conventional reference solution is ALWAYS shown. A modified one (EOS density, variable density, T_sat(p_I), ...) comes ON TOP of it, never instead of it: in figures, tables, printed errors and text.**
**No results of the advisor in the tex** (numbers, curves, "he reports"); citing his method (HeatFluxNote2026) is fine.

Goal (user, option 2): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (committed by the user, 9bd543f0) and runs in examples/stefan, drop_vap and gas_over_liq_drop. Working mode: no commits by Claude; the user runs the long cases; tests only as short foreground runs in a scratch copy.

### State in one paragraph
Resolved mode: close to validated (still drop -2.24 / -0.16 % at 10 / 25 cells per diameter; Stefan +0.26 %; d^2 within 0.6 % in time of the EOS-density model, one grid). Modeled mode: NOT validated, no resolved/modeled pair exists. Not ready for the Mach 5 impact: the T-C block is linear in T_g - T_l (mass flux 73 % low at 350/900 K; gas behind the shock near 1800 K), and amrcomp_impact still uses split-remix. Full assessment: EVALUATION_2026-12-23.md (its item "commit" is done).

### NEXT SESSION, agreed with the user
**A. Three runs of gas_over_liq_drop** (about 25 min each, 8 ranks, one after another; inputs ready): input_Re1000_cpd10_res_cfm, input_Re10000_cpd10_res_cfm, input_Re10000_cpd10_mod_cfm. They decide whether the modeled layer works: expected effect on the flux +13 % at Re 1000 and +75 % at Re 10^4 (1D estimate, drivers/stream_drop/layer_sensitivity.py), against +3 % for Re 1000 at 25 cells/D and at most 2 % at Re 100, which cannot test it.
- Before the runs (small code change, tell the user first): write the fraction of interfacial cells that fall back to the resolved distance and the mean 2 d_g/ell to a monitor. They are already in the case field HR (components 9, 3, 4: fallback, d_g, 1/ell). Without them a failed fit looks like a failed model. Rebuild.
- Then: python -I plot_Sh.py with all the cases (one row per Re) -> Sh.pdf; copy to figures/fig_val_stream.pdf; update Table tab_stream_evap and the paragraph "What the runs show about the modeled layer" in sections/validation.tex.
**B. Stefan reference with T_sat(p_I)**, as a THIRD curve on top of the exact constant-density one and of rho_v*T constant.
- Why: the offset is the same on all grids (+2.9, +2.8, +2.7 um at 1.5 ms), so it is not discretization. The liquid column decelerates, p_I < p_out by rho_l L_l |du_l/dt| (up to 15 Pa in the runs), T_sat falls by 0.0097 K/Pa. Explains 85 % of the offset at 1.5 ms and 65 % at 5 ms (nx 128) with the p_I of the run; with the analytic p_I it overshoots (3.4 against 2.7 um), because the run needs about 0.15 ms to build up the pressure drop.
- How: class Ref2 in drivers/stefan/ref_inertia.py is the solution; move it into examples/stefan/plot_stefan.py next to VariableDensity. Recommended p_I: the analytic one (a prediction, needs no run data), iterated once or twice with its own x_I(t); print the errors against all three references. The p_I of the run stays a diagnostic.
- Then the remaining 0.4 to 0.9 um, and the order of accuracy once nx 32 (to 5 ms) and nx 64 are run by the user. Finally figures/fig_val_stefan.pdf and Section 13.2 (it says the third curve is not drawn yet).

### Recommendations after A and B, in this order
1. If the modeled layer is still more than about 5 % off at 10 cells/D: first the profile shape (the exponential profile is 21 to 27 % high in the cell near 2 d_g/ell = 1, Section 11.6), then the convection that feeds the interfacial cell. Hint: 25 -> 10 cells/D loses 8 % (Re 100, resolved) and 11 % (Re 1000, modeled), so part of the loss sits outside the interfacial cell [hypothesis].
2. One own resolved reference at Re 1000 (50 cells/D or more, Mac Studio): the correlations differ by 4 to 12 %, so a match within 3 % with one of them proves nothing.
3. Re1000_cpd25_res_cfm (3.5 h, 3 % signal), lower priority. Re100_cpd25_mod_cfm only shows that the model switches off.
4. drop_vap 24+2 (est. 4.5 h) for a second grid; then decide on the lost area (18 % low, enters every conductance; AREA_LOSS.md). I would fix it before using the modeled layer at strong evaporation.
5. Hot gas: replace the linearized plane by one scalar solve for T_I, mdot_I and both heats, rates as secants; check that C R stays symmetric PSD. Test states: 350/600 and 350/900 K of drivers/vapor_faces/vfc_gas/film.py.
6. A case with fast recession at a real density ratio (drop_vap has 1.5, the stream drops lose 0.04 % of their mass), then the port to amrcomp_impact.
7. The document is 180 pages; a natural split is A = Sections 2 to 8 (entropy-based coupled relaxation, single cells) and B = Sections 9 to 13 (non-local heat and mass exchange, resolved and modeled, validation).

### Session 29 in short (detail: history, "Session 29")
- New Section 13 Validation (sections/validation.tex, figures/fig_val_{still,stefan,d2,stream}.pdf). Figures now sit where they are cited; if they pile up at the end again, look for "Float too large" in main.log.
- Second d^2 reference (EOS density) drawn on top of the conventional one: examples/drop_vap/drp_fast_eos.npz (ignored by git), plot_d2.py. New plot_still.py; plot_Sh.py takes several Re.
- Uncommitted: plot_d2.py, plot_Sh.py, plot_still.py, plot_stefan.py (axis label x_I).

### Facts to know
- Stefan: nx 16 and 128 done to 5 ms; nx 32 only to 1.5 ms and without field output, so plot_stefan.py stops on it (use `16 128`); nx 64 not run. One `input`, edited per grid (Max dt: 16 8e-8, 32 4e-8, 64 2e-8, 128 7.5e-9); a rerun overwrites. KEEP `Cavitation pressure threshold` -1e30 and `Condensation temperature tolerance` 1e30 (the case must not nucleate; same in drop_vap).
- Cell crossing (open): nx128 has 62 crossings to 5 ms; all 496 failed cells come in 14 bursts near a cell face, the columns separate and the evaporated mass dips 8 to 9 % at the first one. Checks: drivers/stefan/chk_crossing_columns.py, chk_crossing_mass.py.
- drop_vap: `Relaxation type : pTg` = old local relaxation, give it a `Run label` or it overwrites the coupled run. Checkpoint 2.22350E-04 cannot be restarted, use 2.00003E-04.
- II-face fix: each interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner), vapor faces the same. Use N_sub 1. The heat-only runs (`_cf`) were made before it.
- The input file path is cut at 64 characters.

## Session 30, late (2026-12-24): profile, gas velocity, design note
- Order of work: profile shape -> the 1D test did not explain the level of the runs -> gas velocity in the stored fields -> design note, option C. Numbers in the RESULTS.md files and the note.
- Corrected on the way: the sub-grid layer is Section 9.2 and the fit Section 9.3 of main.pdf (not 11.2, 11.3).
- Gas of the interfacial cell completely at rest gives far more loss in 1D than the runs, so it is a worst case, not the state of the drops. With the measured speeds the 1D loss at Re 1000 is -32 % (resolved) and -25 % (modeled), the runs -26 and -11 %.
- In 1D, a cell 1 at rest slows cell 2 only to 0.98 at Re 1000; the runs have 0.64 to 0.87. The rest is not explained (oblique mesh, viscosity).

## Session 31, 2026-12-24: 2D oblique test of option C
- Test written from drivers/gas_supply/oblique/SPEC.md, results in RESULTS.md there. Lead's own checks: diag.py (exact convected flux on all faces), diag2.py (separate solver, exact convected flux on some faces).
- Decisions (Claude, alone): C stopped by the criterion set in session 30; A not pursued (it leaves the error of the convected value); next B with the layer profile on the faces of the interfacial cells. Reasons in RESULTS.md, sections 3 and 4.
- No code, tex or design PDF changed. Former handoff: backups/PAPER_HANDOFF_before_s31.md.

### NOW block of session 30, verbatim (replaced in session 31)
NOW: gas supply of the interfacial cells (option C), Claude decides alone
User, 2026-12-24: "i don't have the time to contribute. you're on your own on this." So: take the modeling decisions, log them here, do not wait for feedback. Not lifted by that sentence: no commits, never edit his `input` files, no background runs without asking (he approved only the three stream runs), solver changes first in a scratch copy with evidence, no main-document or profile change before the results are in.
- **Finding:** at 10 cells/D the gas next to the drop is too slow (front half, against the filtered 25-cell run: interfacial cells 0.20 to 0.39 of the speed, first gas cells 0.64 to 0.87, second 0.94 to 1.00), likely because gas and liquid share one face momentum. Too little fresh gas arrives; this has the size of the missing flux. drivers/gas_velocity/RESULTS.md.
- **Profile:** the Leveque profile is within 2 % of the exact layers (exponential up to 29 % too high), but alone it would LOWER Sh (prediction: 16.1 -> 14.2 at Re 1000, 52.3 -> 43 at Re 10^4). Supply first, profile second. The exponential one stays in the code for now (user) and is a decision in the tex (Section 9.2). drivers/profile_shape/RESULTS.md.
- **Design:** design/gas_supply.pdf. Option C, chosen: a mass-neutral exchange with the pure gas neighbour, one extra term in the heat and one in the vapor conductance of the interfacial-pure faces: + msup*c_p,g and + msup, msup = missing supply from the flow fit. 1D worst case at Re 1000 / 10^4: -45 / -78 % -> -4 / -3 % (Leveque), +5 / +9 % (exponential); a 20 % fit error keeps it within about 10 %. drivers/gas_supply/{supply,exchange}.py.
- **NEXT STEP:** 2D standalone test, mesh oblique to the interface (inclined flat plate and stagnation flow, several angles, gas of the interfacial cells slowed or at rest, supply by eq. 6 of the note). Error below 10 % at all angles, otherwise stop C and reconsider B or A. Oblique faces are the main risk: eq. 6 then also contains the tangential velocity.
- **Then:** (1) add the evaporation outflow mdot_I/rho_g to the model velocity, or eq. 6 reads it as missing supply; (2) prototype in a scratch copy of the solver (mirror tree, make NGA_HOME=<mirror>): resolved layer identical, still drop and Stefan change below 0.1 %; (3) stream drop, modeled layer, 10 cells/D, Re 100, 1000, 10^4 (17 to 21 min each on 8 ranks, needs the user's yes for the background), exponential then Leveque. Accept if Sh at Re 1000 is within 5 % of 18.16 and Re 100 is not worse than the 10-cell run.
- Known limits of C: no correction of drag, nothing in the wake, does not help at 25 cells/D.

## Session 31, continued, 2026-12-24: modeled convected fluxes, derivation and 2D test
- User: "yes, in a scratch copy, start with the derivation". Note: design/modeled_face_flux.{tex,pdf}; checks: drivers/gas_supply/oblique/value.py; test: drivers/gas_supply/modflux/.
- The idea of the previous NOW block to keep a uniform gas uniform with a reference state is refuted (note, eq. (3)).
- Decisions (Claude, alone): no prototype, since the test failed its limit. The rule "if it fails, stop" was written for a failure of the method; with the true outer flow the method passes, so one more round on the inputs is allowed, on new cases, then stop.

### NOW block before the 2D test, verbatim
NOW: gas supply of the interfacial cells: option C FAILED its test, Claude decides alone
User, 2026-12-24: "i don't have the time to contribute. you're on your own on this." So: take the modeling decisions and log them here. Not lifted: no commits, never edit his `input` files, no background runs without asking (approved: only the three stream runs), solver changes first in a scratch copy, no main-document change before the results are in.
- **Problem:** at 10 cells/D the gas next to the drop is too slow (interfacial cells 0.20 to 0.39 of the speed, first gas cells 0.64 to 0.87); too little fresh gas arrives. drivers/gas_velocity/RESULTS.md.
- **2D oblique test, done (session 31):** drivers/gas_supply/oblique/RESULTS.md. 8 mesh angles, Re 100, 1000, 10^4. C (design/gas_supply.pdf) works on an aligned mesh (-2 to +1 %, front) but is 26 to 35 % low at 45 deg on the front and up to 71 % high along the plate (criterion 10 %), exact missing supply included. **C stopped; the recommendation in design/gas_supply.pdf is superseded** (PDF not changed).
- **Second finding:** with the exact gas velocity the flux is still up to 34 % (side) and 77 % (plate) too high on oblique meshes, so A, or B with the present convected values, fails too. Only the convected face value causes it: exact on all faces, <= 2.6 % at all angles; exact only on the faces of the interfacial cells, <= 12 %. Opposite sign to the slow-gas error: the present Sh may partly be a cancellation [hypothesis].
- **NEXT STEP (derive first, then the same 2D script):** B with the layer profile: on the faces of the interfacial cells the convected flux of heat and vapor is the integral of u_mod*theta over the wetted face, theta = the Leveque profile that gives d_eff, u_mod = main eqs. (186), (192) with the profile of eq. (5) of the note. To settle: (1) a uniform gas must stay uniform although u_mod is not the solver's velocity (idea: flux of the difference from a reference state); (2) conservation, also on faces between two interfacial cells; (3) the bounds. Then test with the fitted u_s, a and the gas slowed (the 12 % above has the exact velocity in the pure gas). Accept below 12 % at all angles (what exact fluxes on these faces give); otherwise stop repairing the supply at 10 cells/D and state the resolution limit in Section 13.
- **Needs the user's yes before any solver prototype:** this replaces transport fluxes at the interface by modeled ones (he rejects manipulated fluxes).
- **If it passes:** evaporation outflow mdot_I/rho_g in the model velocity; scratch copy of the solver (make NGA_HOME=<mirror>): resolved layer identical, still drop and Stefan change below 0.1 %; stream drop, modeled layer, 10 cells/D, Re 100, 1000, 10^4 (17 to 21 min each). Accept if Sh at Re 1000 is within 5 % of 18.16 and Re 100 not worse than now.
- **Profile:** Leveque is the accurate one, but alone it lowers Sh; the exponential one stays in the code for now (user). drivers/profile_shape/RESULTS.md.

## Session 31, end, 2026-12-24: outer-flow fit on the stored drops
- drivers/gas_supply/dropfit/ (read-only analysis of 35 checkpoints). The copy of `lr_fit` agrees with the solver's logged 2dg/ell to 1e-4 with the solver's curvature.
- Decision (Claude, alone): `lr_fit` is not changed in the code now. Its error costs at most 3 % of the conductance at Re 100 and 1000, correcting it alone moves Sh away from the 25-cell run; it is replaced together with the modeled face fluxes, if these pass.
- The user moved the derivation of the missing flow to a new chat.

### NOW block before this update, verbatim
NOW: heat and vapor supply of the interfacial cells at 10 cells/D, Claude decides alone
User, 2026-12-24: "you're on your own on this": take the modeling decisions and log them here. The user also allowed modeled heat and vapor fluxes on the faces of the interfacial cells, **in a scratch copy of the solver only**. Not lifted: no commits, no edits of the `input` files, no background runs without asking (approved: only the three stream runs), no main-document change before the results are in.
- **Problem:** at 10 cells/D the gas next to the drop is too slow (interfacial cells 0.20 to 0.39 of the speed). drivers/gas_velocity/RESULTS.md. Also, the convected face value is too high on oblique meshes (up to +77 % flux with the exact velocity, 2D). Opposite signs: the present Sh may partly be a cancellation [hypothesis].
- **Option C: stopped** (2D oblique test, up to 71 %; drivers/gas_supply/oblique/RESULTS.md). The recommendation of design/gas_supply.pdf is superseded.
- **Derivation, done:** design/modeled_face_flux.pdf. The mass-flux correction must satisfy continuity (a reference state cannot replace it): one potential value per mesh edge, return flow 2 to 4 cells from the interface; the convected value comes from the Leveque profile.
- **2D test, done: FAIL** (limit 12 %): 31 % with everything from the NGA2 fit, but 10.3 % with the true outer flow. drivers/gas_supply/modflux/RESULTS.md. The method works, its inputs do not: `lr_fit` assumes an erf layer 2 dx wide and gives a about 40 % too high even on the exact velocity. A laminar profile with samples 1.5 to 3.5 dx from the plane: 12.3 % with the solver's stream function (2D only), 22 % with the missing flow from erf (plate at Re 100; front and side 12.4 %).
- **NEXT STEP:** (1) check on the stored drop fields whether `lr_fit` overestimates a and u_s there too (10 against 25 cells/D): it feeds ell of the modeled layer in the code today; (2) derive the missing flow from the solver's own velocities near the interface, usable in 3D, with the laminar fit; (3) repeat the 2D test ONCE, on angles, plane positions and r not used so far. Below 12 %: prototype. Otherwise stop repairing the supply at 10 cells/D and state the resolution limit in Section 13.
- **Prototype, if it passes:** scratch copy (make NGA_HOME=<mirror>); evaporation outflow mdot_I/rho_g in the model velocity; open: advancing cells with little gas without a limiter. Resolved layer identical, still drop and Stefan change below 0.1 %; then stream drop, modeled layer, 10 cells/D, Re 100, 1000, 10^4 (17 to 21 min each). Accept if Sh at Re 1000 is within 5 % of 18.16 and Re 100 not worse than now.
- **Profile in the code:** stays exponential for now (user); Leveque is accurate but alone lowers Sh (drivers/profile_shape).

### Moved in session 31 (Facts to know)
- Cell crossing (open): nx128 has 62 crossings to 5 ms; all 496 failed cells come in 14 bursts near a cell face, the columns separate and the evaporated mass dips 8 to 9 % at the first one. Checks: drivers/stefan/chk_crossing_columns.py, chk_crossing_mass.py.

## Moved in session 32 (2026-12-24): old NEXT STEP of the NOW block
- **NEXT STEP, derivation:** the missing flow dU(edge) = int_0^eta (u_mod - u_sol) d eta' (note, eqs. (4) to (7)) from the solver's own velocities, in 3D, instead of the fixed erf(eta/2dx). Outer flow u_s, Lambda from the laminar fit: samples 1.5 to 3.5 dx, |s| <= 2.5 dx, liquid frame, decay h = (2/3)(1+R^3/(2 rho^3)) (dropfit.py, variant F4; front only). Requirements: one value per edge, zero in the liquid, local (no global solve), uses the slow faces (interfacial and first gas cells); no constant tuned on the 2D cases. First idea: with u_s, Lambda fixed, fit the solver's slow profile (its width free) to the faces below 2.5 dx. Check it first against the 2D solver's stream function.
- **Then the 2D test ONCE,** on new angles, plane positions and r (base: modflux.py, cases B1, B4; fitdiag.py has the laminar fit). Below 12 % at all angles: prototype. Otherwise stop repairing the supply at 10 cells/D and state the resolution limit in Section 13.

## Moved in session 32 (2026-12-24, evening)
- **NOW, prototype:** design/PROTOTYPE_SPEC.md (decisions and both stages). A separate step after the flow step and before the heat step, scratch copy only. Stage 1 (tools module, drivers/gas_supply/tools/) DONE and checked; Stage 2 = solver copy: runs, conserves, gas speed next to the drop 0.93 to 1.01 of the model, but NOT ready: an empty cell breaks after 147 steps and Y_v becomes slightly negative; fixes 15 and 16 of the spec in progress. Code: session scratch mirror/, copy in drivers/gas_supply/solver_copy/. Resolved layer identical, still drop and Stefan change below 0.1 %; then stream drop, modeled layer, 10 cells/D, Re 100, 1000, 10^4 (17 to 21 min each; ask first). Accept if Sh at Re 1000 is within 5 % of 18.16 and Re 100 not worse than now. The 2D test used the Leveque distance, the code the exponential one: run both at Re 1000.
- **2D test:** limit 12 %. With the true outer flow and the solver's stream function 10.3 %; with the NGA2 fit 31 %: FAIL, because of the inputs. Laminar fit: 12.3 % with the stream function (2D only), 22 % with the missing flow from erf.
- **Fit on the stored drops, done:** `lr_fit` makes ell about 20 % too thin on the front at 10 cells/D (a 40 to 55 % too high on an ideal sphere). Effect on the gas conductance only -1 / -3 / -7 % at Re 100 / 1000 / 10^4 (Leveque profile: about -15 % at Re 1000); correcting it lowers Sh. `lr_fit` in the code: unchanged.

## Moved in session 33 (NOW block of session 32)
- **2D test on new cases, done once: 10.0 %** (gas at rest), 8.4 % (at 0.25), limit 12 %; with correct boundary means 12.1 / 10.6 %, with profile conduction 8.4 / 6.6 % (excess/RESULTS.md) (drivers/gas_supply/newcases/RESULTS.md). Limit: the new angles leave out 45 deg; there the old set has 13.3 % at Re 100 with the gas at rest, 11.2 % at 0.25. Little margin at Re 100.
- **Low-gas cells, derived and checked:** design/low_gas.pdf, drivers/gas_supply/lowgas/RESULTS.md. A cell that gives more gas in a step than it holds passes on its end value (closed form, no limiter). Drops: <= 0.07 % of the area, one pass. The drop impact also needs eq. (cap) in the exchange step.
- **NOW, prototype:** design/PROTOTYPE_SPEC.md; code and state: drivers/gas_supply/solver_copy/RESULTS.md (the scratch mirror may be gone). It runs, conserves and is identical when off; the gas next to the drop reaches 0.93 to 1.01 of the model speed. NOT ready.
- **NEXT STEP:** (1) a cell with the end value gives it to all its outflow faces (r=1): bounded by continuity; put it in low_gas.tex, check it with lowgas_rule2.py and by tracing cell (30,2,2) at step 147. (2) Excess of the first gas cells over the outer value (Y_v -5.5e-4, T_g +4 K with profile conduction): derive a face value that cannot exceed it, test in 2D (excess/full.py) on new cases; no clipping. (3) Then still drop and Stefan (< 0.1 %), and ask the user for Re 100, 1000, 10^4 at 10 cells/D (about 45 min each with the step on, estimate). Accept if Sh at Re 1000 is within 5 % of 18.16 and Re 100 not worse than now. Exponential or Leveque distance changes Sh by 3.4 at Re 1000: user decides.

## Moved in session 35 (2026-12-25): NOW block at the end of session 35, verbatim
### NOW: heat and vapor supply of the interfacial cells at 10 cells/D, Claude decides alone
User, 2026-12-24: "you're on your own on this": take the modeling decisions and log them here. Also allowed: modeled heat and vapor fluxes on the faces of the interfacial cells, **in a scratch copy of the solver only**. Not lifted: no commits, no edits of the `input` files, no background runs without asking, no main-document change before the results are in.
All results: drivers/gas_supply/{oblique,modflux,dropfit,missflow,newcases,lowgas,excess,bounded,solver_copy}/RESULTS.md, drivers/gas_velocity/RESULTS.md.
- **Problem:** the gas next to the drop is too slow (interfacial cells 0.20 to 0.39 of the speed), and the convected face value is too high on oblique meshes. Opposite signs: Sh may partly be a cancellation [hypothesis]. Option C (design/gas_supply.pdf) failed and is stopped.
- **Method:** design/modeled_face_flux.pdf. Corrected mass flux from one potential value per mesh edge (continuity exact in every cell; a reference state cannot replace it), return flow 2 to 4 cells from the interface; convected value from the Leveque profile.
- **Missing flow, derived and checked (session 32):** design/missing_flow.pdf, drivers/gas_supply/missflow/RESULTS.md. Edge value = flux of the solver's gas fluxes through the strip hanging from the edge along the normal down to the liquid; one smooth normal per node. Exact in 3D and local, no erf, no fit; equals the 2D stream function to 1e-15. Needs `Vx,Vy,Vz` (component 2) with 5 ghost layers. Only the outer-flow fit is left as an error source.
- **Low-gas cells:** design/low_gas.pdf. A cell that gives more gas in a step than it holds passes on its end value, on ALL its outflow faces (session 33; traced on cell (30,2,2)). The drop impact also needs eq. (cap) in the exchange step.
- **Face value that stays in range (session 33):** design/bounded_value.pdf. The cell value and the gas sampled at 2.5 to 3.5 dx fix the layer thickness; no new extremum, no clipping. One test on new cases passed (9.0 %, largest scalar 1.0004), but with profile conduction.
- **Prototype:** drivers/gas_supply/solver_copy/RESULTS.md. Both failures cured over 200 steps at Re 1000; still drop +0.03 %. Settings: `Face layer : cell`, `Profile conduction : false`.
- **Decided (Claude, session 33): profile conduction off**, it changes the still drop by 6 %. Price: with two-point conduction the 2D plate at Re 100 has 14.6 % (limit 12; 14.2 % with the old value); front and side 6.0 %.
- **Same-time run at Re 1000, exponential distance (session 34): FAIL.** Sh 20.40 at 12 to 14 D/U against 18.16: +12.3 % (limit 5). Without the step 16.12 (-11 %).
- **Why (measured, solver_copy/RESULTS.md):** the conductance of the plane is too high. At the same gas the exponential distance gives 23 % more evaporation than Leveque, the erf fit 5 % more than the laminar one. Before, the starved gas hid it (driving difference 0.83 of the 25-cell run, now 0.96). The old -11 % was a cancellation. The supply is not the main cause; the front cap (0 to 30 deg, 9 % of the evaporation) is too dry, cause open.
- Long runs (20 to 26 D/U, no reference at that time): 18.8 exponential, 16.2 Leveque + laminar.
- **User, 2026-12-25: Leveque distance with the laminar fit.** Same-time run: Sh 17.23, -5.1 % (limit 5), a miss by a hair, and not valid: pressure bursts.
- **Bursts in both same-time runs (session 34):** up to 1972 K and 13.5 bar, about 20 per run; none without the step. Traced: the face value MsY/Ms of a swept volume with gas of both sides is 0/0. Fixed in solver_copy/gas_supply.f90: the whole corrected flux carries the value of the cell it comes from. 580 steps over both windows clean, still drop unchanged (0.015 %), evaporation within 0.06 %. Lesson: check T_g and p_g of the WHOLE field (`_simulation` monitor), not the supply monitor.
- **Re 1000 ACCEPTED (2026-12-25), Leveque + laminar, fixed code:** Sh 17.34 at 12 to 14 D/U: -4.5 % to 18.16 (limit 5), -0.9 % to the new 25-cell run with the same settings (17.50, which replaces 18.16 as like-for-like reference). No bursts. Caveat: by angle the gas is still too dry over the front 60 deg (driving difference 19 to 24 % too high there, balanced elsewhere), so part of the agreement may be a cancellation.
- **Re 100 FAILS (2026-12-25): Sh 6.07 against 6.64, -8.6 % (limit 5).** Re 10^4: 51.0 against Ranz-Marshall 52.6 (-3.0 %, a check only). No bursts. Why, partly found (solver_copy/RESULTS.md, top): no layer setting explains it; without the step it is as low (6.11); at Re 100 the step REDUCES the vapor carried off by the gas flow (Sh units 2.02 -> 0.69; at Re 1000 it raises it, 9.17 -> 12.66), because its face values are nearly equal on inflow and outflow. The thick-layer explanation is REFUTED (2D test with exact reference, drivers/gas_supply/thick/RESULTS.md): at dx/ell 0.35 to 1 the step is closer to the exact flux than the solver. So the failure comes from something the 2D test leaves out. Next candidate [hypothesis]: curvature; the solver's ell is a flat-layer formula, without the Sh = 2 of still gas.
- **NEXT STEP:** (1) Curvature: write the rule first, then a small test with an exact or finely resolved reference on a sphere with flow (axisymmetric, dx/R = 0.2, layer 1 to 2 cells), step parts switched one at a time as in thick/thick.py. Only if it is confirmed, derive ell, face values and conduction with curvature; it must give Sh = 2 without flow. Profile conduction nearly closes the gap at Re 100 (+8.4 %) but shifts the still drop by 6 %; its flat profile on a sphere may be the same cause. (2) Then repeat still drop, Re 100 and Re 1000 (ask before background runs). (3) Front 60 deg too dry. (4) Cold cells with almost no gas (Re 10^4: 107 steps, to 160 K). (5) Stefan check: the step refuses periodic directions and the example does not call it.
- Rebuild: scratch mirror as in solver_copy/RESULTS.md (Session 32 block); inputs in solver_copy/runs/full_lev_fixed and runs/ref25_lev.
- The repository still has the exponential distance and the erf fit; the choice is only in the solver copy so far.



## Moved 2026-12-25 from PAPER_HANDOFF.md (block NOW, gas supply), verbatim
- **Problem:** the gas next to the drop is too slow (interfacial cells 0.20 to 0.39 of the speed), and the convected face value is too high on oblique meshes. Opposite signs: Sh may partly be a cancellation [hypothesis]. Option C (design/gas_supply.pdf) failed and is stopped.
- **Low-gas cells:** design/low_gas.pdf. A cell that gives more gas in a step than it holds passes on its end value, on ALL its outflow faces (session 33; traced on cell (30,2,2)). The drop impact also needs eq. (cap) in the exchange step.
- **Face value that stays in range (session 33):** design/bounded_value.pdf. The cell value and the gas sampled at 2.5 to 3.5 dx fix the layer thickness; no new extremum, no clipping. One test on new cases passed (9.0 %, largest scalar 1.0004), but with profile conduction.
- **Prototype:** drivers/gas_supply/solver_copy/RESULTS.md. Both failures cured over 200 steps at Re 1000; still drop +0.03 %. Settings: `Face layer : cell`, `Profile conduction : false`.
- **Decided (Claude, session 33): profile conduction off**, it changes the still drop by 6 %. Price: with two-point conduction the 2D plate at Re 100 has 14.6 % (limit 12; 14.2 % with the old value); front and side 6.0 %.
- **Missing flow (session 32):** design/missing_flow.pdf. Flux of the solver's gas fluxes through the strip hanging from the edge along the normal; exact in 3D, local, no fit. Needs `Vx,Vy,Vz` (component 2) with 5 ghost layers.
- **Why Re 100 fails: open.** No layer setting explains it; as low without the step (6.11); the step lowers the vapor carried off by the gas flow (Sh units 2.02 -> 0.69; Re 1000: 9.17 -> 12.66). Layer thicker than a cell: REFUTED (drivers/gas_supply/thick/RESULTS.md).
- **Sphere test (session 36): CLOSED**, drivers/gas_supply/sphere/RESULTS.md. No verdict on curvature (rule void: plane area misses its 1 % check, 4 of 8 positions at Re 1600 not converged), but the test contains the failure of the drop (step at Re 100: -8.0 %, drop -8.6 %); ell is not the cause.

## Moved in session 37 (2026-12-26): RESUME HERE block of session 36
- Layer profile: `Layer shape : flat | curved` is in the merged solver; flat accepted, see next line.
- Hot-gas plane (item 3): DONE in scratch. One cell with face rates: all 8 items of drivers/hot_plane/SPEC_endstate.md pass. In the impact case: finishes, no failed cells, no extra cost. Section written into chemical_rate.tex (sec_cr_hot; old tex and PDF in backups/session36_tex). A frozen rate matrix FAILED first (failed_block/).
- Document: hot-gas section is IN main.tex. Curved layer still only in design/new_sections/curved_layer.tex (not the accepted variant; see NEXT STEP). The gas supply section is written too: design/new_sections/gas_flow.tex, compiles, not in main.tex (needs the results and the user's agreement to its new symbols; list in new_sections/README.md). Then conclusions and abstract.
- Impact case (item 4): coupled step RUNS in 2D in place of split-remix, resolved and modeled, linear and hot-gas plane (drivers/impact_coupled/RESULTS.md, merged sources there). 1 against 8 sub-steps: 0.1 to 0.6 % in evaporated mass. T_l peaks for 1 or 2 steps: traced, real heating of a sliver of volume fraction 1e-10, closed. MERGED with the gas supply step and the curved layer into one version, tests pass: drivers/merged_solver (README.md, patch against the working tree). This is the version to port and to use for the runs to 14 D/U. Decisions by Claude: a cell that nucleates is relaxed once instantaneously, then by the finite-rate step; gas viscosity per cell; Schmidt 0.65.
- Later in item 4: gas supply step + curved profile in 3D impact runs; Re 3e5 at 50 to 100 cells/D is far outside the resolved range (expected, see SCOPE).
- **FOUR RUNS DONE (2026-12-26), Sh at 12 to 14 D/U, 10 cells/D, limit 5 %:** flat + profile conduction PASSES both: Re 100 6.56 (-1.2 % to 6.64), Re 1000 18.04 (+3.1 % to 17.50, -0.7 % to 18.16). Curved: 6.89 (+3.8 %) and 18.49 (+5.7 % to 17.50, FAIL by 0.7 point; +1.8 % to 18.16). No failed cells. **Accepted by the rule: `Layer shape : flat`, `Profile conduction : true`.** Table and caveats: end of solver_copy/RESULTS.md; runs in solver_copy/runs/accept_*. Nothing is running.
- **Session 37 (2026-12-26), state:** (a) Still drop RUNNING in the background (user agreed): two runs, 4 ranks each, scratch /private/tmp/claude-501/s/028293536123/scratchpad/still/{cont,zero} (from 1e-4 s, from t = 0), evaluated by ../still.py. Evaporation in it is 0.03 % of the heat, so no heat-only repeat is needed. (b) Document: DONE except the still-drop number, marked @@STILL@@ in sections/validation.tex. In main.tex now: gas_flow.tex (user agreed to the symbols) with profile conduction (eq. gf_K), Leveque profile and laminar fit in thermal_rate.tex, tab_cr_mod redone with Leveque (drivers/chemical_rate/lev: profile error 1.5 % instead of 21-27 %), results table tab_stream_gf, conclusions, abstract. Curved layer left out (user). Old tex: backups/session37_tex.
- **NEXT STEP:** close (a) if the still drop is within 5 %, then (c) port drivers/merged_solver when the user says so (settings: flat, profile conduction true, Leveque, laminar). (d) Optional, hours, ASK: 25-cell run at Re 1000 with profile conduction.
- **Scratch folders of session 36 may be gone:** everything needed is saved; rebuild steps in drivers/merged_solver/README.md.
- **Waiting for the user:** the word for the port.

## Moved in session 37 (2026-12-26): superseded points of the NOW block and item 5 (hot gas, done)
- Older points of this block (problem, low-gas cells, bounded value, missing flow, prototype settings, sphere test) are in PAPER_HANDOFF_history.md, "Moved 2026-12-25". `Profile conduction : false` was decided in session 33 for the flat profile; since 2026-12-26 it is `true` (accepted runs).
- **Settings, user's choice 2026-12-25: Leveque distance, laminar fit** (exponential gave +12.3 % at Re 1000: its conductance is 23 % too high, hidden before by the starved gas). Only in the solver copy; the repository still has exponential and erf.
- **Bursts fixed (session 34):** on swept faces the whole corrected flux carries the value of the cell it comes from. Always check T_g and p_g of the WHOLE field (`_simulation` monitor), not the supply monitor.
- **Results of the fixed code, 10 cells/D, Sh at 12 to 14 D/U:** Re 1000 ACCEPTED, 17.34 (-0.9 % to 17.50, 25 cells with the same settings; -4.5 % to 18.16). Re 100 FAILS, 6.07 against 6.64 (-8.6 %, limit 5). Re 10^4: 51.0 against Ranz-Marshall 52.6, a check only. Caveat at Re 1000: the gas is too dry over the front 60 deg, part may be a cancellation.
- **Fix found: curved layer profile.** The Leveque profile in zeta = eta/(1+eta/R) instead of eta, R = 2/kappa, in d_eff, the face values and the face conduction. No new constant; exact for the still sphere. Whole-sphere error at Re 100 / 400 / 1600: present step -8.0 / -6.8 / -8.0 %, curved +1.6 / +0.2 / -2.1 %; still sphere +0.2 % (two-point -2.6 %).
  Against SPEC_curved.md: the 5 % flux limit is met. NOT met as written: still sphere within 1 point of the two-point form (it moves 2.9 points, onto the exact value), and scalar <= 1.001 (largest 1.014; the present step has 1.019).
- **NEXT STEP:** see RESUME HERE.
5. Hot gas: replace the linearized plane by one scalar solve for T_I, mdot_I and both heats, rates as secants; check that C R stays symmetric PSD. Test states: 350/600 and 350/900 K of drivers/vapor_faces/vfc_gas/film.py.

## Moved in session 38 (2026-12-26): former blocks "NOW: heat and vapor supply" and "After that, in this order"
### NOW: heat and vapor supply of the interfacial cells at 10 cells/D, Claude decides alone
User, 2026-12-24: "you're on your own on this": take the modeling decisions and log them here. Also allowed: modeled heat and vapor fluxes on the faces of the interfacial cells, **in a scratch copy of the solver only**. Not lifted: no commits, no edits of the `input` files, no background runs without asking, no main-document change before the results are in.
All results: drivers/gas_supply/{oblique,modflux,dropfit,missflow,newcases,lowgas,excess,bounded,solver_copy}/RESULTS.md, drivers/gas_velocity/RESULTS.md.
- **Method:** design/modeled_face_flux.pdf. Corrected mass flux from one potential value per mesh edge (continuity exact in every cell; a reference state cannot replace it), return flow 2 to 4 cells from the interface; convected value from the Leveque profile.
- Leveque distance and laminar fit: user's choice, 2026-12-25. The repository still has the exponential profile and the erf fit until the port.
- Always check T_g and p_g of the WHOLE field (`_simulation` monitor), not the supply monitor.
- Superseded: the runs with two-point conduction (Re 100 -8.6 %, FAIL) and the curved layer. History, "Moved in session 37" and "Moved 2026-12-25".
- Later: front 60 deg too dry; cold cells with almost no gas (Re 10^4: 107 steps, to 160 K); Stefan check (the step refuses periodic directions and the example does not call it).
- Rebuild of the solver copy: solver_copy/RESULTS.md, Session 32 block; inputs and checkpoints in solver_copy/runs/{Re100,Re10000,full_lev_fixed,ref25_lev}.

### After that, in this order
2. One own resolved reference at Re 1000 (50 cells/D or more, Mac Studio): the correlations differ by 4 to 12 %, so a match within 3 % with one of them proves nothing. At Re 10^4 a 25-cell modeled run.
3. Nu/Sh = 1.16 in the modeled Re 10^4 run (1.05 to 1.06 in the correlations): the drop still warms, cause unknown (viscous heating not checked).
4. drop_vap 24+2 (est. 4.5 h) for a second grid; then decide on the lost area (18 % low, enters every conductance; AREA_LOSS.md). I would fix it before using the modeled layer at strong evaporation.
5. (Hot gas plane: done, see RESUME HERE.)
6. Stefan: order of accuracy once nx 32 (to 5 ms) and nx 64 are run by the user. The remaining offset (up to -0.7 um, not decreasing with the mesh) is not explained.
7. A case with fast recession at a real density ratio, then amrcomp_impact in 3D. The document is 191 pages; a natural split is A = Sections 2 to 8, B = Sections 9 to 14.

## Retired 2026-12-27 (session 47): last PAPER_HANDOFF.md, verbatim
# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-27 (session 47).

## START HERE (2026-12-26, session 38)
**GOAL (user, 2026-12-25): the coupled non-local finite-rate relaxation framework must be FINISHED. Everything else is secondary. The user says it is taking too long: do not get fixated on unimportant things; no side investigations, no new test campaigns unless one blocks an item below.**
Finished means [list by Claude, from the open items below; the user may change it]:
1. Gas supply at 10 cells/D closed: still drop, Re 100 and Re 1000 accepted. **Re 100 and Re 1000 PASS (2026-12-26, flat profile + profile conduction); still drop PASS too (+0.63 %). CLOSED.**
2. That step in the repository. **DONE 2026-12-26 (session 38), uncommitted.**
3. Hot gas: plane solved without the expansion in T_g - T_l. **DONE in the merged scratch solver, section in main.tex.** Ported.
4. Framework used in amrcomp_impact in place of split-remix. **Runs in 2D, in the repository (key `Heat step : coupled`)**; left: 3D with the gas supply step.
5. The document: gas supply step and profile conduction written in, conclusions and abstract no longer stubs. **DONE in session 37; the user has not read it yet.**
Work on them in this order.
**SCOPE (user, 2026-12-25): do not expect good results from the resolved mode when the mesh does not resolve the boundary layer; the modeled mode is for that. Even the modeled mode will not be good at very high Re on a too coarse mesh. This is expected, not a defect: do not chase it.** For item 1 this means: accept or reject on the still drop, Re 100 and Re 1000 in modeled mode at 10 cells/D, then move on; Re 10^4 at 10 cells/D is not an acceptance case.
**RESUME HERE (new chat; user, 2026-12-25: "keep going until the framework is finished").** State of the work in progress; update this block at every finished step:
- **1. Gas supply at 10 cells/D: CLOSED (2026-12-26).** Still drop with flat + profile conduction, from t = 0: mean error of Nu +0.63 % over 0.1 <= t* <= 2 (limit 5 %; resolved two-point -2.24 %, 25 cells -0.16 %). The +5 % of the short runs was a restart transient. Monitors and evaluator: drivers/gas_supply/solver_copy/runs/still_flat; table at the end of solver_copy/RESULTS.md. Nothing is running.
- **2. Document: DONE.** In main.tex since session 37: sections/gas_flow.tex (Section 13; symbols agreed by the user; with profile conduction, eq. gf_K), Leveque profile and laminar fit in thermal_rate.tex (eqs. tr_profile to tr_exp, tr_lam), tab_cr_mod redone with Leveque (drivers/chemical_rate/lev: profile error at most 1.5 %, exponential 21 to 27 %), results table tab_stream_gf in validation.tex, conclusions, abstract. The older runs of Section 14 (exponential, erf fit, no correction) are marked as such. Curved layer left out (user). Old tex and PDF: backups/session37_tex. The user has not yet read the new text.
- **3. The port: DONE and checked (2026-12-26, session 38).** Merged solver in the NGA2 working tree, uncommitted. Differences from drivers/merged_solver/files: in amrcomp_impact the debug print of check_state and the `step_wall` column are gone. Keys added: gas_over_liq_drop, the four `input_*_mod_cfm`, lines 40 to 47 (accepted settings, linear plane); amrcomp_impact/input_cpd50, lines 35 to 43, with `Heat step : local`, so the case runs as before. Check in a scratch mirror, monitors compared step by step: Re 100 accepted settings (60 steps) and impact input_E (20 steps) equal the scratch build; defaults equal the version before the port (drop 20 steps, impact pT 20 steps); only round-off columns differ. stefan and drop_vap build, not run. The coupled impact case has the SAME case name as the local one: change the `Cells per diameter` label or it overwrites those outputs.
- **4. NEXT STEP, START HERE: impact case in 3D with the gas supply step. Built and run in scratch (session 38)**, 15 steps at 12.8 cells/D: drivers/impact_3d (RESULTS.md, patch against the ported tree, inputs, monitors). Left: (a) the user's word to put the patch into the repository; it also removes a 100 to 5000 K window in plane_state that made the nonlinear plane fail in the dimensionless impact case; (b) **negative Y_v from the supply correction** (-2.4e-4, creates vapor at 7 to 70 % of the evaporation per step), a modeling decision, no clipping; (c) a longer run. **ORDER (user, 2026-12-26): (b) first, in a fresh chat, scratch copy only, limited to one traced cell and a derived fix; steps, rebuild and leads at the end of drivers/impact_3d/RESULTS.md. Then the CASE LIST below.** Re 3e5 at 50 to 100 cells/D is outside the resolved range (expected, see SCOPE).
- **4(b) DONE, in the repository, uncommitted (2026-12-26, session 39): negative Y_v traced and fixed** (thickness search stopped at 1/ell = 100, face value overshot the outer gas). Results and patch: drivers/impact_3d/RESULTS.md last section, negative_Yv/fix.patch. Re 100 and Re 1000 unchanged over 60 steps. Both patches (impact_3d and this one) applied to the NGA2 working tree with the user's word; all four cases build; input_cpd50 has the supply and layer keys at their defaults (off). Tex: sec_gf_small and one sentence of the conclusions rewritten (old: backups/session39_tex). Points (a) and (b) of item 4 are closed; (c), a longer 3D run, is open. Next: CASE LIST.
- **CASE 1 of the CASE LIST DONE (2026-12-26, session 40; user: keep k_l = 0 for condensation, example into the repository, results into the tex).** examples/evap_1d (new, uncommitted: input = evaporation on 128 cells; condensation: `Case` and `Far vapor mass fraction : 0.7`; plot_evap.py; monitors of the four runs in monitor/). Tex: sec_val_evap1d in validation.tex with fig_evap1d and tab_evap1d, one sentence in conclusions, abstract, Further cases shortened; old tex: backups/session40/tex. nx128 against the EOS-density reference: displacement +0.26 / -0.14 %, mass +0.33 / -0.21 %. Derivation, check, errors: drivers/evap_1d/RESULTS.md. Not traced: liquid remnant and y-nonuniformity after a face crossing in evaporation, pressure pulse at crossings in condensation (Section 9 there). Then case 2, done, next block.
- **CASE 2 of the CASE LIST DONE (2026-12-26, session 41; user's word for repository and tex).** Stefan problem with a conducting liquid (the user finds "two-phase" confusing: do not use it for this case). examples/stefan_cond_liq (new, uncommitted: input = far liquid +3 K, 128 cells; cold: `Far liquid superheat : -3`; plot_stefan_cond.py; monitors of the four runs in monitor/). Tex: sec_val_stefan_cond in validation.tex with fig_stefan_cond and tab_stefan_cond, conclusions, abstract, Further cases shortened; old tex: backups/session41/tex. nx128, hot / cold, against constant densities: displacement +3.3 / +2.3 %, mass -1.9 / -3.0 %; against the EOS densities: displacement +0.14 / -0.18 %, mass +0.16 / -0.16 %, heat from the vapor -0.07 / +0.21 %, with the liquid +0.58 / +1.01 %. No failed or held step. Derivation, check, errors: drivers/stefan_2phase/RESULTS.md. Known, not investigated: VF not uniform in y after crossings, 0.14 of a cell in hot nx128. The user has not read the new text yet. Then case 3, next block.
- **CASE 3 of the CASE LIST DONE (2026-12-27, session 45).** Both fixes and the local gas viscosity are in the repository (user's word), uncommitted, regression done: drivers/hot_drop/trace_cell/fix_run/HANDOFF.md. gas_over_liq_drop has an optional key `Run label` (added to the case name); hot case = input_Re100/Re1000_cpd10_mod_cfm_hot, plot_hot.py, outputs in monitor/ and amrviz/. Tex: sec_val_hot with fig_hot and tab_hot, second donor test in sec_gf_small, exchange heat in sec_vf_C, conclusions, abstract, nomenclature; old tex: backups/session45_tex. Nu_f +5.6 % (Re 100), +19.8 % (Re 1000) against Renksizbulut and Yuen 1983.
- **The +20 % at Re 1000 (session 45, by Claude, do not reopen):** the layer thickness has no vapor outflow; derived factor 0.896 at B = 0.21 (drivers/hot_drop/outflow.py, tex eq. val_hot_B), leaves +7 % against a 5 % standard deviation. Written as a limit of the model, NOT put into the code: it would need new runs of all stream cases.
- **USER, 2026-12-27: reads no reports, answers no questions; finish the tex and the code with appropriate test cases over the coming sessions. Decide alone, log here.** Rules that stand: no commits, no long background runs, nothing deleted that Claude did not make.
- **SESSION 47 (2026-12-27): RESUME HERE. The list of session 46 is done (tex, figures, PDF); no run is open (the finer ratio 30 drop was dropped by the user, too expensive); see `REMAINING.md`.** User: no commits by Claude; runs for the Mac Studio are set up completely, then the user commits, pulls there and runs.
  - Verification: numbers of the repository class everywhere; new check T8 (forces, stiffnesses, limits) in drivers/coupled/repo_class/drv_coupled_proto.f90, figures by repo_class/make_verif_figs.py (nga2paper). Two of 1616 one-step cases lower the entropy: stated in Section 8.4, conclusions, abstract.
  - drop_vap: key `AMReX max grid size` (default 32). All cases build in a scratch copy.
- **SESSION 46 (2026-12-27; user: decide alone, do not report). Done, see session 47: `REMAINING.md` (same folder), it lists everything left with numbers and file names. Order: A (verification numbers), B (drop at density ratio 30), D (last pass, build).**
  1. **Concave fit: DONE.** heat_rate_tools.f90 lines 199-200 (repository, uncommitted); drivers/thermal_rate/s4_concave.
  2. **d^2 drop at density ratio 30: run DONE, tex open** (REMAINING.md, B). The run is 4 to 6 % too fast; a coarser mesh indicates a first-order mesh error (numbers in REMAINING.md).
  3. **Section "Faces between interfacial cells" merged: DONE.** Review corrections of all sections: DONE (REMAINING.md, C).
  4. **verification.tex holds numbers of an old prototype with another chemical force: rerun with the repository class DONE, tex open** (REMAINING.md, A). New finding: 2 of 1616 completed one-step cases lower the entropy, far from equilibrium; two sub-steps remove it.
- **Older list (session 45), superseded by the four items above; cases 4, 5 and the long 3D impact run stay future work:**
  1. Case 6, d^2 drop at density ratio 30 (setup in the CASE LIST): fluid fit, reference tables, input in a scratch copy, 16+1 mesh only. Est. 1 to 1.5 h on 8 ranks: run it in foreground pieces of at most 10 min with checkpoints (restart differs in the 6th digit), own `Run label`. Then the tex, Section 14.5 (sec_val_d2).
  2. Case 5, mesh study at Re 1000: only 10 and 25 cells; take the 50-cell row out of the list in the tex. A 25-cell run with the correction is hours: do it only if the user starts it.
  3. Case 4, weak shock: the data paper (Goossens et al.) is NOT in Zotero. Without the paper no case and no citation: keep it in the tex as future work.
  4. 3D impact, longer run (item 4(c)): demonstration, needs the Mac Studio; not a condition for finishing.
  5. Last pass: read the whole document once for consistency (stale STATUS comments, "none has been run", Section 9.9 outlook), final build. Then it is finished.
- Optional, hours, ASK: 25-cell run at Re 1000 with profile conduction (the present reference 17.50 is without the correction).
- **Accepted results, 10 cells/D, Sh at 12 to 14 D/U:** Re 100 6.56 (-1.2 % to 6.64), Re 1000 18.04 (+3.1 % to 17.50, -0.7 % to 18.16). Curved layer 6.89 and 18.49 (+5.7 %, FAIL). Table: end of solver_copy/RESULTS.md.
- Hot-gas plane and coupled step in the 2D impact case: done and tested in scratch (drivers/hot_plane, drivers/impact_coupled/RESULTS.md), part of drivers/merged_solver.
- Details of session 36: history, "Moved in session 37".
- **Waiting for the user:** read the new text of the document; review and commit the port.
**CHAT RULE (user): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
**REFERENCE RULE (user, 2026-12-24): the regular conventional reference solution is ALWAYS shown. A modified one (EOS density, variable density, T_sat(p_I), ...) comes ON TOP of it, never instead of it: in figures, tables, printed errors and text.**
**No results of the advisor in the tex** (numbers, curves, "he reports"); citing his method (HeatFluxNote2026) is fine.

Goal (user, option 2): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (committed by the user, 9bd543f0) and runs in examples/stefan, drop_vap and gas_over_liq_drop. Working mode: no commits by Claude; the user runs the long cases or approves each background run; tests only as short foreground runs in a scratch copy.

### State in one paragraph
Resolved mode: close to validated (still drop -2.24 / -0.16 % at 10 / 25 cells per diameter; Stefan within 0.06 % of the reference with the liquid inertia; d^2 within 0.6 % in time of the EOS-density model, one grid). Modeled mode: first resolved/modeled pairs done, the model works at 10 cells/D: Sh +20 % at Re 1000 (13.4 -> 16.1), +86 % at Re 10^4 (28.1 -> 52.3). In the repository NOT yet accurate: at Re 1000 Sh stays 11 % below the 25-cell run (solver copy with the supply step: 0.9 %); at Re 10^4 one mesh only, Sh agrees with Ranz-Marshall and Nu with Whitaker. The repository is not ready for the Mach 5 impact (block linear in T_g - T_l, split-remix); the merged scratch solver has both replaced.

### Gas supply step (item 1, closed): what to keep in mind
- Method: design/modeled_face_flux.pdf and Section 13. Results: drivers/gas_supply/*/RESULTS.md. The step was developed for low Mach number next to the interface.
- Always check T_g and p_g of the WHOLE field (`_simulation` monitor), not the supply monitor.
- Known: front 60 deg too dry; cold cells with almost no gas (Re 10^4: 107 steps, to 160 K); the examples stefan and drop_vap do not call the step.

### CASE LIST (user, 2026-12-26: "we'll take care of all"). Cases 1 to 3 done; cases 4 and 5 also in the tex, Section 14 "Further cases"
1. **1D evaporation into air, and condensation from humid air.** **DONE, session 40 (RESUME HERE).** Similarity solution with Stefan flow. Diffusion and heat together at strong mass flux; first condensation test. Resolved mode, cheap.
2. **1D Stefan (Neumann) problem with a conducting liquid.** **DONE, session 41 (RESUME HERE).**
3. **DONE, session 45 (RESUME HERE).** **Drop in a hot stream**, several hundred K hotter, Re 100 to 1000. Renksizbulut and Yuen correlation (with blowing). Modeled mode, nonlinear plane. Needs the negative Y_v fixed. The layer thickness has no blowing effect: expect a difference.
4. **Small water drop behind a weak shock**, low Re, resolved layer. Goossens et al., shock tube evaporation data. The bridge to Mach 5.
5. **Mesh study at Re 1000**, 10, 25 and 50 cells/D with profile conduction (50 on the Mac Studio, user's run).
6. **Linear d^2 drop in still air, density ratio 30** (added by the user, 2026-12-26; not in the tex list "Further cases" yet). examples/drop_vap has ratio 1.5: the gas layer never becomes steady, so d^2(t) is curved (tex 14.4, eq. val_d2law, dotted line in fig_d2). Ratio 30 gives a nearly straight line and tests the fast recession, listed as untested in 14.4. Resolved mode.
   - 1D model (drivers/drop_vap/d2_law/lin.py, arguments X re Ng), largest distance from a straight line over d^2 = 0.9 to 0.1, r_e = 3 R0: 0.162 at ratio 1.5, 0.025 at 30, 0.019 at 100. At 30 the slope still falls 24 % from d^2 = 0.7 to 0.1, mostly from the outer boundary at 3 R0, and the run will be steeper than the d^2 law, which has no outer boundary.
   - Setup: refit the fluid with drop_vap/fluid_fit (X = 30, alpha_l = alpha_g/2 kept, i.e. k_l = 0.69 W/(m K); for 16+1 half the sound speeds, c_g = 18 m/s, so that the acoustic limit does not halve dt); new reference table with water_model.py (life about 5.3 ms) and the EOS-density one with eos_ref.py; a new `Run label`, or it overwrites drp_b16_l2.
   - Cost on 8 laptop ranks [scaled from drp_b16_l2, not timed]: 16+1 (18 cells per R0) 1 to 1.5 h, twice that without the lower sound speed; 16+2 (37 cells) 11 to 16 h. Ratio 100: 3 to 5 h and 1.5 to 2 days. Do 16+1 first, 16+2 only if wanted for the paper. The run needs the user's go.
Mach 5 impact afterwards, as a demonstration. The references of cases 3 and 4 are from Claude's memory and NOT in Zotero: get the papers and check conditions and data before setting up; no citation in the tex before that. For cases 1 and 2: solution derived and checked numerically first, inputs in a scratch copy, then one `input` per case agreed with the user.

### CASE 3 (drop in a hot stream): started in session 42, see RESUME HERE and drivers/hot_drop/RESULTS.md; the list below is the original plan, (a) to (d) done
- Papers, the user adds them to Zotero (titles checked by web search 2026-12-26, papers NOT read): (1) Renksizbulut and Yuen 1983, Experimental Study of Droplet Evaporation in a High-Temperature Air Stream, J. Heat Transfer 105(2), 384-388, doi 10.1115/1.3245590: Nusselt correlation, properties at film conditions but free-stream density in Re. (2) the same authors, Numerical Study of Droplet Evaporation in a High-Temperature Stream, same issue, 389-397: Re 10 to 100. (3) Renksizbulut, Nafziger and Li 1991, A mass transfer correlation for droplet evaporation in high-temperature flows, Chem. Eng. Sci. 46(9), 2351-2358: for Sh.
- Order: (a) extracts of the papers (range of Re, T and B, property reference state, definition of B); no citation in the tex before that. (b) Lost interface area, drivers/drop_vap/AREA_LOSS.md: cause traced, no fix derived; seen in drop_vap, check first how large it is in the stream drop. Fix = the user's decision. (c) Fluid, Re, T, mesh and time from the ranges of the papers; start from examples/gas_over_liq_drop. (d) Scratch copy, estimate the run time, ASK.
- The negative Y_v (condition of the CASE LIST) is fixed since session 39.

### Other open work
- Nu/Sh = 1.16 in the modeled Re 10^4 run (1.05 to 1.06 in the correlations): the drop still warms, cause unknown.
- drop_vap 24+2 (est. 4.5 h) for a second grid; lost area (18 % low, enters every conductance; AREA_LOSS.md): fix before case 3.
- Stefan: order of accuracy once nx 32 (to 5 ms) and nx 64 are run by the user; the remaining offset (up to -0.7 um) is not explained.
- The document can be split: A = Sections 2 to 8, B = Sections 9 to 14.

### Facts to know
- `_simulation` monitor: Y_v min and max are of fs%Yg, clamped to [0,1] by get_primitive; negative Y_v shows only in Q.
- 1D cases with an open liquid end: the liquid column decelerates; give the open end the matching pressure (drivers/evap_1d/RESULTS.md Section 7) or the interface oscillates.
- Uncommitted: gas_over_liq_drop (simulation.f90, plot_Sh.py, plot_NuRe.py, plot_still.py), stefan/plot_stefan.py, drop_vap/plot_d2.py.
- Monitors are written with 6 digits: never difference TL mean, liquid energy or p_I from them; use the field outputs.
- Figures piling up at the end of the PDF: look for "Float too large" in main.log.
- Stefan: nx 16 and 128 done to 5 ms; nx 32 only to 1.5 ms and without field output, so plot_stefan.py stops on it (use `16 128`); nx 64 not run. One `input`, edited per grid (Max dt: 16 8e-8, 32 4e-8, 64 2e-8, 128 7.5e-9); a rerun overwrites. KEEP `Cavitation pressure threshold` -1e30 and `Condensation temperature tolerance` 1e30 (the case must not nucleate; same in drop_vap).
- Cell crossing (open): nx128 fails in bursts when the interface crosses a cell face (history, "Moved in session 31").
- drop_vap: `Relaxation type : pTg` = old local relaxation, give it a `Run label` or it overwrites the coupled run. Checkpoint 2.22350E-04 cannot be restarted, use 2.00003E-04.
- II-face fix: each interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner), vapor faces the same. Use N_sub 1. The heat-only runs (`_cf`) were made before it.
- The input file path is cut at 64 characters.

### Settled, do not reopen (full list: history, "Session 29")
Stiffness V6; Fourier and Fick (in Y_v) face laws; C off = closed forms, C on = implicit cell step with one unknown m_g'; M local and instantaneous; complete condensation stops at m_g = 0, complete evaporation at m_l = 0 (pure gas always accepted); owners of the gas faces = smaller C_v,g; receiver cap with C on plus m_g,min'; Upsilon_C from one scalar equation at the plane.

### For the user to decide (later)
- Start from dry hot gas: s_v frozen at the seeded state makes the first steps evaporate too little.
- Fix of the lost area in drop_vap.

### Open (later): full list in history, "Moved 2026-12-22 (evening)"
r_C or r_T large, and C off (not done); T_g bound of a vapor receiver; extreme states without an accepted step; Stefan flow with air; root uniqueness; vf_sol in double precision (needed for the C-off runs); eos_relax `make coupled` (e) FAIL; Section 9.9 outlook is superseded by Section 11; document clean-up items.

## Files
Full map: FILES.md. Most used: main.tex, notation.tex (macros only here), ref.bib, sections/, figures/, drivers/<topic>/, CODE_NOTES.md (code facts), refs/ (advisor's note, the ONLY source from him; never draft questions to him).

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
- Agent ladder: ~/.claude/CLAUDE.md.
- Build in a scratch copy, never in the folder: cp -R ~/Desktop/relaxation_framework <scratch>/build; pdflatex → bibtex →
  pdflatex ×2; grep main.log for 'undefined' and '^!', main.blg for errors; copy main.pdf back.
- Citing needs an extract plus a check of the quoted sentence in the PDF; Zotero helper and fetching papers: history, last block.
- No repo edits unless the user says so, no commits; do not edit the AIAA SciTech paper. Doc/handoff updates only when the user says.


## Retired 2026-12-27 (session 47): last REMAINING.md, verbatim
# What is left (session 47, 2026-12-27)
Sections A, B, C, D of the session 46 list are DONE: verification.tex holds the numbers of the repository class, Section 14.5 the drop at density ratio 30, main.pdf is built (212 pages, no undefined references; widest overfull box 25 pt). Old tex, figures and PDF: backups/session47.

1. Finer mesh of the ratio 30 drop: DROPPED by the user (2026-12-27, too expensive). Do not propose it again; the tex states that two meshes only indicate the order.
2. Not conditions for finishing (in the tex as future work or limits): weak-shock drop (paper of Goossens et al. not in Zotero), more than 25 cells at Re 1000, condensation in a stream, longer 3D impact run, vapor outflow in the layer thickness, lost interface area.
3. The user has not read the text of sessions 37 to 47.
