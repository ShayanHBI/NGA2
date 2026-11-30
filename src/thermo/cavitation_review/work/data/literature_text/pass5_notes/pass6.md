# Literature pass 6: cavitation line (MD), transient onset, MD ultrasound, cluster thresholds

Conventions: plain bullets are quoted or paraphrased from the paper, with page, eq., table or fig. refs. [D] marks a number I derived and checked (scripts in `scratchpad/lit/calc/`: `cnt.py`, `line.py`, `tip.py`, `vt.py`). [I] marks an inference or a value read off a figure. J\* = 1/(Vτ) = 1/(2.4e-18 m³s) = 4.2e17 m⁻³s⁻¹ (log₁₀ = 17.6) is our model's target rate [D].

### P. Lamas et al. 2023 (J. Chem. Phys. 158:124504)
- **Method.** TIP4P/2005 water, GROMACS, 13 Å cutoff, PME, 2 fs step (1 fs at 550 K) (p. 124504-2).
  - Brute force: NpT runs of 20 000 molecules, 10 runs per state, J = 1/(⟨t⟩⟨V⟩) (eq. 2).
  - Seeding: an NVT bubble equilibrates to the critical nucleus, and CNT gives J = A exp(−ΔG_c/k_BT) (eq. 5).
    - ΔG_c = 2πΔpR_c³/3 (eq. 6).
    - Blander–Katz prefactor A = ρ_l √(ΔpR_c/(πm)) (eq. 7); "of the order of 10⁴⁰ m⁻³s⁻¹" at both T.
    - γ = ΔpR_c/2 (eq. 8).
    - Δp = p_v − p_l, with p_v taken from μ_l(T,p_l) = μ_v(T,p_v) (p. -4).
- **Coexistence.**
  - 450 K: p = 4.49 bar, γ_c = 40(1) mJ/m² (mechanical route, eq. 1).
  - 550 K: p = 39(1) bar, γ_c = 17(2) mJ/m² (p. -8).
- **Brute force at 450 K (Table I).** J runs from 4(2)e30 m⁻³s⁻¹ at −650 bar to 3(1)e33 at −750 bar. ⟨t⟩ = 300 ns to 0.5 ns, ⟨V⟩ ≈ 733–748 nm³. Barrier 15–20 k_BT (p. -7).
- **Seeding (Table II).**
  - 450 K: p_l = −135 to −436 bar, R_ed = 5.43 to 1.58 nm, log₁₀J_ed = −293 to +15.
  - 550 K: p_l = −73 to −116 bar, log₁₀J_ed = 7 to 26.
  - The equi-density radius R_ed agrees better with brute force than the Gibbs radius R_G. R_G gives rates 4–5 orders lower (p. -7, Fig. 5b).
  - [D] Recomputing the −295.4 bar row with eqs. 5–8 gives A = 2.5e40 m⁻³s⁻¹, ΔG_c = 149 k_BT, log₁₀J = −24.3 (table: −24), and γ = 36.8 mN/m (Fig. 6a). All consistent.
- **Curvature correction.**
  - γ decreases with tension, "about 1 mN m⁻¹/100 bars" for R_ed and about half that for R_G (p. -5, Fig. 6a).
  - Tolman fit γ = γ_c(1 − 2δ/R_c) (eq. 9) gives δ = 0.1 nm at both 450 and 550 K, "temperature independent" (p. -6, Fig. 6c).
  - A separate simulation gives δ = 0.091 ± 0.008 nm at 296.4 K (ref. 58, Sanchez-Burgos et al., arXiv 2023).
  - The capillarity approximation (eqs. 10–11, γ = γ_c) "underestimates J by 6 orders of magnitude" against brute force. In the experimental range it lies 5–10 orders below Seeding, but the pressure stays "quite close" because J(p) is steep (pp. -7, -9).
  - The abstract says "solid–liquid interfacial free energy". This is a typo for liquid–vapour.
- **Cavitation line (Fig. 8).** Experimental rates are 10¹⁰–10¹⁵ m⁻³s⁻¹ for quartz inclusions and isobaric superheating (p. -7).
  - 450 K: p(J = 1e10) = −41 MPa, p(J = 1e15) = −44 MPa (R_ed). Barrier there is 60–70 k_BT.
  - 550 K: −7.6 to −8.5 MPa (p. -8).
  - 296.4 K (Menzl 2016, same model): "−126 MPa" (p. -2).
  - Slope: "the pressure barely changes 3 MPa every 5 orders of magnitude change of the rate" at both 450 and 296.4 K (p. -8).
  - Only three temperatures plus a spline (Fig. 8). There is no table at 273–373 K.
  - [D] The paper's own recipe reproduces both temperatures. I used the TIP4P values γ_c (40 and 17 mN/m), p_coex (0.45 and 3.9 MPa) and δ = 0.1 nm, and solved R_c self-consistently:
    - 450 K: −40.8 / −43.9 MPa (paper: −41 / −44).
    - 550 K: −7.3 / −8.2 MPa (paper: −7.6 / −8.5).
    - At J\* the same recipe gives −45.8 MPa (450 K) and −8.8 MPa (550 K).
- **Comparison with experiments (p. -8).** Good agreement with superheating (Skripov) and quartz inclusions (Zheng 1991; Azouzi 2013).
  - TIP4P/2005 "seems to mildly overestimate the cavitation pressure", i.e. it overestimates J, possibly because the model has a smaller γ than real water.
  - Berthelot tubes, centrifuge, acoustic, shock-wave (Wurster 1995, fibre-optic hydrophone) and artificial-tree data form "a cloud located at around −25 MPa and between 0 and 25 °C", which "do not agree" with the simulations. The authors attribute these to heterogeneous nucleation.
  - Acoustic experiments probe about 10²⁰ m⁻³s⁻¹ (ref. 35), which would widen the gap. Berthelot tubes (V about 10⁻¹⁰ m³, t about 10⁴ s) probe about 10⁵ m⁻³s⁻¹, which is not enough to explain the "∼100 MPa difference" (pp. -8, -9).
  - Spall is not mentioned.
- **Fig. 8 readings at 0–55 °C [I].**
  - Wurster shock wave (blue left triangle): about −27 MPa at about 25 °C.
  - Acoustic: Galloway 1954 about −21 MPa; Greenspan & Tschiegg 1967 about −21 MPa at about 30 °C; Davitt 2010 about −34 MPa at 0 °C, −30 MPa at 20 °C, −26 MPa at 48 °C.
  - Centrifuge (Briggs 1950): −28 MPa at 10 °C.
  - Berthelot: −16 to −19 MPa at 40–55 °C.
  - Artificial tree: about −22 MPa.
  - Inclusions: Zheng 1991 −138 MPa at about 42 °C; Azouzi 2013 about −120 MPa at about 55 °C.

### Coulombel 2025 (MASc thesis, Polytechnique Montréal; ch. 3 = Coulombel & Denner, Phys. Fluids 36:122109, 2024)
- **(a) Onset criterion.**
  - Onset means R(t) > R_Ue(t). The unstable equilibrium radius solves the quasi-static p_L(R) = p_∞(t) (eq. 2.52, after Ida 2009). With viscosity it solves eq. 4.9: p_∞ = p0 + 2σ/R0·(R0/R_Ue)^{3κ} − 2σ/R_Ue − 4μṘ/R_Ue.
  - Root finding is by bisection, used only when p_C,e < p_∞ < 0. If p_∞ ≤ p_C,e then R_Ue = R_C,e, and if p_∞ ≥ 0 then R_Ue → ∞ (pp. 56–57).
  - Blake threshold: p_C = −(4/3)√(2σ³/(3R0³(p0 + 2σ/R0))) for κ = 1 (eq. 2.51). For general κ, R_C = [3κ/(2σ)·(p0 + 2σ/R0)R0^{3κ}]^{1/(3κ−1)} (eq. 4.3).
  - "Transient Blake" (extended) radius: R_C,e(t) uses 2σ + 4μṘ in place of 2σ (eqs. 4.7–4.8).
  - Timescales:
    - t_i = R0√(ρ/(p_G,0 − p_ng)) (eq. 4.11).
    - t_μ = ρR0²/μ (eq. 4.12).
    - t_σ = √(ρR0³/σ) (eq. 4.13).
    - t_d = Δx/c (eq. 4.19).
  - Dimensionless set: κ, t_μ/t_i, t_σ/t_i, τ/t_i, p_ng/p_C, R1/R0, t_d/t_i (eqs. 4.14–4.19, Table 4.3).
  - Sudden drop (Ida, eq. 4.4, "worst case"): p_ng,C/p_C ∼ 0.1–1, so Blake is an **upper** bound (p. 63, Fig. 4.8). It tends to 1 as τ/t_i grows and for nm nuclei.
  - Single sin² pulse (eq. 4.5): Blake is a **lower** bound, with p_ng,C/p_C up to about 10⁴ at small τ/t_i or large t_σ/t_i (pp. 67–68, Figs. 4.14–4.15).
  - Viscosity in R_Ue matters only for the pulse at t_μ/t_i ≲ 500, with a "bump" near t_μ/t_i ∼ 10 (Figs. 4.17–4.18).
  - Rayleigh–Plesset and Keller–Miksis give identical maps, so first-order compressibility is "negligible" (Figs. 4.11, 4.19).
  - Lithium abacus (Fig. 5.1, p. 81): −p_ng,C contours run from 10⁵ to 10⁹ Pa over R0 = 1 nm to 10 µm and τ = 0.1 ns to 100 µs. For τ/t_i ≥ 100, −p_ng,C "depends only on R0 and is equal to the Blake threshold".
  - [D] Water (σ = 72.7 mN/m, κ = 1, p0 = 0.1 MPa): Blake |p_C| = 29.6 / 39 / 46 / 126 MPa for R0 = 1.89 / 1.43 / 1.22 / 0.44 nm.
  - [D] For R0 = 1.43 nm, t_i = 3.8 ps, so τ/t_i ≈ 2.6e5 for τ = 1 µs. This is the quasi-static branch, where onset = Blake.
- **(b) Experiments.** There is no comparison with any measured onset. "Validation" is against Ida 2009's numerical two-bubble results ("very good agreement", p. 40).
  - Experiments are cited only as background: cavitation-number studies, Ida et al. 2007 (mercury, bubble injection), Sobral et al. 2024 (impulsively accelerated column, where the acceleration cavitation number "fails", p. 19), and Itoh et al. 1980/1982 (imploding liquid-metal liners, p. 2).
- **(c) Clusters and interactions.** Keller–Miksis with quasi-acoustic, time-delayed (Lagrangian wave-tracked) interactions (ch. 3). The thesis says the Keller–Miksis model limits validity to "density and speed of sound … smaller than 6% for pressures up to 50 MPa" (p. 49).
  - Two bubbles (R1,0 = 2 µm, R2,0 = 20 µm, Ida pulse with T = 10 µs, p_C,1 = −0.179 p0, p_C,2 = −0.007 p0): the larger bubble's radiated positive pressure delays the smaller one. Quasi-acoustic interactions let the small bubble cavitate at smaller spacing than incompressible interactions (Figs. 3.10–3.13, pp. 40–43).
  - 250-bubble spherical cluster (R_C = 232 µm, R0 = 2 µm or log-normal with ς = 0.7, p1 = −30 kPa vs p_C = −26.7 kPa, τ = 1.75 µs):
    - Central bubbles respond most.
    - Incompressible interactions give larger, more concentrated pressure peaks and a longer excited state.
    - Quasi-acoustic interactions are more damped and recover faster.
    - Polydisperse groups synchronise (Figs. 3.15–3.17).
  - [D] Void fraction 1.6e-4, n = 4.8e12 m⁻³, mean spacing about 59 µm.
  - Ch. 4, two bubbles:
    - Monodisperse pair: identical to a single bubble (pp. 65, 74).
    - Larger neighbour: raises p_ng,C/p_C by up to about 30% for a pulse ("∆p_ng,C/p_C ∼ 100"). For the drop it rises from 0.23 to 8.21 ("around 3500%"). The effect grows with smaller t_d/t_i and larger R1/R0 (pp. 66, 75–76).
  - Review (p. 15): interactions cause "hindered expansion", shielding of interior bubbles and cluster resonance below the Minnaert frequency.
- **(d) Shock, impact, spall.** No shock, impact or spall loading is simulated. The motivation is General Fusion's impulsively imploded lithium liner with nm-scale He bubbles (p. 2). Sobral 2024 is cited without numbers.
- **Beyond Coulombel & Denner 2026.**
  - The 2026 paper has the single-bubble Keller–Miksis pulse only, adds aluminium, and has the τ^−β law. The thesis has no power-law fit.
  - The thesis adds the Ida sudden-drop scenario (Blake as upper bound; the 2026 abstract states Blake is the lower bound "across all conditions", true for the pulse only).
  - It also adds two-bubble mono- and polydisperse maps, the viscous R_Ue variant, Rayleigh–Plesset vs Keller–Miksis, the 250-bubble cluster, the lithium abacus, and the algorithmic details (App. B: bisection-type search for p_ng,C to 0.01 precision, end criteria, undefined regions).

### Lin et al. 2025 (Ultrason. Sonochem. 120:107445)
- **Setup.** TIP4P/2005 (SHAKE) between Cu walls (EAM, Lorentz–Berthelot mixing), 16 953 molecules in an 8 × 8 × 9.45 nm box. Periodic in x and y, top wall driven by F_s = F0 sin(2πft) (eq. 8).
  - Equilibration: 10 ns at 300 K with a 0.1 fs step, NVE for water. Production: 2 ns with a 1 fs step (pp. 3–4).
  - Drive "amplitudes" of 300–2000 bar at 2–20 GHz (Table 2). These are set by mapping a 3 nm bubble's Keller–Miksis-type response (eq. 1) onto a 3 µm bubble at 0.9–1.3 bar, 20–500 kHz (pp. 4–5). They are not measured liquid pressures.
  - The 1200 bar reference is from refs. 15 and 32: "water can withstand negative pressures exceeding −1200 atm" (p. 5).
- **Findings.**
  - Two stages: cavity formation, then rapid growth.
  - Cavitation time (30% of the final bubble volume) is "approximately 50 ps, which is one-quarter of the ultrasound period" for all amplitudes (pp. 8–9).
  - Higher f makes cavitation steady. At 20 GHz there is no intersection (p. 10).
  - The cavity opens between the liquid layers attached to the Cu walls (Figs. 4–5), i.e. wall-pull geometry.
  - Water heats to about 1000 K in compression (p. 8).
- **No threshold reported.** There is no threshold vs amplitude and no Vτ scaling. The intro promises a nucleation rate "calculated and compared", but no rate values appear in the results [I].
- [D] V = 6.05e-25 m³, Vτ ≈ 1.2e-33 m³s, so 1/(Vτ) ≈ 8e32 m⁻³s⁻¹. That is 15 decades above J\*, in Lamas' brute-force regime (≈ −65 to −75 MPa at 450 K). Box-scale thresholds cannot be transferred to µs and mm scales [I].

### Shen et al. 2025 (Ultrason. Sonochem. 119:107414)
- **Model.** Keller–Miksis plus Kelvin–Voigt (μ, G) with a mean-field interaction term (eqs. 1–2). Each bubble feels Σ_j S_j(2R_jṘ_j² + R_j²R̈_j)/ρ with S_i = 2πn_i^{1/3} (eqs. 4–6, using δr_i = n_i^{−1/3}). Adiabatic gas T = T0(R0/R)^{3(κ−1)} (eq. 7).
  - Validity: void fraction ≤ 5% and δr < λ/8 (p. 3).
  - Nuclei: 6 radii (0.5, 1, 3, 6, 8, 10 µm), equal counts, 4e5 bubbles in a 3 mm cube (V = 2.7e-8 m³).
  - Water: σ = 72.5 mN/m, μ = 1 mPa s, p0 = 101.3 kPa, p_v = 2.33 kPa, κ = 1.4 (Table 1).
  - Liver-like medium: μ = 9 mPa s, G = 40 kPa.
- **Threshold definition.** The lowest p_a (CW sine, 60 cycles, cycles 35–55 analysed) at which **any** size meets one of five criteria: R_max ≥ 2R0, U_max ≥ c_g, U_max ≥ c_l, T_max ≥ 1550 K, T_max ≥ 5000 K (pp. 3–5).
- **Fit P = A f^α + B (Table 2).** Water, R_max criterion: A = 0.36, α = 0.97, B = 5e4 Pa. Across criteria α is 0.5–1 in water.
  - At 2.5 MHz: 600 kPa (R_max) vs 2000 kPa (T_max ≥ 5000 K) (p. 3).
  - [D] The fit gives 630 kPa at 2.5 MHz.
  - Blake threshold of the 10 µm bubble = 102.5 kPa (p. 3).
- **Bubble number (500 kHz).** Non-monotonic: about 120–240 kPa, peaking above 220 kPa at 3e5 bubbles, flat above 5e5. At 6e5 bubbles the void fraction is only 0.0093% (p. 11, Fig. 14).
- **Experiments compared (Fig. 1).** All are gassy-water ultrasonic thresholds of about 30 kPa to 2 MPa from 20 kHz to 2 MHz:
  - Gabrielli & Iernetti 1963: close to the T_max ≥ 5000 K and U_max ≥ c_l curves.
  - Hodnett & Zeqiri 2008 (25 kHz).
  - "Tam et al. 2017": the reference list gives Nguyen et al. 2017 (ref. 53). The text and the list are inconsistent.
  - There is no histotripsy intrinsic-threshold comparison. Vlaisavljevich is cited only in the intro (ref. 25).
- No shock, impact or homogeneous nucleation content.

### Flow with Condensation and Cavitation (Gdańsk 2006 presentation)
- Zotero item has no attachment: unavailable, not read.

## Relevance

### (1) Activation part
- **The cavitation line from P. Lamas is usable for comparison, but it is sparse.**
  - It is T-dependent but has only 296.4 K (Menzl), 450 K and 550 K plus a spline. The paper gives no 273–373 K values.
  - The verified CNT + Tolman recipe (γ_c, δ = 0.1 nm, self-consistent R_c, Blander–Katz A) reproduces Lamas at 450 and 550 K within 0.4 MPa [D]. It can therefore generate a homogeneous line at J\* from real-water σ (IAPWS) [D]:

| T (K) | Capillarity at J\* (MPa) | Tolman δ = 0.1 nm at J\* (MPa) | Tolman at J = 1e10–1e15 (MPa) |
|---|---|---|---|
| 273 | −191 | −131 | −119 / −126 |
| 293 | −173 | −121 | −110 / −117 |
| 323 | −149 | −107 | −97 / −104 |
| 348 | −130 | −96 | −86 / −92 |
| 373 | −112 | −84 | −76 / −81 |

  - Flat critical radius is 0.8–1.05 nm, so 2δ/R_c ≈ 0.2–0.25. The first-order Tolman form is stretched here [I].
  - The 293 K value with Tolman (−110 to −121 MPa) is about 5–15 MPa less negative than Menzl's −126 MPa [D/I].
- **Our λ = 1 baseline is not the homogeneous limit (needs checking).**
  - Capillarity CNT with Lamas' eqs. 10–11 reproduces −29.6 MPa at 20 °C and J\* only with σ_eff = 22.3 mN/m = 0.307 σ [D].
  - So "λ = 1 clean water" in our De Andrade parametrisation is not the homogeneous limit. The homogeneous limit is −121 (Tolman) to −173 (flat σ) MPa at the same Vτ.
  - Please check what the De Andrade 2021 formula embeds before writing that λ = 1 means "clean water" [I].
- **No paper here supports λ > 1 for shocked water directly.**
  - Lamas attributes every low-T technique giving about −25 MPa, including the only shock-wave dataset (Wurster 1995), to heterogeneous nucleation. That cloud matches our λ = 1 baseline (−29.6 MPa) to about 15% [I].
  - On that baseline, Bogach spall (39–46 MPa) needs σ_eff = 26.8–29.9 mN/m, i.e. λ = 1.20–1.34 [D]. This is the same as (p/29.6)^{2/3}, valid while the barrier ∝ (λσ)³/Δp².
  - Smaller Vτ cannot do it instead. At λ = 1, −39 MPa needs Vτ ≈ 1e-27 m³s and −43 MPa needs Vτ ≈ 2.4e-30 m³s (9–12 decades below 2.4e-18) [D].
  - So spall 39–46 MPa sits between the heterogeneous cloud (−20 to −34 MPa) and homogeneous (−110 to −126 MPa). It implies cleaner or shorter-lived nuclei than in static and acoustic tests, not homogeneous nucleation [I].
- **Coulombel's Blake mapping gives a nucleus-size reading of λ [D].**
  - Spall 39–46 MPa corresponds to the quasi-static Blake threshold of a 1.2–1.4 nm gas nucleus. Our −29.6 MPa baseline corresponds to about 1.9 nm.
  - At µs pulses these sizes are deep in the quasi-static regime (τ/t_i ∼ 1e5), so "onset = Blake" holds per thesis Fig. 5.1 and ch. 4.
  - This offers an alternative physical reading of λ as nucleus size. Continuum validity at 1 nm is doubtful [I].
- **Lin 2025:** no use for activation beyond the Vτ warning (box rate ~1e33 m⁻³s⁻¹).
- **Shen 2025:** gassy µm nuclei, kPa thresholds. Not applicable.

### (2) Relief part
- **No paper gives a relief-rate law.**
- **Coulombel supports the mechanism.** Growing (activated) bubbles radiate positive pressure that raises the local p_∞ and suppresses onset of smaller neighbours (Ida effect). The larger, first-activated nuclei dominate.
  - This argues for letting relief also cap further activation locally, i.e. ΔN saturation in activated cells [I].
- **Delayed interactions matter at our scales [D].**
  - Our relief time t_r ∝ ρ^{1/2}K^{−1/3}|p|^{−1/6}n^{−1/3} against the acoustic crossing time of the nucleus spacing t_d = n^{−1/3}/c = n^{−1/3}ρ^{1/2}K^{−1/2} gives t_r/t_d = (K/|p|)^{1/6} ≈ 1.95 for K = 2.2 GPa, |p| = 40 MPa, up to O(1) prefactors.
  - Relief therefore takes only about 2 acoustic crossings of the inter-nucleus spacing. This is the regime where Coulombel finds incompressible (instantaneous) interactions overpredict pressure peaks and shielding (t_d/t_i ∼ 1–10).
  - A local, instantaneous relief closure may overstate the relief speed [I].
  - In a compressible solver that resolves the wave field this is automatically handled once the growth is in the cell volume [I].
- **Keller–Miksis models are limited near 50 MPa.** The thesis' "<6% up to 50 MPa" makes Keller–Miksis-based onset maps marginal at spall amplitudes (39–46 MPa).
- **Shen:** mean-field interaction at void fraction 1e-4 is negligible. Not useful for relief.

### (3) In-scope experiments with a quantitative onset quantity
- **Wurster et al. 1995** (cited in P. Lamas Fig. 8, "shock wave experiments").
  - Setup: lithotripter-type shock wave with a tensile tail in water, negative pressure measured with a glass fibre-optic hydrophone. This is my reading of the title; Lamas gives no setup details.
  - Measured: peak negative pressure (the cavitation-limited tensile amplitude).
  - Value: about −27 MPa at about 25 °C [I, read from Fig. 8].
  - Ref.: 1st World Congress on Ultrasonics (1995) 635–638.
  - Best direct match to our λ = 1 baseline. The original is needed for pulse duration and focal volume.
- **Focused-acoustic cavitation** (Herbert, Balibar & Caupin 2006; Davitt et al. 2010; cited in Lamas). Sub-µs tension (MHz burst), not a shock.
  - Measured: cavitation pressure at 50% probability.
  - Values: about −34 MPa at 0 °C, −30 MPa at 20 °C, −26 MPa at 48 °C [I, Fig. 8].
  - Rate scale about 10²⁰ m⁻³s⁻¹ (Caupin et al. 2012, ref. 35), i.e. Vτ ≈ 1e-20 m³s [D], close to our 2.4e-18. At λ = 1 our CNT gives −31.3 MPa at Vτ = 1e-20 [D].
  - Good secondary check (a probability vs amplitude curve exists in the originals).
- **Sobral et al. 2024** (cited in the thesis, p. 19): impulsively accelerated liquid column, cavitation onset (Phys. Fluids 36:127147). In scope (impact-driven tension), but the thesis gives no numbers. Read the original.
- **Not in scope but a useful homogeneous reference:** quartz inclusions (Zheng 1991, −138 MPa at about 42 °C; Azouzi 2013, about −120 MPa at about 55 °C [I, Fig. 8]). Static isochoric, J = 10¹⁰–10¹⁵ m⁻³s⁻¹.
- **Not in scope:** Shen's comparisons (gassy CW ultrasound, 0.03–2 MPa), Lin (none) and Coulombel (no experiments).

## Bibitems

```latex
\bibitem[Lamas et al.(2023)]{Lamas2023}
C.~P. Lamas, C.~Vega, E.~G. Noya, E.~Sanz, The water cavitation line as predicted by the {TIP4P/2005} model, J. Chem. Phys. 158 (2023) 124504. doi:10.1063/5.0139470

\bibitem[Coulombel(2025)]{Coulombel2025thesis}
P.~Coulombel, Simulating Cavitation Bubble Dynamics: Acoustic Interactions and Characterization of the Onset of Cavitation, M.A.Sc. thesis, Polytechnique Montr\'eal (2025). https://publications.polymtl.ca/66992/

\bibitem[Coulombel and Denner(2024)]{Coulombel2024}
P.~Coulombel, F.~Denner, Modeling time-delayed acoustic interactions of cavitation bubbles and bubble clusters, Phys. Fluids 36 (2024) 122109. doi:10.1063/5.0242481

\bibitem[Coulombel and Denner(2026)]{Coulombel2026}
P.~Coulombel, F.~Denner, Cavitation onset in transient pressure fields, Int. J. Multiphase Flow 194 (2026) 105489. doi:10.1016/j.ijmultiphaseflow.2025.105489

\bibitem[Lin et al.(2025)]{Lin2025}
W.~Lin, X.~Duan, S.~He, J.~Wang, S.~Wang, Molecular dynamics simulation study of ultrasound induced cavitation, Ultrason. Sonochem. 120 (2025) 107445. doi:10.1016/j.ultsonch.2025.107445

\bibitem[Shen et al.(2025)]{Shen2025}
X.~Shen, P.~Wu, W.~Lin, Numerical simulation of cavitation threshold in water and viscoelastic medium based on bubble cluster dynamics, Ultrason. Sonochem. 119 (2025) 107414. doi:10.1016/j.ultsonch.2025.107414

\bibitem[Wurster et al.(1995)]{Wurster1995}
C.~Wurster, M.~K\"ohler, R.~Pecha, W.~Eisenmenger, D.~Suhr, U.~Irmer, F.~Br\"ummer, D.~H\"ulser, Negative pressure measurements of water using the glass fiber optic hydrophone, in: 1st World Congress on Ultrasonics (J.~Herbertz, 1995) pp. 635--638.

\bibitem[Menzl et al.(2016)]{Menzl2016}
G.~Menzl, M.~A. Gonzalez, P.~Geiger, F.~Caupin, J.~L.~F. Abascal, C.~Valeriani, C.~Dellago, Molecular mechanism for cavitation in water under tension, Proc. Natl. Acad. Sci. U.S.A. 113 (2016) 13582--13587.

\bibitem[Davitt et al.(2010)]{Davitt2010}
K.~Davitt, A.~Arvengas, F.~Caupin, Water at the cavitation limit: Density of the metastable liquid and size of the critical bubble, Europhys. Lett. 90 (2010) 16002.

\bibitem[Herbert et al.(2006)]{Herbert2006}
E.~Herbert, S.~Balibar, F.~Caupin, Cavitation pressure in water, Phys. Rev. E 74 (2006) 041603.

\bibitem[Caupin et al.(2012)]{Caupin2012}
F.~Caupin, A.~Arvengas, K.~Davitt, M.~E.~M. Azouzi, K.~I. Shmulovich, C.~Ramboz, D.~A. Sessoms, A.~D. Stroock, Exploring water and other liquids at negative pressure, J. Phys.: Condens. Matter 24 (2012) 284110.

\bibitem[Sobral et al.(2024)]{Sobral2024}
T.~Sobral, J.~Kokkalis, K.~Romann, J.~Nedic, A.~J. Higgins, Cavitation onset in an impulsively accelerated liquid column, Phys. Fluids 36 (2024) 127147.

\bibitem[Ida(2009)]{Ida2009}
M.~Ida, Multibubble cavitation inception, Phys. Fluids 21 (2009) 113302.
```
(DOIs given only where the PDF states them. The cited-only references' DOIs were not in the source PDFs.)
