# Nuclei activation / bubble-population models: literature notes

Legend: [D] = derived or checked numerically by me (python, scipy); [I] = my inference; everything else is quoted or paraphrased from the paper. Page numbers are journal pages.

### Pardo-Vigil, Pandal & González Pérez 2026 (Int. J. Multiphase Flow 202:105807)

**Model structure (p.2–3, Table 1)**
- Homogeneous mixture URANS/DDES (SST k–ω). Liquid incompressible; vapour saturated at constant ρ_V. No energy equation. Six equations: mixture mass and momentum, α transport, bubble-number transport, k, ω (p.2).
- α equation, eq. (8): ∂(αρ_V)/∂t + ∇·(αρ_V V) − ∇·(ρ_V ν_t/Sc ∇α) = S_α,cav + S_α,nuc, with Sc = 0.9 (p.3).
- **Transported bubble number density n [m⁻³]**, eq. (9): ∂(ρ_m n)/∂t + ∇·(ρ_m n V) − ∇·(ρ_m ν_t/Sc ∇n) = S_n,wall + ξ S_n,act + β + χ + n(∂ρ_m/∂t + V·∇ρ_m) (p.3). The last term comes from the chain rule (S_i = ρ_m Dn_i/Dt, eq. 10). This is a "one-group population balance" with a monodisperse R30 (p.3).
- Second history variable n0 (all free-stream nuclei ever activated), eq. (53), with the same transport form, source ε δ S_n,act (p.9). n − n0 obeys eq. (54) and carries only the wall, breakup and coalescence sources.

**Growth law and mass transfer (p.4)**
- Starts from Rayleigh–Plesset, eq. (11). Uses the asymptotic Rayleigh velocity, eq. (12): DR/Dt = ±√(2/(3ρ_L)·(p_V − p∞)).
- Schnerr–Sauer closure: α = n·(4/3)πR30³/(1 + n·(4/3)πR30³) (eq. 14); R30 = (α/(1−α)·3/(4πn))^{1/3} (eq. 15).
- Mass source, eq. (17): S_α,cav = sign(p_V − p∞)·(ρ_Vρ_L/ρ_m)·α(1−α)·(3/R30)·√(2/(3ρ_L)·|p_V − p∞|). Regularised as max(|Δp|, ε_r) with ε_r = 1e-16 (p.4).
- [D] Substituting eq. (15): α(1−α)/R30 = (4πn/3)^{1/3} α^{2/3}(1−α)^{4/3}. So dα/dt ∝ n^{1/3} α^{2/3}(1−α)^{4/3} √|Δp|. The rate grows only as n^{1/3}.
- Nucleation vapour source, eq. (20): S_α,nuc = (ρ_Vρ_L/ρ_m)·(4πR30,nuc³/3)/(1 + n·4πR30,nuc³/3)²·Dn/Dt. It matters when Dn/Dt ≳ O(10¹⁰) m⁻³s⁻¹, given n ~ O(10⁸), R30,nuc ~ O(1 μm) and DR30/Dt ~ O(1 m/s) (eq. 21, p.4).
- Vapour-pressure corrections, eq. (22): p_V = p_sat + p_turb(k,ω) (eq. 23, Bappy et al. data) + (μ_m+μ_t)γ̇ (eq. 31, Joseph shear criterion) (p.4–5). [I] These are case-specific RANS corrections, not relevant to an inviscid shock case.

**Nuclei spectrum and activation criterion (p.5–7)**
- Power-law spectrum, eq. (33): N(R) = a/R^b [m⁻⁴]. Total n = a/(1−b)·(R_max^{1−b} − R_min^{1−b}) (eq. 34). R30 is given by eq. (35).
- Bubble statics: R′_eq = 2S/(p_V + p_G − p∞) (eq. 37), with initial gas pressure p_G,0 = p∞,0 − p_V + 2S/R0 (eq. 38).
- Critical (Blake) point, eq. (40): R_c = √(3p_G,0R0³/(2S)) and p_c = p_V − 4S/(3R_c).
- Smallest nucleus activated at p∞, eq. (41): R0,min = (32S³/(27p_G,0(p_V − p∞)²))^{1/3}. [D] Eq. (41) follows from eq. (40), and my check reproduces it.
- Explicit shortcut p_G,0 ≈ p∞,0 − p_V. The paper recommends the implicit form when the largest nuclei are ≤ 1 μm (p.6).
- **Equilibrium active count**, eq. (42): n_eq(p∞) = ∫_{R0,min(p∞)}^{R_max} N dR = a/(1−b)·(R_max^{1−b} − R0,min^{1−b}).
- **Activation source** (chain rule, eqs. 43–49), eq. (50): S_n,act = ρ_m·dn_eq/dp∞·Dp∞/Dt. [D] Written out: S_n,act = −ρ_m·a·(2^{8/3}/9)·(27/32)^{b/3}·S^{1−b}·p_G,0^{(b−1)/3}·(p_V − p∞)^{(2b−5)/3}·Dp∞/Dt. I re-derived this from eqs. (41)–(42); the exponent (2b−5)/3 matches the printed form.
- Limiters:
  - ε = 0 when S_n,act < 0, so there is no deactivation (eq. 51, p.8).
  - δ = 0 when n ≥ n_eq, so the same nuclei are not activated twice (eq. 52).
  - ξ = 0 when n0 ≥ n_eq, which generalises the δ rule (eq. 55, p.9).
- Rationale: an activated bubble follows Rayleigh–Plesset until it collapses above p_V (hysteresis, Fig. 4, p.7–8).
- [I] With ε and δ (or ξ), n0 is exactly n_eq(min over the Lagrangian history of p∞). This is a deterministic version of our "V_cell·Δn_act(p_min)". There is no Poisson statistics, no homogeneous CNT term and no inertial delay: activation is instantaneous at p∞ = p_c.
- Sensitivity base case (p.7): a = 7.4e-15 m^1.1, b = 5.1, p_V = 2350 Pa, p_G,0 = 98975 Pa, S = 0.067 N/m, p∞ = 0. The source depends most strongly on b and is linear in a. It grows polynomially with tension, with exponent (2b−5)/3 ≈ 1.7 [D].
  - [D] With R_max = 100 μm: n_eq(0 Pa) ≈ 1.0e6 m⁻³ and n_eq(−1 bar) ≈ 3.1e10 m⁻³. A strong count-vs-tension sensitivity.
- Duplicate-activation demo with two equal pressure dips (Fig. 5, p.8): R_max = 100 μm, a = 7.4e-15, b = 5.1, p∞,0 = 101325 Pa.

**Wall nucleation (p.9–11)** (not needed for the bulk shock case)
- Crevice threshold, eq. (56) (Atchley–Prosperetti). Site density N_w = a′/r_c^{b′} (eq. 59). S_n,wall ∝ −ρ_m·b′a′r_c^{−b′+1}/(Δ_w S sinθ_R)·Dp/Dt (eq. 65), where Δ_w is the wall-cell thickness.
- [I] The source is divided by the cell thickness, so it is explicitly mesh dependent.
- Comparison models: Hsiao et al. 2017 used N_w = 224 cm⁻² and f_w = 22 kHz; Qin et al. 2025 used f_w = 1 Hz, N_w = 3 mm⁻² and ε_II = 500 (eqs. 68–69, p.11).
- PVC parameters: r_c/d_c = 20, θ_R = 93.7°. Wall nucleation needs p ≈ −40 kPa, which is never reached (p.15, 29).

**Breakup and coalescence (p.12–13)**
- Breakup: Martínez-Bazán frequency (eq. 70) with K_g = 0.25 and β_D = 8.2. Source β = ρ_m n f_b (binary breakup, eq. 74), active only for D30 > D*30 = (12S/(β_Dρ_L))^{3/5}ε^{−2/5}, which is O(100 μm) at ε ~ 1e4 m²/s³ (eq. 72).
- Coalescence: Yao–Morel frequency with α_max = 0.52 (eq. 75) and Prince–Blanch efficiency η_c = exp(−t′_d/t′_c) (eq. 77). Sink χ = ρ_m·½·n·f_c·η_c (eq. 76). Film thicknesses h0 = 5e-6 m and h_f = 2.5e-8 m (eq. 82).

**Few vs many nuclei (rate regimes)**
- Abundant water (n = 1.1e8 m⁻³) behaves like constant-n Schnerr–Sauer with activation at p_V. "Thermodynamic equilibrium is approached", with C_p ≈ 0 in the cavity (p.19–20, 23).
- Deplete water (a = 1.89e-23 m^1.34, b = 5.34, n = 2.3e5 m⁻³; p.13): the largest nucleus R0 = 6 μm needs below-vacuum pressure to activate. Tension is sustained near the wall, with C_p down to −0.4 at σ = 0.6 and −0.6 at σ = 0.4, without vapour: "phase equilibrium is not attained… due to the lack of available nuclei" (p.23, 25).
  - [D] C_p = −0.6 at V∞ = 10 m/s gives p − p_V ≈ −30 kPa, consistent with "minimum pressure in the order of −28 kPa" (p.29).
- [I] Their "instantaneous limit" is abundant nuclei, n ≳ 1e8 m⁻³. There is no explicit rate constant; the rate is set by eq. (17).

**Numerical checks [D]**
- Eq. (41) with S = 0.067 and explicit p_G,0 = 98975 Pa:
  - R0 = 0.5 μm gives p_c = −1.67 bar (paper: −1.65 bar, p.14).
  - R0 = 6 μm gives p_c = −1.7 kPa, below vacuum, as stated.
  - At −0.3 bar the implicit R0 = 1.17 μm and the explicit 1.52 μm both reproduce (paper p.14).
- Not reproduced: with the deplete a and b, n = 2.3e5 m⁻³ needs R_min ≈ 0.24 μm. R_min = 0.5 μm gives only ≈ 1e4 m⁻³. Either the fit constants are rounded, or the "R0 = 0.5 μm" statement is loose.
- Explicit vs implicit p_G,0: 8 % error in activated R0 at −0.1 bar and 30 % at −0.3 bar (p.14). Nuclei data vary by more than 50 % in radius and up to 10× in concentration over two years (Khoo et al. 2020; p.14).

**Mesh convergence (p.15–17)**
- GCI on the time-averaged drag coefficient C_D only, at σ = 1.0 with abundant nuclei. Three axisymmetric meshes (h = 0.87, 1.09, 1.36 mm; 5.0e5, 3.2e5, 2.1e5 cells; ratio 1.25); C_D = 0.5028, 0.5026, 0.5063.
- Apparent order p = 12.29, GCI_1 = 0.004 %; Δt = 5e-5 s; y⁺ < 5.
- [I] This does not show convergence of n, α, the detachment angle or p_min. The order of 12.29 means C_D is insensitive to the mesh, not that the cavitation fields converge. No refinement study in the deplete case.

**Validation (p.13–29)**
- Brandner et al. 2022 sphere: D = 150 mm, V∞ = 10 m/s, Re = 1.5e6, σ = 0.4, 0.6, 0.8, deplete and abundant nuclei.
- Detachment angle:
  - Abundant: "excellent agreement", ≈ 67° at σ = 0.6.
  - Deplete: experimental θ ≈ 84°; 2D URANS has a roughly constant offset of about 4° (underestimate). Constant-n Schnerr–Sauer cannot shift θ (p.18–20).
- Strouhal: computed 0.35 / 0.53 vs measured 0.39 / 0.60 (abundant, σ = 0.6 / 0.8). Deplete σ = 0.6: 0.33 vs 0.38 (p.17–18).
- 3D DES improves σ = 0.6. θ_RMS and St fall within the de Graaf et al. 2017 uncertainty (p.27–28).
- Breakup and coalescence ×10 / ×0.1: up to −4.9 % change in θ and −19.4 % in St (p.21–23). In the deplete case the cavity is fed by nuclei recirculated and broken up in the wake, with n ~ 1e9–1e10 m⁻³ there (p.21, 29–31).

### Hsiao & Chahine 2005 (J. Fluids Eng. 127:55–65)

- One-way Eulerian–Lagrangian: steady RANS (k–ε, artificial compressibility) plus Lagrangian nuclei with a surface-averaged-pressure (SAP) Rayleigh–Plesset model (eq. 6). The model includes a slip term (u−u_b)²/4 and a polytropic gas term p_g0(R0/R)^{3k}. Bubble motion follows eq. (7) with the Haberman–Morton drag (eq. 8) (p.56–57).
- No feedback to the flow and no transported number density.
- Spectrum: n(R) = dN/dR [m⁻⁴], with natural water n ∝ R^{−β}, β = 2.5–4 (p.59).
  - Case: R = 10–100 μm, α ≈ 1e-6 (Fig. 8, p.60).
  - [D] From the Fig. 8 end points, β ≈ 2.3, n_tot ≈ 1.1e6 m⁻³, α ≈ 2e-7. From the release count (142 nuclei through 7 × 5 mm at 10 m/s for 0.2 s), n ≈ 2.0e6 m⁻³. Same order of magnitude.
  - Nuclei are released at random times and positions in a "window of opportunity" (capture area). Areas 7×5, 14×10 and 28×20 mm give 142, 568 and 2272 nuclei for the three scales (p.60).
- Activation (counting) criterion, eq. (13): P_encounter < P_cr, with P_cr = p_v − (3k−1)·(2γ/(3k))^{3k/(3k−1)}·(p_g0R0^{3k})^{−1/(3k−1)} and k = 1.4 (p.60).
  - [D] For k = 1 this reduces to the Blake p_c of Pardo-Vigil eq. (40).
  - [D] With p_g0 = 1.013e5 − p_v + 2γ/R0, P_cr − p_v = −42.7 kPa, −2.0 kPa and −66 Pa for R0 = 1, 10 and 100 μm (k = 1). With k = 1.4: −59.5 kPa, −3.7 kPa and −186 Pa.
- Statistics: an acquisition time of 0.2 s vs 1 s gives "slightly smaller probability" (Fig. 9, p.60).
  - [D] From the Fig. 9 bars: 23/142 ≈ 16 % cavitating at 0.2 s vs about 159/710 ≈ 22 % at 1 s (σ = 3.0, small scale). Only about 0–10 % of the 60–100 μm nuclei cavitate, because few are captured.
- Inception defined acoustically: σ_i is where the number of acoustic peaks above a level (10 or 40 Pa, at 0.3 m) exceeds a reference rate (10 or 50 peaks/s) (Fig. 14, Table 2, p.63).
  - −C_p,min = 3.34 / 4.34 / 5.48 for the small/medium/large scales (C0 = 0.144 / 0.288 / 0.576 m, Re = 1.44e6–5.76e6).
  - σ_i(10/s > 10 Pa) = 3.28 / 4.33 / 5.47; σ_i(50/s > 40 Pa) = 3.12 / 4.28 / 5.44. Exponent γ in σ_i ∝ Re^γ: 0.357, 0.369, 0.401.
  - Finer nuclei (1–10 μm, α ≈ 1e-9): σ_i drops to 2.0 (small) vs 5.18 (large) for 50/s > 40 Pa, γ = 0.687 (Table 3, p.64). "Near inception the nuclei contributing… are only the larger bubble sizes" (p.63).
- No mesh-convergence study of the bubble statistics. The RANS grid is about 2.7e6 points with at least 16–19 points across the vortex core (p.57). Validation is the vortex velocity profiles vs Fruman et al. 1992 at α = 10° and Re = 4.75e6 (Fig. 4, p.58); the inception numbers are not compared with experiment.
- [I] Lesson: the inception threshold is a counting statistic (events per unit time above a detection level) and depends on the sampled volume. It is not a pointwise pressure.

### Maeda & Colonius 2018 (J. Comput. Phys. 371:994–1017)

- Volume-averaged compressible mixture, eqs. (1)–(13), in the dilute limit ρ ≈ (1−β)ρ_l, with zero slip and liquid-only viscous stress (eqs. 4–6, p.996). Stiffened-gas water: γ = 7.1, π∞ = 3.06e8 Pa (eq. 14, p.997). WENO5 + HLLC (p.998), RKCK4/5 with an adaptive step controlled by the bubble ODE error (C < 0.3, D < 0.15; p.1000).
- Lagrangian point bubbles. Void fraction by kernel regularisation, eq. (20): β(x) = Σ V_n δ(d_n, h). The truncated Gaussian, eq. (21), is δ = exp(−d²/2h²)/(h³(2π)^{3/2}) for d/h < 3, else 0. β̇ follows eqs. (22)–(23), with ∂V_n/∂t = 4πR_n²Ṙ_n (p.998).
- Growth law: Keller–Miksis (eq. 24) with p_n = p_B − 4μṘ/R − 2σ/R (eq. 25), plus the Preston et al. 2007 reduced heat and mass transfer (eqs. 26–27) (p.998–999). Nuclei are prescribed initially; there is **no activation or nucleation model**.
- p∞ closure (eqs. 28–31, App. C):
  - The cell pressure contains the bubble's own scattered field. p∞ is recovered as p_cell − (1/(1−C1))[p_cell − p_n − (C2 − ½)ρṘ²]. C1 and C2 come from a spherical cell of radius R_cell = (3V_cell/4π)^{1/3} (eqs. 78–82, p.1015–1016).
  - Without this closure the oscillation amplitude and the timing of the second rebound are wrong (Fig. 3b, p.1005).
- Length-scale conditions, eq. (32): {R_b, Δ} ≤ h < L_b (L_b = inter-bubble distance). Then β_max ~ R_b³/h³ < 1, so R_b < h (eqs. 33–34, p.1000).
  - h may be increased dynamically if R_b grows.
  - If h ≥ L_b (kernels overlap), "the model tends to recover solutions of classical ensemble averaged equations" (p.1000).
- Convergence (p.1005–1006, Fig. 4b): one 10 μm bubble driven by 1 cycle at 300 kHz and 1 atm. Error norms L1, L2, L∞ of the scattered pressure at 1.7 mm (eq. 64) were measured for Δ ≈ 50–300 μm (Δ/R0 ≈ 5–30). They decrease between half and first order, "but… some saturation of the error is evident". The peak is captured "even with the grid size much larger than the bubble size".
  - [I] The paper states the kernel width h only as an inequality. Convergence is for grid size Δ at bubble scale R ≪ Δ, not for nucleation.
- Bubble screen (p.1006–1009): 10 μm bubbles, β0 = 0.5–8e-5, 1 MPa and 300 kHz, Δ = 100 μm. The 2D reduced model with white-noise sub-grid p′ (λ_c = n_b^{−1/3}, σ_λ = λ_c/2, N_φ = 100; eqs. 50–56) is valid when there are more than about O(10) bubbles per sampling window (Fig. 8). Without the noise closure, ∫V_max dt is 28 % low; the mean void fraction is unaffected (p.1009).
- Cloud (p.1009–1013): 625 bubbles, mean R = 10 μm (s.d. 2.5 μm), cloud radius 2.5 mm, β0 = 4.87e-5, 10 cycles at 300 kHz and 1 MPa, Δ = 100 μm, 572³ grid. β_max = 1.41e-3 at t = 53.6 μs. Proximal/distal shielding: the distal half grows about 50 % less. The comparison with a 335 kHz, 6 MPa high-speed image is qualitative only (Fig. 14).

### Gatica, van 't Wout & Haqshenas 2025 (Phys. Fluids 37:037116)

- Single isolated gas bubble, sinusoidal drive P_inc = P_a sin ωt (eq. 2). Wall-pressure term, eq. (1): P = (P0 + 2σ/R0 − p_v)(R0/R)^{3κ} + p_v − 2σ/R − 4μṘ/R − P0 − P_inc. No mass or heat transfer (p.037116-2).
- Models: Rayleigh–Plesset (eq. 3), Keller–Miksis (eq. 4), Gilmore with Tait n = 7 and C = √(c² + (n−1)H) (eq. 5) (p.-2/-3).
- Four stable/transient classifiers (p.-3/-4):
  1. Flynn dynamical threshold, R̈ = IF + PF (eqs. 6–8): transient if IF ≤ PF at the minimum of PF. The transition radius comes from the energy-dissipation cycle; the result is compared with R_max.
  2. Acoustic emission, eq. (9): kurtosis > 13 and crest factor > 7 means transient.
  3. Mach number Ṙ_max/c > 1, otherwise R0 < the resonance radius.
  4. R_max > R_crit, with R_crit^{3κ−1} = (3κ/2σ)(P0 + 2σ/R0 − p_v)R0^{3κ} (eq. 10, RP and KM). Eq. (11) is used for Gilmore and omits p_v. [D] For κ = 1 this is the Blake R_c of Pardo-Vigil eq. (40).
- Parameters (Table I, p.-5): R0 = 1–20 μm, P_a = 0.2–3 MPa, f = 0.02–2 MHz, T = 10–60 °C; 10 samples each, 10⁴ cases × 12 (model, classifier) labels. p_v = 3270 Pa, P0 = 100 kPa, κ = 1.33. LSODA over 20 periods at 1e5 steps per period (p.-4).
- Results:
  - Labels are 60 % stable / 40 % transient. Full agreement among the four classifiers is rare. RP labels "transient" more readily than KM or Gilmore (Figs. 4–5, p.-6/-7).
  - Random forest with 15 trees: per-combination accuracy 91 % (Fig. 6). Combined ensemble accuracy 0.823 with MAE 0.060 (mean). Likelihood design: accuracy 0.625, MAE 0.049 (Table III, p.-7).
  - Examples: R0 = 10 μm, 0.3 MPa, 1.2 MHz gives R_max < 1.3R0 (stable). R0 = 6 μm, 2 MPa, 1.2 MHz gives about 4R0, then collapse (transient) (Figs. 2–3, p.-6).
  - Transient cavitation is most likely near resonance (about 1.7 μm at 2 MHz, 3.4 μm at 1 MHz at 20 °C) and at higher P_a and T (p.-8).
- No mesh, nucleation-rate or bubble-population content. [I] Relevant only as evidence that the "onset" label depends on the model and criterion at the ~10–40 % level, and that Blake R_crit (eq. 10) is the common activation criterion.

## Relevance

**(a) Activation statistics**
- Adopt a transported history variable, Pardo-Vigil's n0 (eq. 53): ∂(ρn0)/∂t + ∇·(ρn0u) = ρ·max(0, −dn_act/dp·Dp/Dt)·1[n0 < n_act(p)].
  - [I] This equals n_act(min p along the Lagrangian path). It is our V_cell·Δn_act(p_min) term in conservative, transportable form, and avoids double counting on repeated dips (Fig. 5 demo, p.8).
  - [I] In a compressible shock code, Dp/Dt is large at shocks. A safer equivalent is the cell update n0 ← max(n0, n_act(p_cell)) applied after the transport step. It is identical to their ε/δ-limited source and needs no Dp/Dt.
- Activation threshold: their n_act(p) (eqs. 41–42) is a Blake cumulative count over a power-law spectrum. This is consistent with Hsiao eq. (13) and Gatica eq. (10) [D].
  - [I] It sits in our framework as the heterogeneous term Δn_act(p_min). Our CNT J (homogeneous, or λ-reduced) is the separate rate term ∬J dV dt. Pardo-Vigil has no J term and dismisses homogeneous nucleation at −100 MPa.
- Use n0 (expected count) to form ΔN = V_cell·n0 + ∬J dV dt and P = 1 − e^{−ΔN}.
  - [I] Pardo-Vigil is deterministic (fractional n everywhere). That is fine for n ≳ 1e8 m⁻³ but wrong for deplete water: at n = 2.3e5 m⁻³ and Δx = 0.2 mm, V_cell·n ≈ 2e-6 nuclei per cell. Only the Poisson/stochastic version gives sensible, sparse inception.
- Spectrum parameters to start from:
  - Abundant n = 1.1e8 m⁻³; deplete a = 1.89e-23 m^1.34, b = 5.34, n = 2.3e5 m⁻³ (AMC tunnel, Brandner 2022).
  - Generic a = 7.4e-15 m^1.1, b = 5.1, R_max = 100 μm.
  - Hsiao: β ≈ 2.3–4, α ≈ 1e-6 over 10–100 μm, n ≈ 1–2e6 m⁻³ [D].
  - [D] n_act is steep: at b = 5.1 it is about 1e6 m⁻³ at 0 Pa and 3e10 m⁻³ at −1 bar. The expected count is therefore governed by the tension tail, as in our CNT model.
- Use the implicit p_G,0 = p0 − p_v + 2S/R0 for nuclei ≤ 1 μm. The explicit shortcut errs by 30 % in R0 at −0.3 bar (p.14). At MPa tensions R0,min ≪ 1 μm, so implicit is required [I].

**(b) Growth-limited relief**
- Rate law per unit volume (dilute, Rayleigh asymptote, Pardo-Vigil eqs. 12, 16–17): dα/dt = 4πnR²Ṙ with Ṙ = √(2Δp/(3ρ_l)).
  - [D] In Schnerr–Sauer form: dα/dt = (36π n)^{1/3} α^{2/3}(1−α)^{4/3} √(2Δp/(3ρ_l)). [D] Exactly equal to eq. (17) with eq. (15) substituted. It scales with n only as n^{1/3}.
- Mapping to pressure relaxation [D, 0-D closed cell, constant liquid bulk modulus K = ρ_l c_l²]:
  - dp_l/dt = −K·dα/dt and Δp = Δp0(1 − α/α*), with α* = Δp0/K.
  - With r = R/R*, R* = (3α*/(4πn))^{1/3} and U0 = √(2Δp0/(3ρ_l)): dr/ds = √(1−r³), s = tU0/R*.
  - Relief time: t_relief = (R*/U0)·∫₀¹ dr/√(1−r³) = 1.402·R*/U0. The constant is Γ(1/3)Γ(1/2)/(3Γ(5/6)), checked by quadrature. The approach is finite-time (√ law), not exponential.
  - So t_relief ∝ n^{−1/3}·Δp0^{−1/6}·K^{−1/3}·ρ_l^{1/2}.
  - Full Rayleigh–Plesset with inertia gives 0.77× this estimate: 2.93 vs 3.80 μs at n = 1e8, and 0.63 vs 0.82 μs at n = 1e10 (Δp0 = 10 MPa, R0 = 1 μm). It overshoots to compression (rebound), so a pure relaxation model loses the ringing [I].
- Numbers [D] (K = 2.2e9 Pa, ρ_l = 1000):

| Δp0 | n (m⁻³) | t_relief | R* |
|---|---|---|---|
| 10 MPa | 1e6 | 17.6 μs | 1.03 mm |
| 10 MPa | 1e8 | 3.8 μs | 221 μm |
| 10 MPa | 1e10 | 0.82 μs | 48 μm |
| 10 MPa | 1e12 | 0.18 μs | 10 μm |
| 1 MPa | 1e8 | 5.6 μs | — |
| 1 MPa | 1e10 | 1.2 μs | — |

  - [I] Compare the cell acoustic time Δx/c ≈ 0.13 μs at Δx = 0.2 mm. For any realistic n ≤ 1e12 m⁻³, relief is slower than a cell crossing, so instantaneous pTg relaxation overstates relief, and does so increasingly under refinement.
- Equivalent linear mechanical coefficient for a finite-rate solver [D] (Pelanti-type dα/dt = μ_M·(p_g − p_l)):
  - Inertial regime: μ_M,eff = 4πnR²·√(2/(3ρ_lΔp)). It depends on the current R and Δp, so it is nonlinear and grows as R² during the event.
  - Viscous-limited start (4μ_lṘ/R = Δp): μ_M = 3α/(4μ_l).
  - Rate in pressure units: 1/τ_M = K·μ_M,eff.
  - [I] Pardo-Vigil carries R through n and α (R30). The nuclei count n from part (1) together with the cell α is enough to define R and the rate; no extra transported radius is needed in the monodisperse approximation.
- Few vs many nuclei [I]:
  - n → ∞ recovers instantaneous mechanical equilibrium. This matches Pardo-Vigil's abundant case, where C_p ≈ 0 inside the cavity.
  - Small n gives sustained tension without vapour: deplete case, −28 kPa held at the wall (p.29).
  - When n^{−1/3} > Δx (n < 1.25e11 m⁻³ at Δx = 0.2 mm), a cell holds less than one nucleus. The "rate" then really belongs to one bubble whose far field spans several cells. Maeda's p∞ correction (eq. 31) shows the cell pressure must not be used directly as the driving pressure once the bubble's own relief is felt in the cell.

**(c) Mesh-convergence lessons**
- Pardo-Vigil shows convergence only of C_D (GCI 0.004 %, p = 12.3). Nothing on α, n or p_min. Their wall source divides by the wall-cell thickness Δ_w (eq. 64), which is explicitly Δ-dependent [I]. Do not cite it as evidence that activation fields converge.
- Maeda: convergence requires a regularisation width h that is a model length, with {R_b, Δ} ≤ h < L_b. Refinement at fixed h converges (scattered-pressure error, roughly half to first order, Δ = 50–300 μm for R0 = 10 μm). Once h ≥ L_b the model reverts to the ensemble-averaged continuum.
  - [I] For our part (3): the activation and relief source should be smeared over a physical length (the inter-nucleus spacing n^{−1/3}, or the activated bubble's influence radius), not over a cell. Then the expected count ∫n_act(p_min)dV, which is an integral over a fixed physical volume, can converge even when the pointwise peak tension does not.
- Hsiao: inception is an event rate per unit time above a detection level. It depends on the sampled volume (window of opportunity) and the acquisition time (16 % vs 22 % cavitating for 0.2 vs 1 s) [D]. [I] This supports judging onset by integral counts (ΔN over the focal region), not pointwise thresholds.
- Gatica: even for a single bubble, the transient/stable label differs across RP, KM, Gilmore and the four classifiers for much of the parameter space (82 % ensemble accuracy). [I] Expect order-10 % ambiguity in any R_max- or Mach-based "growth happened" diagnostic; prefer a count-based criterion.

## Bibitems

```latex
\bibitem[{Pardo-Vigil et~al.(2026)Pardo-Vigil, Pandal, and Gonz{\'a}lez P{\'e}rez}]{PardoVigil2026}
A.~Pardo-Vigil, A.~Pandal, J.~Gonz{\'a}lez P{\'e}rez,
Nuclei activation and bubble population dynamics in cavitation: A comprehensive two-equation model,
Int. J. Multiphase Flow 202 (2026) 105807.
\doi{10.1016/j.ijmultiphaseflow.2026.105807}

\bibitem[{Hsiao and Chahine(2005)}]{Hsiao2005}
C.-T.~Hsiao, G.~L.~Chahine,
Scaling of tip vortex cavitation inception noise with a bubble dynamics model accounting for nuclei size distribution,
J. Fluids Eng. 127 (2005) 55--65.
\doi{10.1115/1.1852476}

\bibitem[{Maeda and Colonius(2018)}]{Maeda2018}
K.~Maeda, T.~Colonius,
Eulerian--Lagrangian method for simulation of cloud cavitation,
J. Comput. Phys. 371 (2018) 994--1017.
\doi{10.1016/j.jcp.2018.05.029}

\bibitem[{Gatica et~al.(2025)Gatica, van~'t Wout, and Haqshenas}]{Gatica2025}
T.~Gatica, E.~van~'t Wout, R.~Haqshenas,
Classifying acoustic cavitation with machine learning trained on multiple physical models,
Phys. Fluids 37 (2025) 037116.
\doi{10.1063/5.0255579}
```
