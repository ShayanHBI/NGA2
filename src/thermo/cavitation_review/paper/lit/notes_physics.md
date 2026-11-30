# Literature notes, part 1: cavitation physics, experiments, and the relations they established

Scope: introduction material for a paper on cavitation-onset models in compressible two-phase CFD of water drops under shock or impact loading (µs time scales, MPa to tens of MPa tension). Modelling and CFD papers are covered elsewhere and appear here only when they report an experimental fact.

Conventions
- Every number carries source + page / eq. / table / fig. Pages are journal pages, with these exceptions: Khoo 2020 and Cai 2016 are accepted manuscripts (manuscript pages), Sobral 2024 and Huneault 2019 are arXiv preprints (arXiv pages), Brennen and Franc & Michel are book pages, and Kedrinskii is book pages.
- [D] = derived or reproduced by me numerically. Inputs are stated next to the number. Water properties come from IAPWS surface tension (De Andrade eq. 14) and the Wagner–Pruss p_sat.
- [I] = my inference. [F] = value read off a figure (about ±10 % unless stated).
- Sign convention: "tension" or "|p|" is positive. p_cav is negative.
- Texts were extracted to `paper/lit/text/` (`<Key>.txt` with layout, and `<Key>_raw.txt` without).

---

## 1. Mechanisms and regimes

### 1.1 Three classes of nuclei, three pressure ranges
| Regime | What nucleates | Typical onset tension in water near room T | Key evidence |
|---|---|---|---|
| Homogeneous (molecular) | Thermal density fluctuations, no impurity | ≈ 120–170 MPa at 20–25 °C (theory, MD); ≈ 120–140 MPa measured only in quartz inclusions | Caupin & Herbert 2006 p. 1001; Herbert 2006 p. 041603-3; Menzl 2016 p. 13585; Magaletti 2021; Azouzi 2013; P. Lamas 2023 |
| "Intrinsic" / clean-water plateau (heterogeneous on nm-scale, ubiquitous, non-depletable sites) | Unknown nm-scale sites: type-I impurities that lower the barrier (Herbert), or ≈ 2–5 nm stabilised gas nuclei (Mancia, Maxwell, Vlaisavljevich) | ≈ 20–33 MPa at 0–25 °C, nearly independent of method, gas content, volume and time | Herbert 2006; Caupin & Herbert 2006 §5; Briggs 1950; Maxwell 2013; Vlaisavljevich 2016; Mancia 2021; Davitt 2010 |
| Gas / crevice / skin nuclei (µm, depletable, history-dependent) | Free micro-bubbles stabilised by skins, gas in wall or particle crevices | ≈ 0.01–1 MPa in tap or tunnel water; up to a few MPa in distilled, settled or filtered water | Brennen 2013 ch. 1; Mørch 2015; Khoo 2020; Kedrinskii 2005 ch. 6; Caupin & Herbert 2006 §6.2 |

Homogeneous limit
- Capillarity CNT with V = (10 µm)³ and τ = 1 s predicts P_cav = −168 MPa at 20 °C (Caupin & Herbert 2006 p. 1001).
  - Herbert's thin-wall approximation (TWA) with Vτ = 1 m³ s at 300 K gives −128 MPa and R_c = 1.1 nm, "close to the interface thickness" (Herbert 2006 p. 041603-3).
  - [D] De Andrade eq. 11 with σ = σ∞ (Ψ = 1) gives −168 MPa at 20 °C for V0 t_N = 1.73 mm³ × 50 ns.
- MD with TIP4P/2005 at 296.4 K, V = 1000 µm³, τ = 1 s, J = ln2/(Vτ): p_cav ≈ −126 MPa (Menzl 2016 p. 13585 and Fig. 4 caption).
  - Plain CNT "underestimates the cavitation rates by more than 15 orders of magnitude" (p. 13585).
  - The authors conclude that experiments at about −25 MPa are "indeed heterogeneous" (p. 13585).
- Diffuse-interface fluctuating hydrodynamics with the IAPWS-95 EOS (Magaletti 2021):
  - p_cav = −127.6 MPa at 25 °C for V_lτ = 1000 µm³·s.
  - p_cav changes by < 10 % over V_lτ = 1–10⁶ µm³·s.
  - The model gives ≈ −118 MPa at ≈ 50 °C, against Azouzi's −120 MPa at ≈ 55 °C (text near Fig. 2).
- TIP4P/2005 cavitation line at experimental rates J = 10¹⁰–10¹⁵ m⁻³s⁻¹ (P. Lamas 2023 p. 124504-8):
  - −41 to −44 MPa at 450 K;
  - −7.6 to −8.5 MPa at 550 K.
  - "the pressure barely changes 3 MPa every 5 orders of magnitude change of the rate" (p. 124504-8).
  - Low-T experiments of all techniques form "a cloud located at around −25 MPa and between 0 and 25 °C" that "do not agree" with simulation; the authors attribute them to heterogeneous nucleation (p. 124504-8).
- Measured homogeneous-range tensions exist only in quartz inclusions:
  - Zheng 1991: −140 MPa at 40–47 °C, V = 4.2×10⁻⁶ mm³, τ = 1 s (Herbert 2006 Table I).
  - Azouzi 2013: a 570 µm³ inclusion, ρ = 922.8 kg m⁻³, Pcav around −120 MPa, rates 2.5×10¹¹–3×10¹⁴ m⁻³s⁻¹ (Azouzi 2013 pp. 39–40, Methods).
- Dynamic experiments claimed homogeneous or near-homogeneous:
  - Ando, Liu & Ohl 2012: −60 ± 5 MPa in air-saturated water in a 170 × 400 µm PDMS channel. The tension comes from a laser-shock reflection lasting < 10 ns, with (Vτ)⁻¹ ≈ 10¹¹ mm⁻³s⁻¹. The threshold is obtained by matching bubble positions to the Euler-simulated minimum-pressure contour (PRL 109 pp. 044501-1 to -4).
  - Stan 2016: −137 to −152 MPa (±34–41 MPa) at ≈ 2 ns decompression in 55–71 µm drops. The authors say "we cannot conclude that spallation occurred through homogeneous nucleation" (p. 2058; Table 1).

Clean-water plateau ("intrinsic threshold")
- Herbert 2006, focused 1 MHz acoustics, ultrapure degassed water:
  - Pcav from −26.4 MPa (0.1 °C) to −16.5 MPa (80 °C) in run 0 (p. 041603-13).
  - The eight-run average goes from −26 to −17 MPa (p. 041603-14).
  - −24 MPa at 20 °C in Table I.
- Caupin & Herbert 2006 p. 1009: "they all obtain Pcav around −25 MPa at room temperature" (Berthelot, centrifuge, acoustics, shock), "far away from the theoretical value (from −120 to −140 MPa)".
- Histotripsy "intrinsic threshold" in distilled degassed water: 24–33 MPa across groups (Vlaisavljevich 2016 p. 1065; Maxwell 2013 p. 450).
  - Independent of gas content: tap water at 90 % O₂ gives 26.0–26.4 MPa, against 26.9–28.1 MPa for distilled water at about 10 % O₂ (Maxwell 2013 p. 457).
  - Independent of tissue stiffness in water-based media (Maxwell 2013 abstract).
- Mancia 2021 p. 1029:
  - Thresholds from different groups and waveforms differ by < 4 MPa.
  - 40 % air saturation leaves the 24 MPa threshold unchanged.
  - Acoustic thresholds "even in highly purified water, are measuring a threshold for heterogeneous rather than homogeneous cavitation".
- Two nucleus types are distinguished by statistics (Herbert 2006 §VI A, pp. 041603-15/16):
  - Type I lowers the barrier and is plentiful, with concentration > (λ/16)⁻³ ≈ 2800 mm⁻³. It gives CNT-shaped S-curves.
  - Type II is deterministic (Blake-like): a pressure threshold per impurity, e.g. a gas pocket of R = 2σ/P_t ≈ 5.8 nm for P_t ≈ −25 MPa.
  - Type II is "excluded" because the S-curve did not change with frequency (λ³ scaling) between 1 and 1.3 MHz.
  - If cavitation is heterogeneous, the sites are type I, "present in all the water samples we have tested".

Gas and crevice nuclei
- Ordinary water (tap, sea) has tensile strength "typically well below 1 bar" (Mørch 2015 abstract).
- Micron-sized air microbubbles "seem to persist almost indefinitely and are almost impossible to remove completely" (Brennen 2013 ch. 1 p. 8).
- Free bubbles dissolve, so stabilisation is required:
  - Harvey crevice model, or Fox–Herzfeld/Yount organic skin (Brennen ch. 1 pp. 18–19; Mørch 2015 pp. 1–2; Caupin & Herbert 2006 §6.2 p. 1011).
  - Caupin & Herbert "believe that gas bubbles trapped on cracks are a more frequent source" (p. 1012).
- Galloway (cited in Herbert 2006 p. 041603-3 and Caupin & Herbert p. 1008): −0.1 MPa for air-saturated distilled water, −20 MPa for distilled water degassed to 0.02 % saturation.
  - "Most acoustic experiments" fall between +0.1 and −1 MPa "because of the presence of cavitation nuclei" (Caupin & Herbert p. 1008).
- Hydrophobic smooth wafers nucleate at P > −4 MPa on trapped gas (Bremond et al., cited in Caupin & Herbert p. 1012).
- Strength after filtering (Greenspan & Tschiegg, cited in Mørch 2015 p. 4): water held > 200 bar "for seconds" once motes were filtered to 0.2 µm. Below 0.2 µm, the gas content did not affect the strength.

### 1.2 Dependence on temperature, sampled volume and duration
- Temperature
  - Clean-water plateau: |Pcav| falls monotonically with T.
    - Herbert: 26 → 17 MPa from 0.1 to 80 °C, with no minimum (p. 041603-13).
    - Vlaisavljevich: 29.8 → 14.9 MPa from 10 to 90 °C, Pearson r = 0.99 (p. 1069).
  - Briggs's centrifuge shows a maximum of 277 bar at 10 °C and a collapse below 5 °C (Briggs 1950 p. 721). No other technique reproduces this, and Mørch attributes the maximum to interfacial water (Mørch 2015 pp. 3–4).
  - Homogeneous theory has no maximum (Caupin & Herbert §5).
- Volume and time
  - In the homogeneous and type-I regimes, p_cav depends on V and τ only logarithmically (Herbert 2006 eq. 3 and p. 041603-3; Magaletti 2021: < 10 % for six decades of Vτ).
  - In the gas-nucleus regime, onset needs at least one activatable nucleus in V. It is then a counting problem whose result depends on the spectrum (§2.10) and on history (§2.11).
- Duration
  - Shorter pulses raise the attainable tension in all regimes:
    - Kedrinskii Table 6.2: distilled water, 1.8 → 6.5 MPa as the shock duration drops from 6 to 2.9 µs.
    - Kedrinskii p. 235: a tension front of 0.1 µs reaches −17 MPa, but only −3 MPa if the front is 1 µs.
    - Stan 2016 p. 2058: "as decompression times decrease from ∼20 ns to ∼2 ns, the negative pressures increase from ∼−40 MPa to below −100 MPa".
  - In plate-impact spall the strength is nearly rate-independent at ε̇ = 2×10⁴–1.4×10⁵ s⁻¹ (Bogach & Utkin 2000 abstract).
- Herbert 2006 Table I (most negative values per method; V, τ chosen where |P| is within 1 % of its minimum):

| Method | Ref. in Herbert | T (°C) | V (mm³) | τ (s) | 1/(Vτ) (mm⁻³s⁻¹) | Wall | Pcav (MPa) |
|---|---|---|---|---|---|---|---|
| Berthelot | [17] | 40 | 1 | 20 | 5×10⁻² | Pyrex | −16 |
| Berthelot | [19] | 53 | 47 | 5 | 4.3×10⁻³ | stainless | −18.5 |
| Centrifuge (Briggs) | [21] | 10 | 0.38 | 10 | 2.6×10⁻¹ | Pyrex | −27.7 |
| Shock wave (Wurster 1995) | [22] | 25 | 0.003 | 10⁻⁸ | 3.3×10¹⁰ | silica fibre | −27 |
| Acoustic (Greenspan & Tschiegg) | [26] | 30 | 200 | 0.1 | 5×10⁻² | none | −21 |
| Inclusions (Zheng) | [30] | 40–47 | 4.2×10⁻⁶ | 1 | 2.4×10⁵ | quartz | −140 |
| Acoustic (Herbert) | this work | 20 | 2.1×10⁻⁴ | 4.5×10⁻⁸ | 1.1×10¹¹ | none | −24 |

- Wurster: a focused lithotripter-type shock with a fibre-optic hydrophone (FOPH).
  - Cavitation occurred at −27 MPa on the fibre with a rigid reflector.
  - With a soft reflector they reached "−59 MPa without cavitation at the fiber tip", but cavitation "actually occurs away from the fiber tip" (Caupin & Herbert p. 1008).
  - Wurster 1995 is not in the index.

### 1.3 Shock-loaded (spall) water: a separate data class
- Planar plate-impact spall at 20 °C (VISAR, 1D, about 1 µs triangular pulse):
  - P_s = 39–46 MPa for compression amplitudes of 150–430 MPa;
  - 22.5 MPa at 1050 MPa;
  - fresh tap water (41.0 MPa) is the same as distilled water (Bogach & Utkin 2000 Table 1, p. 753).
- Both Bogach & Utkin (p. 752) and Sosikov 2008 (p. 905) argue two things:
  - the µs pulse confines fracture to a thin layer, reducing the number of heterogeneous sites;
  - "the precompression in the shock wave is likely to result in the collapse of the pores, which also intensifies homogeneous nucleation".
- Contrast at 0.7 °C: P_s rises from 20 to 50 MPa as ε̇ goes from 1.8 to 5.2×10⁴ s⁻¹ (Sosikov 2008 abstract).
- Low-rate shock methods give 1–2 MPa:
  - bullet-piston: Grady 1988 Table 4 p. 375 (1–1.7 MPa); Huneault 2019 Table IV (0.9–1.8 MPa);
  - underwater explosion near a free surface: Wilson et al. p* = 0.85 MPa for settled tap water and 1.5 MPa for deionised, vacuum-evaporated water (cited in Kedrinskii 2005 p. 224);
  - electron-beam loading of a thin layer gave p* = 60 MPa, "explained by the very short loading time" (Carlson & Henry, cited in Kedrinskii p. 224).
- Interpretation: the order-of-magnitude rise from bullet-piston (≈10² s⁻¹) to plate impact (≈10⁴ s⁻¹) "suggests" a change from heterogeneous to homogeneous cavitation (Huneault & Higgins 2019 pp. 9–10, arXiv).
  - [I] Their conclusion sentence states the direction backwards.
  - Their own PDMS data: P_s = 22.6–22.8 MPa, independent of ε̇ (0.6–4.5×10⁴ s⁻¹), shock pressure (≤ 0.77 GPa) and viscosity (0.05–29 Pa s) (p. 6).

---

## 2. Relations and correlations

### 2.1 CNT nucleation rate and Fisher-type cavitation pressure
- Critical radius and barrier (Brennen 2013 ch. 1 eqs. 1.4–1.6):
  - p_C = 2S/R_C;
  - W_CR = (4/3)πR_C²S = 16πS³/(3Δp_C²).
- Rate (Brennen eqs. 1.8–1.9): J = J₀ exp(−W_CR/kT), with J₀ = N(2S/πm)^{1/2} (Blander & Katz).
- Strength at rate J (Brennen eq. 1.10): Δp_C = [16πS³/(3kT ln(J₀/J))]^{1/2}.
  - "Errors in J₀ are minor" because J₀ enters only through ln(J₀/J) (p. 10).
  - For superheat-limit data, the critical barrier is Gb ≈ 11.5 (Fig. 1.5, p. 12).
  - "homogeneous nucleation theory becomes virtually irrelevant in water at normal temperatures" (p. 13).
- Herbert 2006 eqs. 2–3 (p. 041603-3): Γ₀ ≈ [(4/3)πR_c³]⁻¹ k_BT/h, and
  P_cav = P_sat − [16πσ³/(3k_BT ln(Γ₀Vτ/ln 2))]^{1/2}.
  - This is defined at Σ = 1 − exp(−ΓVτ) = ½.
  - "the dependence of Pcav on Γ₀Vτ is weak, so that it can be considered as an intrinsic property of the liquid".
- Fisher (1948) form, as used in Coulombel & Denner 2026 eq. 8: p_frac = −[16πσ³/(3kT ln(N t_frac kT/h))]^{1/2}, with T = 300 K and t_frac = 10⁻⁶ s.
- Effective Vτ for a focused spherical wave (Herbert eq. 7): V_exp τ_exp = 3^{3/2}λ³τk²T²/[4π²(∂lnE/∂ln|P|)²E_b(P_min)²].
  - With TWA, the result is 1 MHz: Pcav = −182.5 MPa at 20 °C (p. 041603-9).
- Space–time equivalence (Cai 2016 eqs. 4–6, MD of LJ and Cu):
  - p = 1 − exp[−(N/ε̇)∫₀^{ε*}J(ε)dε];
  - at equal probability, P* depends on N and ε̇ only through ζ = ε̇/N;
  - "increasing system size is equivalent to decreasing strain rate proportionally" (manuscript p. 5).
  - For Cu, P* falls by ≈ 40 % over ≈ 17–20 decades of ζ [F, Fig. 4a]. "size effects outweigh rate effects" (manuscript p. 10).

### 2.2 Herbert's probability curve and its steepness ξ
- Fit form (Herbert eqs. 9, 12): Σ(P_min) = 1 − exp{−ln2 · exp[ξ(P_min/P_cav − 1)]}. It is first written with V_rms/V_cav (eq. 9) and converted to pressure with eq. 11.
- Steepness:
  - Definition: ξ = −(P_cav/k_BT)(∂E_b/∂P) at P_cav (eq. 13).
  - TWA prediction: ξ_TWA = 2 ln(Γ₀Vτ/ln 2) ≈ 95, "practically independent of temperature" (eq. 14, p. 041603-14).
- Measured ξ:
  - 45.2 ± 1.3, 44.7 ± 1.1, 44.0 ± 1.8 and 43.3 ± 1.2 at P_stat = 0.48, 1.04, 1.60 and 5.57 MPa (4 °C, Table II).
  - It decreases from ≈ 47 at 273 K to ≈ 36 at 353 K [F, Fig. 17].
  - Neither P_cav nor ξ depends on static pressure between 0.5 and 9 MPa (pp. 041603-13/14).
- The measured ξ is about half the CNT value, which is part of the evidence that clean-water cavitation at −25 MPa is not homogeneous (§VI).
- Type-I reading (eq. 15): Γ₀ = n₀k_BT/h.
  - n₀ = 1.4×10⁷ mm⁻³ at 0.1 °C and 9.1×10⁴ mm⁻³ at 80 °C.
  - σ_eff = 14.7 mN m⁻¹ (0.1 °C) and 11.1 mN m⁻¹ (80 °C).
  - With the homogeneous Γ₀, σ_eff = 18.7 mN m⁻¹ reproduces −24 MPa at 20 °C (p. 041603-15).
- Type-II test (App. B, eq. B8): a power-law threshold distribution dn/dP between P₁ and P₂ (P₂/P_cav = 0.8, exponent 11/2) fits a single transducer.
  - However, n₀λ³[P_cav/(P₂−P₁)]^{13/2} = (3.62 ± 0.10)×10⁷ for both 1 and 1.3 MHz.
  - Type II would require this quantity to change by a factor of 2.2 between the two frequencies, so type II is excluded (p. 041603-16).
- Tap water: the centre of the S-curve is "similar", but the foot is "much broader". This indicates "a broad distribution of dilute impurities" triggering at less negative pressure (Fig. 23 caption, p. 041603-17).
- Erf form used by the histotripsy groups (Vlaisavljevich 2016 eq. 1; Maxwell 2013 eq. 6): P(p⁻) = ½[1 + erf((p⁻ − p_t)/√(2σ²))]. Vlaisavljevich prints "½ + erf", a typo [I]. ±σ spans P ≈ 0.15–0.85.

### 2.3 Curvature (Tolman) corrections and the CNT prefactor
| Source | Form | δ | Conditions | Effect |
|---|---|---|---|---|
| Menzl 2016 eq. 2 | g(v) = 4πr²γ₀/(1+2δ/r) + pv | +0.195 nm (γ₀ = 20.24 k_BT nm⁻²) | TIP4P/2005, 296.4 K | p_cav ≈ −126 MPa; plain CNT under-predicts J by > 15 orders |
| P. Lamas 2023 eq. 9 | γ = γ_c(1 − 2δ/R_c) | 0.1 nm, "temperature independent" (450, 550 K); 0.091 ± 0.008 nm at 296.4 K (their ref. 58) | TIP4P/2005 seeding + brute force | Capillarity "underestimates J by 6 orders" (p. 124504-7); γ falls ≈ 1 mN m⁻¹ per 100 bar (p. 124504-5) |
| Magaletti 2021 Fig. 4 | σ = σ₀/(1+2δ/R) | 0.0758, 0.0684, 0.0889, 0.184 nm at 50, 150, 250, 350 °C | DI model, IAPWS-95 | p_cav = −127.6 MPa at 25 °C |
| Azouzi 2013 p. 39 | σ(R) = σ_bulk/(1 − 2δ/R) | −0.047 nm | quartz inclusion, data-fitted | σ reduced by 7.4–9 % across T; CNT-predicted T_min = 317.6 K vs measured 321.4 ± 4.3 K |
| Kuksin 2010 p. 174101-4 | γ/γ∞ = 1/(1+2δ/r) | δ* ≈ 0.24–0.25 (T* = 0.5–0.7), ≈ 0.1 (T* = 0.8), LJ units | LJ MD | Needs J₀ = 3×10⁵ (reduced) and Tolman δ; flat-γ CNT under-predicts J "by many orders of magnitude" |

- [I] The Tolman correction moves the homogeneous limit from about −165 to about −125 MPa at room temperature. It does not bridge the gap to the −25 MPa plateau.

### 2.4 De Andrade et al. 2021: phenomenological CNT with activity factor Ψ(T)
- Work and Laplace relation: W* = (1/3)σ4πr*² (eq. 6) = (16π/3)σ³/(P′ − P_l)² (eq. 7).
- Rate (eq. 8): J_ss = J₀ exp(−W*/k_BT), with J₀ = N₀(2σ/πm)^{1/2} and N₀ = ρ_L/m (p. 2873).
- Count and detectable rate (eqs. 9–10): Γ = V₀∫J_ss dt ≈ J*_ss V₀ t_N, and J*_ss = Γ/(V₀ t_N).
- Nucleation pressure (eq. 11): P_l^N = P_v − (1/ζ)[16πσ³/(3k_BT ln(J₀V₀t_N/Γ))]^{1/2}.
  - Poynting factor ζ = 1 − ρ_v/ρ_l + ½(ρ_v/ρ_l)² (p. 2873).
  - IAPWS saturated densities (eqs. 12–13); flat surface tension σ∞(T) = 235.8×10⁻³ x^{1.256}(1 − 0.625x) N m⁻¹, with x = 1 − T/T_c (eq. 14).
- Effective tension (p. 2874): σ_E = Ψ_E σ∞.
- Fit (eq. 16): Ψ_E(T) is found by minimising |P_l^N(T, Ψ_E(T)) − P_EXP(T_EXP)|.
  - Fitted values span 0.26–0.32 (p. 2875, Fig. 1c).
  - Linear regression (eq. 17): Ψ_E(T) = 0.4869 − 6.1425×10⁻⁴ (T + 273.15), with T in °C, valid 0–90 °C.
  - Extrapolated linearly over 90–110 °C (R² = 0.7374); held constant at Ψ_E(110 °C) above 110 °C (p. 2875).
- V₀ and t_N used in the fit (p. 2875):
  - V₀ is the −3 dB ellipsoid of a 2 MHz transducer (Sonic Concepts H148), printed "V₀ = 1.73 m³".
  - [D] It must be 1.73 mm³: Γ/(V₀t_N) = 1/(1.73×10⁻⁹ × 5×10⁻⁸) = 1.16×10¹⁶ m⁻³s⁻¹, which is exactly the J*_ss quoted on pp. 2874 and 2876.
  - t_N = 1/(10f) = 5×10⁻⁸ s and Γ = 1. Γ is not stated explicitly [I, inferred from the J* value].
- Data used in the fit (p. 2875), "mainly based on three studies and two different techniques":
  - [15] Vlaisavljevich et al. 2016 (histotripsy, 10–90 °C);
  - [21] Davitt, Arvengas & Caupin 2010, *EPL* 90:16002, "Water at the cavitation limit". This is acoustic cavitation in ultrapure degassed water by the Caupin group with the same focused-transducer technique as Herbert 2006. **This EPL paper is not in the index**; the index's Davitt 2010 is the J. Chem. Phys. EOS paper.
  - [42] Briggs 1950, centrifuge, 20–50 °C only (the paper says "0.38 mm³ [26]", citing Herbert's Table I for Briggs's volume).
  - The Fig. 2 asterisks also show Ψ values from [22] Caupin et al. 2012 (J. Phys.: Condens. Matter 24:284110; not in the index).
  - The text describes [15] and [21] together as "two to six cycles generated from a 1.1-MHz piezoelectric transducer … sample of approximate volume 2.1×10⁻⁴ mm³". [I] That matches the Caupin-group set-up (Herbert 2006 Table I: 2.1×10⁻⁴ mm³; 1 MHz) but not Vlaisavljevich: an 18-element 1 MHz transducer, < 2 cycles, −6 dB focal volume 6.5 × 1.3 × 1.5 mm, V_f = 6.64 mm³ (Vlaisavljevich pp. 1066, 1068).
- Previously reported scalar factors (p. 2874): 23.7 % of σ∞ ([21], up to 200 °C); 25–27.5 % ([15]).
- **Independence verdict [I]:**
  - Comparing a Ψ(T)-based model with Vlaisavljevich 2016 or Briggs 1950 is not independent: both are fitted data.
  - Comparison with Herbert 2006 is only quasi-independent. Herbert is not in the fit, but Davitt EPL (same laboratory, technique and water preparation) is.
  - Independent tests of eq. 17 would be: Maxwell 2013 (20 °C only), Mancia 2021 (24 MPa), Azouzi/Zheng (homogeneous, should fail), spall (Bogach, Sosikov), and the drop and column data of §3.
- Reproduction of eq. 11 with eq. 17 [D] (P in MPa; columns: V₀t_N of De Andrade, Vlaisavljevich's own Vτ = 6.64 mm³ × 0.5 µs, Herbert's own Vτ = 2.1×10⁻⁴ mm³ × 45 ns):

| T (°C) | Ψ | P (De Andrade Vτ) | P (Vlaisavljevich Vτ) | P (Herbert Vτ) | Vlaisavljevich p_HIT | Herbert Pcav |
|---|---|---|---|---|---|---|
| 0.1 | 0.319 | −33.4 | −32.4 | −36.5 | — | −26.4 |
| 10 | 0.313 | −31.0 | −30.0 | −33.9 | −29.8 | — |
| 20 | 0.307 | −28.7 | −27.8 | −31.4 | −28.9 | −24 (Table I) |
| 40 | 0.295 | −24.4 | −23.7 | −26.7 | −24.7 | ≈ −22 [F, Fig. 18] |
| 60 | 0.282 | −20.6 | −20.0 | −22.6 | −21.8 | — |
| 80 | 0.270 | −17.2 | −16.7 | −18.9 | −17.4 | −16.5 |
| 90 | 0.264 | −15.7 | −15.2 | −17.1 | −14.9 | — |

  - Eq. 17 reproduces Vlaisavljevich to ≤ 1.2 MPa.
  - It is 4–7 MPa more negative than Herbert at 0–20 °C [D].
  - Changing Vτ by 5 decades shifts P by ≈ 3 MPa [D], the same logarithmic insensitivity Lamas reports.
- Vlaisavljevich's own CNT (eq. 2): p_CNT = [16πα³/(3k_BT ln(Γ₀V_fτ_f/ln 2))]^{1/2}.
  - Inputs: Γ₀ = 10³⁴ (units not stated), V_f = 6.64 mm³, τ_f = half period, α = 0.275 σ (p. 1068).
  - The paper gives 29.5 MPa at 1 °C and 17.5 MPa at 100 °C. [D] reproduced: 29.6 and 17.5 MPa, using Γ₀ in m⁻³s⁻¹.
  - "The largest difference between p_CNT and p_HIT was 3.7 MPa, which was observed at 90 °C" (p. 1070).
- De Andrade also says (p. 2874) that Stan 2016 reached "about −100 MPa", with "transient tensions … of about 30–40 fs".
  - [I] This is wrong: 30–40 fs is the X-ray pulse length (Stan p. 2055). The decompression time was ≈ 2 ns (Stan p. 2058).
  - De Andrade quotes J*_ss ≈ 4.78×10²⁶ m⁻³s⁻¹ for Stan (p. 2874).

### 2.5 Blake threshold (quasi-static mechanical instability of a gas nucleus)
- Franc & Michel 2004 eqs. 2.1–2.4 (pp. 17–18): isothermal gas, constant gas mass, quasi-static.
  - p∞ = p_g0(R₀/R)³ + p_v − 2S/R.
  - Minimum at R_c = R₀[3p_g0/(2S/R₀)]^{1/2}, with p_c = p_v − 4S/(3R_c).
  - "The difference p_v − p_c is the static delay to cavitation" (p. 19). Inception occurs when p_min reaches the susceptibility pressure p_s, the critical pressure of the largest nucleus (eq. 2.19, p. 30).
- Brennen ch. 2 eqs. 2.41–2.47 (pp. 39–41): the same result in polytropic form.
  - No stable equilibria exist for 4S/3R < p_V − p∞ < 2S/R (eq. 2.47).
  - The critical nucleus size is "given approximately by 4S/3(p_V − p∞)*", where (p_V − p∞)* "is some representative measure of the tension" (p. 42).
- Small-nucleus limit (2S/R₀ ≫ p₀): |p_B − p∞| = 4S/(3√3 R₀) (Mancia 2021 eq. 6). It gives R₀* = 2.32 nm for p_B = 24 MPa (p. 1029); [D] 2.34 nm with S = 72.8 mN m⁻¹.
  - Same limit: Holland & Apfel 1989 eq. 2; Khoo 2020 eq. 1 (diameter form).
- Normalised Blake pressure (Holland & Apfel eq. 2): p_B/P₀ = 1 + (4/9)X_B[3X_B/(4(1+X_B))]^{1/2}, with X_B = 2σ/(R₀P₀).
- [D] Small-nucleus mapping (S = 72.8 mN m⁻¹):

| \|p\| (MPa) | 0.04 | 0.1 | 1 | 4.5 | 24 | 30 | 45 | 140 |
|---|---|---|---|---|---|---|---|---|
| R₀ (nm) | 1400 | 560 | 56 | 12.5 | 2.34 | 1.87 | 1.25 | 0.40 |

  - Below 1 MPa, p₀ and gas pressure matter, so the small-nucleus form is only indicative.
- Dynamic versus static criterion (Franc & Michel p. 45): for a step change, the dynamic critical pressure is "not too far" from the static one. Their example nucleus at 1 bar gives about −4,500 Pa (dynamic) against −3,400 Pa (static).
  - The extracted text reads "5 mm". [D] The static Blake value reproduces −3.0 kPa for R₀ = 5 µm, so the radius is 5 µm.

### 2.6 Holland & Apfel 1989: finite-time threshold of a free gas nucleus
- The threshold tends to the Blake threshold as R₀ → 0 and as f → 0, i.e. "static underpressure" (p. 204).
- Laplace start-up delay (eq. 7, p. 205): Δt_σ ≈ [2σ/(P_A − P_B)][2(P_A − P_B)/(3ρ)]^{−1/2}.
  - "For acoustic pressures close to the Blake pressure, Δt_σ becomes large and the bubble does not have enough time to grow".
  - [D] Δt_σ = 176, 5.6 and 0.50 ns for overdrives P_A − P_B = 0.1, 1 and 5 MPa.
- Inertial + viscous delays (eq. 8): Δt_I + Δt_µ ≈ (2/3)R₀(ρ/ΔP)^{1/2} + 4µ/ΔP. Net growth time τ = t₂ − t₁ − (Δt_σ + Δt_I + Δt_µ) (eq. 9).
- R_max follows from eq. 10. The threshold criterion is an adiabatic collapse temperature T′ (eqs. 12–13); T′ = 5000 K is used.
- "Optimum" nucleus at 1 MHz: 0.7 µm for water (Fig. 3, p. 206).

### 2.7 Transient onset: Coulombel & Denner 2026, and the Coulombel thesis
- Single air bubble, Keller–Miksis, κ = 1.4, p_v = 0, no heat or mass transfer (pp. 2–3).
  - Water: ρ = 1000 kg m⁻³, µ = 1.002 mPa s, σ = 72.8 mN m⁻¹, c = 1481 m s⁻¹.
  - Pulse: p∞(t) = p₀ − (p₀ − p_ng) sin²(πt/τ) for t < τ (eq. 3).
  - Inertial time t_i = R₀(ρ/Δp)^{1/2}, with Δp = p_G,0 − p_ng and p_G,0 = p₀ + 2σ/R₀ (eq. 4).
  - Onset: R(t) exceeds the transient unstable equilibrium radius R_Ue(t), which converges to the Blake radius in the quasi-static limit (§3.2).
- Results:
  - For τ/t_i ≳ 10³, p_ng,C is "virtually unaffected by τ and equal to the Blake threshold" (p. 4).
  - The Blake threshold "is the lower bound for cavitation across all considered conditions" (abstract, p. 1).
  - The thesis (Coulombel 2025 pp. 63, 81, Fig. 5.1) finds Blake is the lower bound only for a single pulse. For an Ida-type sudden drop it is an *upper* bound. For τ/t_i ≥ 100, "−p_ng,C depends only on R₀ and is equal to the Blake threshold".
- Minimum onset tension over all R₀ (Fig. 9a, p. 6): −p*_ng,C ∝ τ^{−β} with ½ ≲ β ≲ ⅔ (equivalently τ^{−1/α}, 1.5 ≲ α ≲ 2).
  - This is consistent with acoustic thresholds p_pnp^α ∝ f_a: α ∈ [1.67, 2.1] (Apfel & Holland 1991) and α ∈ [1.16, 1.56] (Bader & Holland 2013) (p. 6).
  - −p*_ng,C/(ρc) collapses water, ethanol and liquid aluminium (Fig. 9b).
  - For water [F, Fig. 9a, ±½ decade]: ≈ 10⁷ Pa at τ = 1 ns, ≈ 10⁵–10⁶ Pa at 1 µs, ≈ 10⁴ Pa at 1 ms.
  - [I] This is the tension for the *optimally sized* air nucleus. It is not an intrinsic-water property, and it assumes such a nucleus is present.
- No experimental validation in either the paper or the thesis. The thesis "validates" against Ida 2009 numerics (p. 40).
- Keller–Miksis validity: changes in density and sound speed "smaller than 6 % for pressures up to 50 MPa" (thesis p. 49).

### 2.8 Bubble growth and relief of tension
- Rayleigh asymptotic growth under a tension step (Brennen ch. 2 eq. 2.33, p. 38): Ṙ → [2(p_V − p*∞)/(3ρ_L)]^{1/2}.
  - Acceleration time t_A from eq. 2.35.
  - [D] Ṙ = 8.2, 25.8, 81.6 and 126 m s⁻¹ at 0.1, 1, 10 and 24 MPa.
  - Mørch eq. 4.7 inverts this to infer tension from measured growth: TS = (3/2)ρ_l(dR/dt)² (p. 10).
- Thermal limitation (Brennen eq. 2.61): t_c1 = (p_V − p*∞)/(ρ_LΣ²).
  - Water at 20 °C has Σ ≈ 1 m s^{−3/2}, so growth is "inertially controlled" (pp. 45–47).
  - [D] Using property values (L = 2.454 MJ kg⁻¹, ρ_V = 0.0173 kg m⁻³, c_p = 4182 J kg⁻¹ K⁻¹, α_L = 1.43×10⁻⁷ m² s⁻¹) gives Σ ≈ 3.9 m s^{−3/2} and t_c1 ≳ 60 s at MPa tensions.
- Nanoscale growth is viscous in MD (Menzl 2016 abstract, "governed by viscous forces").
  - In LJ MD, Rayleigh–Plesset reproduces void growth from R_cr, and the viscous law R = R₀exp[−Pt/(4η)] has the "wrong asymptotics" (Kuksin 2010 p. 174101-6).
- Stan 2016 eq. 7 (inertial growth, sudden step, 100 → 90 % decay; derivation in SI): t₉₀ = 0.353 ρ₀^{1/2} K^{−1/3} |P_neg|^{−1/6} n_c^{−1/3}.
  - Fitted n_c = 10⁻¹⁰–10⁻⁹ mol L⁻¹ (p. 2059); [D] 6×10¹⁶–6×10¹⁷ m⁻³.
  - "large negative pressures can be sustained for ∼1 ns".
  - Their model assumes type-II nuclei that activate at ≈ −30 MPa, with growth limiting relief (Fig. 4a, p. 2059).
  - [D] With K = 2.2 GPa: t₉₀ = 0.96 ns (n = 6×10¹⁶ m⁻³, 140 MPa) and 0.45 ns (6×10¹⁷ m⁻³).
- Nucleation-and-growth (NAG) spall model (Kuksin 2010 p. 174101-7):
  - V_cav(t) = ∫₀ᵗ v_cav(t − τ) J[P(τ)] V dτ;
  - spall occurs when V̇_cav/V₀ = ε̇;
  - neglecting growth over-predicts P_s by ≈ 20 %;
  - dominant voids are born at ≈ 0.8 t_sp.
  - "A several percent increase in stress leads to a several orders of magnitude increase in the nucleation rate. Thus an order of magnitude change in strain rate changes spall strength just by several percent" (p. 174101-8).
- Spall criteria from the plate-impact literature:
  - Spall minimum forms when V̇_p ≥ γε̇ with γ ~ 1 (Bogach & Utkin p. 755, after Utkin 1997).
  - V̇_v > 4ε̇/ρ₀ (Huneault p. 6, after Antoun 2003).
- Kedrinskii's two-phase "pk" model (Kedrinskii 2005 §6.1.3, pp. 233–234):
  - Eq. 6.3: Δp − c₀⁻²p_tt = −ρ₀k₀k_tt.
  - Eq. 6.4: k_tt = 3k^{1/3}(p₀k^{−γ} − p)/(ρ₀R₀²) + k_t²/(6k), with k the relative gas–vapour volume.
  - Accelerated column (§6.1.5, p. 237):
    - e-fold relaxation time of tension t_cav ≈ 14.3(k₀R₀²a_max⁻²)^{1/4};
    - for a linear ramp, ultimate tension p ≈ −ρ₀(a_max²R₀³/3k₀)^{2/5}t*^{−2/5}.
  - Examples:
    - k₀ = 10⁻¹⁰, R₀ = 1 µm, a_max = 5×10⁷ cm s⁻² ("−30 MPa"), t* = 10 µs: the amplitude is 20× lower than one-phase and t_cav < 0.1 µs;
    - k₀ = 10⁻¹¹, R₀ = 0.5 µm, t* = 1 µs: −3 MPa instead of −30 MPa.
  - [D] With k₀ = (4π/3)NR₀³, the ramp law becomes p ≈ −ρ₀(a_max²/(4πN))^{2/5}t*^{−2/5}: R₀ cancels, so only the nucleus number density N matters.
  - The rise time Δt* of the tension front governs the attainable tension (§6.1.4, p. 235, Fig. 6.8).
    - Underwater explosion of a 1.2 g charge: −17 MPa against −100 MPa one-phase for Δt* = 0.1 µs; −3 MPa for 1 µs.
    - Field data match R₀ = 5 µm, k₀ = 10⁻¹¹, Δt* = 5 µs.
  - "a real liquid subject to instantaneous tension of 100 atm preserved the pressure only over 0.2 µs" (§7.2.3, p. 311).

### 2.9 Spall-strength relations (planar shock, free-surface reflection)
- Acoustic data reduction (Bogach & Utkin p. 753; Sosikov eqs. 3–4; Huneault eqs. 1–2):
  - P_s = ½ρ₀c₀ΔW, with ΔW = W₀ − W_m;
  - ε̇ = (dW/dt)/(2c₀) on the unloading part;
  - [D] Bogach uses ρ₀c₀ = 1.50×10⁶ kg m⁻² s⁻¹ (e.g. test 2: 0.75 × 56 = 42.0 MPa).
- CNT-type rate law (Bogach eq. 5, p. 756): P_s ≈ A/√ln(B/ε̇).
  - Water: A = 110 MPa, B = 10¹⁶ s⁻¹ (also Sosikov p. 906). Hexane: A = 85 MPa, B = 10¹³ s⁻¹. Ethanol: A = 41 MPa, B = 10¹¹ s⁻¹.
  - [D] The printed water constants give only 21–22 MPa at 10⁴–10⁵ s⁻¹. The plotted curve (38–44 MPa) needs B ≈ 10⁸ s⁻¹, so the printed B is inconsistent with the figure.
  - Huneault (PDMS) fit: A = 1.24×10⁸ Pa, B = 1.00×10¹⁷ s⁻¹ (eq. 7, Fig. 7) [D: 22.7–23.3 MPa over the data range].
- Kuksin analytic law (p. 174101-8): P_sp = (t_sp/t_m) b/(2√ln(B/ε̇)), with b = 115 MPa and B = 2.1×10¹¹ s⁻¹ for LJ "hexane". MD gives √(16πγ³/3k_BT) = 96 MPa.
- Viscous-relaxation variant (Sosikov eq. 2, after Utkin 2003): P_s = A/√ln(B e^{−αε̇+β/ε̇}/ε̇). It cannot fit the 0.7 °C data either (p. 908).
- Grady 1988 energy-limited spall (assumes ample nucleation sites; p. 373):
  - P_s³ − 2ηρc₀²ε̇P_s − 6ρ²c₀³γε̇ = 0 (eq. 32).
  - Surface-energy limit P_s = (6ρ²c₀³γε̇)^{1/3} (eq. 34); viscous limit P_s = (2ηρc₀²ε̇)^{1/2} (eq. 37).
  - Transition rate ε̇_t = (9/2)ργ²/η³ (eq. 33).
  - Water (Table 4, p. 375; ρ = 1000, c₀ = 1450, γ = 0.07): theory 0.23–1.1 MPa against bullet-piston data of 1–1.7 MPa.
  - [D] Eq. 34 gives 2.4–5.1 MPa at 10⁴–10⁵ s⁻¹, i.e. 8–17× below the plate-impact values. Plate-impact water spall is nucleation-limited, not energy-limited [I].
- Amplitude effect (Bogach pp. 756–757): P_s falls from 46 to 22.5 MPa as P₀ rises from 150 to 1050 MPa.
  - The mean temperature rise is only ≈ 10 K and cannot explain it.
  - Hot spots from collapsing pores (≈ 60 °C above the mean) are proposed. Huneault sees no shock-pressure effect in PDMS up to 0.77 GPa.

### 2.10 Acceleration-driven columns: cavitation numbers
- Pan et al. 2017 eq. 4: Ca = (p_r − p_v)/(ρah). Cavitation is "likely" for Ca < 1.
  - Derived from the incompressible column result p_r − p_b = ρah (eq. 3), assuming p_b < p_v ⇒ cavitation, i.e. zero tensile strength [I].
  - Data:
    - distilled water in an acrylic tube, ID 55 mm, h = 1–200 mm, p_r = 19–87 kPa;
    - 10 cSt silicone oil and ethanol in glass tubes, ID 8.0–27.2 mm (Methods, p. 8473);
    - "Most of the open markers" (cavitation) lie at Ca < 1 (p. 8473).
- Kiyama et al. 2016 (p. 227): K = (P_atm − P_v)/(ρL(a − g)). "K < 1 results in approximately 60 %" detection in gas-saturated 10 cSt silicone oil.
- Sobral et al. 2024 (arXiv p. 11): with Ca evaluated at turnaround, Ca "cannot predict the onset of cavitation for our experiments", because the loading time ≈ 2h/c (compliant tube, c = 430 m s⁻¹).

### 2.11 Kedrinskii: threshold versus pulse duration
- Distilled water, free-surface (capacitance) technique, shock with tensile reflection at a free surface (§6.2.4, p. 265):
  - pre-threshold p_sh = 2.9 MPa (no cavitation);
  - threshold 3.4 MPa;
  - "cavitation" 5.9 MPa.
  - Gas content at threshold φ = U/c ≈ 10⁻⁴–10⁻³.
- Table 6.2 (p. 266): the threshold is the amplitude of the incident shock (positive-phase duration given) at which the free-surface-displacement slope jumps. It is **not a measured tension** [I].

| SW duration (µs) | 2.9 | 3.2 | 4 | 4.5 | 4.8 | 6 |
|---|---|---|---|---|---|---|
| Threshold (MPa) | 6.5 | 5.25 | 3.4 | 3.1 | 2.7 | 1.8 |

- Fitted with an incubation-time ("structure–time") criterion (eq. 6.11): (1/τ)∫_{t−τ}^{t} sign(σ)|σ/σ_c|^α dt′ < 1.
  - σ_c = 2σ_w/r = 0.1 MPa with r = 1.5 µm;
  - best α = 0.4–0.5; α = 0.5 with τ = 19 µs "practically coincide[s]" with the data;
  - load σ(t) = −P_A sin(πt/T)e^{−t/T₁} with T₁ = 2.85 µs (eq. 6.12, pp. 266–267).

### 2.12 Nuclei size spectra
- Holography in water tunnels and the Pacific (Brennen ch. 1 Fig. 1.8, p. 17):
  - N(R_N) ≈ 10⁸–10¹³ m⁻⁴ for R_N = 1–10³ µm;
  - "roughly N ∝ R_N⁻⁴ for R_N > 5 µm, but with larger values at higher air contents" (Billet 1985);
  - "the lack of knowledge of the composition and character of the nuclei … greatly reduces the value of such a statement" (p. 18).
- Tunnel/ocean spectra are power laws n(R) ≈ 1/R^β with β = 2.5–4 (Hsiao & Chahine 2005 p. 59). Their simulations used 10–100 µm with void fraction α ≈ 10⁻⁶ (and 10⁻⁹).
- Khoo 2020 (CSM, 0.5–5 µm equivalent diameter; manuscript pp. 4, 17–18):
  - ∂C/∂d = A dⁿ, with n ≈ −6.2 on average "with high probability" (range −3.4 to −12.9);
  - A ≈ 9.8×10⁸ (range 4.6×10⁷–4.3×10⁹; units not stated);
  - across techniques the index is "about −4" (Fig. 23);
  - other quoted indices: Billet −3, Gavrilov −3.5, Franklin −4 (self-similar), ocean review −7 to −2;
  - concentrations vary ±1 decade over 2 years and drop ≈ 10× within a one-week campaign; the population rises when the water is oversaturated (pp. 10–15).
- Kedrinskii 2005:
  - Eq. 6.1 (p. 227): N_i = N₀(V_i/V*)²/[1 + (V_i/V*)⁴], with R* = 0.85 µm (settled water); the tail is fitted to Hammitt/Strasberg for R ≥ 3 µm.
  - Total N ≈ 1.5×10⁵ cm⁻³ (p. 228), consistent with 10⁵–10⁶ cm⁻³ from diffraction-spot tracks.
  - Light scattering in distilled water: R ≈ 1.5 ± 0.2 µm, "nearly monodisperse" (p. 227).
  - Shock-tube scattering shows these are free gas bubbles: they shrink in 6–7 MPa pulses lasting about 3 µs and regrow in rarefaction (p. 228).
  - Table 6.1 (p. 229):

| Author | R₀ (µm) | N₀ (cm⁻³) | k₀ |
|---|---|---|---|
| Strasberg 1956 | 6 / 22 / 13 | ≤1 / 1 / 1 | 6×10⁻¹⁰ / 2×10⁻¹⁰ / 3×10⁻¹⁰ |
| Gavrilov 1970 (fresh tap water settling) | 50–0.5; 6 | ≤1; ≃1 | 10⁻⁸–10⁻¹² |
| Hammitt et al. 1974 | 3 | ≃100 | — |
| Besov et al. 1984 | 1.5 | 10³–10⁴ | < 10⁻⁶ |
| Kedrinskii 1989 | spectrum (Fig. 6.2b) | 10⁵–10⁶ | range |

  - Tables 6.3–6.4 (p. 274; Malvern light diffraction, resolution limit k = 10⁻⁶):
    - Tap water: k* = 2.8×10⁻⁴ (40–120 µm) fresh; 8×10⁻⁶ after 2 h; 10⁻⁶ after 17 h; < 10⁻⁶ after 21 h.
    - Distilled water: < 10⁻⁶ (1.2–13 µm) fresh, < 10⁻⁶ (1.2–3.4 µm) after 24 h.
    - In settled distilled water, R* = 1.4–2.2 µm carries > 90 % of the detectable volume.
  - Blake-type cut-off (p. 233): at p = −0.1 (normalised), nuclei of 4.3 µm "are a kind of threshold": their growth time to visible size is infinitely long.
- Nucleus distribution at the intrinsic threshold (Mancia 2021 pp. 1028–1029):
  - 88 single-bubble shots at 24 MPa, water deionised to 18 MΩ, filtered to 2 µm, degassed to 4 kPa;
  - inferred R₀ = 2.33–4.99 nm (mean 2.88 nm), log-normal with s = 0.11, m = 1.0;
  - lower bound 2.32 nm from Blake (eqs. 5–6);
  - at 40 kPa gas, mean 3.60 nm (2.64–5.78 nm) and the same 24 MPa threshold.
  - [I] This is the distribution of the nucleus activated per shot, conditional on 50 % probability. It is not the medium's n(R).
- Other nm-nucleus estimates: Maxwell 2013 2.5 nm (p. 458; Rmax jumps from 4.2 nm to 30 µm for a 1 kPa change in p⁻); Vlaisavljevich 1.92 nm (10 °C) to 3.15 nm (90 °C) (Fig. 9D).
- [D] Activation count from a spectrum: if n(R) ∝ R^{−β} and |p_c| ∝ 1/R (small-nucleus Blake), the number activated up to tension |p| is n_act ∝ |p|^{β−1}. This gives exponent 3 for β = 4, and 5.2 for Khoo's mean β = 6.2.

### 2.13 History effects (Mørch 2015)
- Pre-pressurisation strengthens gas nuclei (p. 1):
  - Harvey: 1090 bar for 15–30 min;
  - Knapp: strength rose with pre-pressure up to ≈ 350 bar, preserved for up to 19 days;
  - Strasberg: ≈ 4 bar of strength per bar of pre-pressure.
- Arora et al. (lithotripter, cited p. 4): ≈ 240 bar compression followed by ≈ 70 bar tension did not cavitate smooth 30 µm hydrophilic particles ("nuclei were suppressed by the compressive pulse"). Rough particles nucleated at ≈ 100 bar, with critical radii ≈ 10 nm.
- Drop-tower experiments (pp. 11–12): during 3–4 bar compression pulses (1.1 or 1.7 ms), TS rose from 1–3 bar to 5–8 bar. About 23 bar was reached when tension followed compression. Once tension set in, the strength reverted.
- Nuclei weaken while being stressed and are depleted by repeated activation (pp. 7, 10). Khoo likewise reports history dependence and pre-pressurises (200 kPa, ≥ 10 min) before every measurement (p. 8).
- [I] For shock-then-tension loading, a history-free activation threshold p_c(R) is an approximation. The preceding compression can raise the activation tension of gas nuclei by an order of magnitude for ms. This is the mechanism invoked by Bogach/Sosikov (pore collapse) to explain why shock-spall water behaves "cleaner" than static water.

---

## 3. Experimental data usable as benchmarks

### 3.1 Clean-water threshold versus temperature
**Herbert, Balibar & Caupin 2006**
- Water: ultrapure (18.2 MΩ cm, TOC < 2 ppb), degassed (diaphragm pump, ultrasonic bath, 30 min), transferred under vacuum (p. 041603-7).
- Loading: hemispherical 1 MHz (1025 kHz) transducer, 4–6-cycle bursts; Pcav is unchanged for 1–20 cycles. Focal ellipsoid 3.5 mm³. Static pressure 0.5–9 MPa (pp. 041603-5/6). V = 2.1×10⁻⁴ mm³, τ = 4.5×10⁻⁸ s (Table I).
- Calibration: static-pressure method, plus hydrophones giving −21 ± 2.9 and −24.5 ± 3.4 MPa against −23.6 ± 0.5 MPa at 25 °C (p. 041603-12).
- Results:
  - run 0: −26.4 MPa (0.1 °C) → −16.5 MPa (80 °C);
  - runs 1–8 at 0.1, 20, 40 and 80 °C: −26 → −17 MPa, scatter ±1 MPa (±1.7 at 0.1 °C);
  - [F] runs 1–8 cluster near −24.5 (20 °C) and −21.5 MPa (40 °C), from Fig. 18;
  - ξ as in §2.2;
  - Sigma ultrapure and Glenlivet mineral water give the same results (§VI B).

**Vlaisavljevich et al. 2016 Table II (p. 1069)**
- Water: distilled, degassed to 15 % O₂.
- Loading: 1 MHz, < 2 cycles, single dominant negative phase; 100 pulses per level at 0.5 PRF; T ± 1 °C. Detection by PCD and imaging (12 µm minimum bubble radius). Focal volume −6 dB: 6.5 × 1.3 × 1.5 mm.
- Pressure is the 20 °C calibration value (FOPH ≤ 25 MPa, butanediol above).
- Errors exclude the absolute hydrophone uncertainty (p. 1067).

| T (°C) | 10 | 20 | 40 | 60 | 80 | 90 |
|---|---|---|---|---|---|---|
| p_HIT samples (MPa) | 29.94, 30.14, 29.30 | 28.74, 28.87, 29.06 | 23.79, 25.01, 25.30 | 22.04, 22.03, 21.43 | 16.87, 18.24, 17.17 | 16.43, 14.45, 13.71 |
| p_HIT mean | 29.8 | 28.9 | 24.7 | 21.8 | 17.4 | 14.9 |
| σ mean (MPa) | 0.7 | 0.6 | 1.9 | 2.0 | 2.4 | 3.5 |

**Briggs 1950 (centrifuge Z-tube)**
- Water: Pyrex capillary 0.6–0.8 mm ID; distilled water "boiled vigorously" and "cannot be said to be air-free" (p. 722).
- Results:
  - maximum 277 bar at ≈ 10 °C;
  - −2 bar °C⁻¹ from 25 to 50 °C;
  - < 10 % of the maximum between 5 and 0 °C;
  - accuracy 3 % (pp. 721–722).
- [F] about 270 bar at 20 °C.
- Herbert Table I gives V = 0.38 mm³ and τ = 10 s.
- Wall rupture and bulk rupture "cannot be distinguished" (p. 722).

**Davitt et al. 2010 (J. Chem. Phys. 133:174507)**: FOPH density plus EOS give Pcav = −28.7 ± 1.5 MPa at 23.3 °C (p. 174507-8). The EOS is verified down to −26 MPa.

**Maxwell et al. 2013** (single two-cycle 1.1 MHz pulse, 100 pulses per level)
- Distilled degassed water (≈ 10 % O₂): p_t = 26.9–28.1 MPa, s = 0.8–1.7 MPa.
- Unfiltered tap water, 90 % O₂: 26.0–26.4 MPa, s = 1.4 MPa.
- Lowest pressures at which any cavitation was seen: 17.7 MPa (distilled), 13.5 MPa (tap) (p. 457).
- Gelatin 5 %: 26.5–27.8 MPa. Gelatin 15 % w/v: 26.4–29.4 MPa (p. 457).
- Blood, clot, kidney: 28.2–30.0 MPa (kidney). Adipose: 13.7–16.9 MPa. Butanediol: 34.9–35.6 MPa. Olive oil: > 36 MPa.
- Model nucleus 2.5 nm (p. 458).

**Mancia et al. 2021**: 24 MPa at P = 0.5 (see §2.12).

### 3.2 Spall (planar plate impact, VISAR)
**Bogach & Utkin 2000 Table 1 (p. 753)**
- Set-up: Al striker 0.2–0.4 mm at 200–600 m s⁻¹ → PMMA 2 mm → water layer h_w → 7 µm Al foil → air.
- Water: distilled at 20 °C, except test 3 (fresh tap water). Degassing is not mentioned.
- VISAR ±2 m s⁻¹, ≈ 5 ns. P₀ is the acoustic estimate.

| Test | h_w (mm) | P₀ (MPa) | W₀ (m/s) | ΔW (m/s) | P_s (MPa) | ε̇ (10⁴ s⁻¹) |
|---|---|---|---|---|---|---|
| 1 (foil in water) | 8 | 310 | 206 | — | — | 9 |
| 2 | 8 | 310 | 413 | 56 ± 2 | 42.0 ± 1.5 | 9 |
| 3 (tap) | 8 | 300 | 403 | 55 ± 2 | 41.0 ± 1.5 | 5 |
| 4 | 8 | 40 | 52 | > 50 | > 38 | 2.7 |
| 5 | 8 | 150 | 200 | 62 ± 5 | 46.0 ± 4.0 | 5 |
| 6 | 2 | 406 | 542 | 59 ± 2 | 44.0 ± 1.5 | 14 |
| 7 | 4 | 430 | 574 | 52 ± 2 | 39.0 ± 1.5 | 10 |
| 8 (steel screen, plane-wave generator) | 8 | 1050 | 1403 | 30 ± 2 | 22.5 ± 2.0 | 2 |

- Test 4 is a lower bound: the minimum is cut off by a second shock (p. 754).
- The spall-pulse front is "very steep" (p. 754).
- Stan 2016 reuses tests 2, 6 and 7 (p. 2060, Experimental Methods).

**Sosikov, Utkin & Fortov 2008**: water at 0.7 °C (water type not stated), 8 mm samples, flyer 0.2–0.4 mm.
- P_s from 20 to 50 MPa for ε̇ = 1.8–5.2×10⁴ s⁻¹ (abstract).
- Spall-pulse rise ≈ 30 ns (p. 907). Repeatability ≈ 10 %.
- The state lies in the doubly metastable region (p. 908).
- Their Table 1 (p. 905): Berthelot 16 MPa (40 °C), 18.5 MPa (53 °C); centrifuge 27.7 MPa (10 °C); shock 40 MPa (25 °C); acoustic 21 MPa (30 °C); inclusions 140 MPa (40–47 °C).

**Stan et al. 2016 Table 1** (X-ray-laser-heated drops in vacuum, LCLS; Milli-Q deionised water, not degassed [I: not mentioned])

| Data set | Drop radius (µm) | Surface T (°C) | T at R_spall (°C) | P_spall (MPa) |
|---|---|---|---|---|
| 1 | 27.6 | −6.1 ± 0.7 | 5.0 ± 1.1 | −146 ± 34 |
| 2 | 35.7 | −7.0 ± 0.7 | 9.7 ± 1.2 | −137 ± 41 |
| 3 | 35.7 | −7.0 ± 0.7 | 8.0 ± 1.2 | −152 ± 35 |

- The drops are evaporatively cooled.
- P_spall is inferred from surface velocities with geometric focusing factors C₁ ≈ 1.3–1.4 and C₂ ≈ 1.9–2.6, which "may overestimate the negative pressures" (p. 2058). Decompression ≈ 2 ns.

**Huneault & Higgins 2019** (PDMS, not water; degassed at ≈ 100 Pa): 21 shots, Table III; P_s 19–27 MPa, mean 22.6–22.8 MPa (p. 6).

### 3.3 Pulsed tension in distilled water (Kedrinskii)
- Table 6.2 is given in §2.11. Other numbers (pp. 233–249):
  - tension relaxation ~µs;
  - cluster ~tens of µs;
  - foam ~hundreds of µs;
  - mean density ρ̄ = ρ₀(1 + ε̇t)⁻¹ (eq. 6.9);
  - minimum fracture energy 0.15 ± 0.03 J cm⁻² (p. 248, from earlier extraction, not re-verified).

### 3.4 Shock–drop and shock–column experiments
**Sembian et al. 2016** (Phys. Fluids 28:056102)
- Set-up:
  - 22 mm water column between windows 5 mm apart, made with a superhydrophobic coating and a syringe;
  - incident Ms = 1.75 and 2.4 in air;
  - single-shot shadowgraph;
  - PCB 113B24 sensors in the Plexiglas window, 1 µs response, 5.54 mm diaphragm, "unable to qualitatively measure the negative pressure" (p. 056102-12);
  - **water type, gas content and temperature are not stated** [checked: no occurrence in the text].
- Plexiglas windows nucleated bubbles at the window–water interface (stress waves in the window). Glass windows did not (pp. 056102-9/10).
- Onset:
  - with glass windows, a cavitation cloud appears at the focus of the reflected expansion (FREx) at Ms = 2.4 (Fig. 8e–f);
  - none at Ms = 1.75 (Fig. 11).
- FREx location: 4.2 mm (19.1 % of D) from the downstream interface, for both Mach numbers (Table IV).
- Computed focal minima (no cavitation model; Table IV): −4.24 bar (Ms 1.75) and −23.29 bar (Ms 2.4).
  - Δt is 3.3 and 3.6 µs, but the text (p. 056102-13) and Table IV swap the two Δt values.
- Measured peaks, Table III (exp / comp, bar):

| Wave | Ms = 1.75 | Ms = 2.4 |
|---|---|---|
| Incident | 3.39 / 3.53 | 6.49 / 6.6 |
| Reflected | 6.15 / 6.40 | 13.1 / 12.6 |
| Transmitted, sensor 2 | 6.27 / 6.44 | 19.6 / 19.1 |
| Transmitted, sensor 3 | 2.31 / 3.21 | 7.89 / 11.4 |
| Second reflection | 4.98 / 5.54 | 10.7 / 12.85 |

- Later citations:
  - Rosselló 2023 (p. A19-11) cites this as "a cavitation threshold between 0.42 and 2.33 MPa", i.e. the bracket of the two simulated minima [I].
  - Damianos 2026 (p. 2) cites Sembian as reporting "microbubbles within the liquid bulk during pressure measurements".

**Rosselló et al. 2023** (JFM 968:A19)
- Set-up: deionised water drop, R = 1.42 ± 0.01 mm, free-falling 30 cm. Internal laser-induced shock reflects at the surface; whispering-gallery shells or volumetric clouds form depending on the laser position.
- Threshold: matching the simulated negative-pressure front (OpenFOAM VOF, no phase change) to the cloud shape gives "a consistent cavitation threshold of approximately 4.5 MPa" (p. A19-11).
- "Considering that we did not filter the water sample we assume that the cavitation is most likely heterogeneous" (p. A19-11).
- They note that VOF diffusion "may underestimate the pressures reached".

**Reese, Ohl & Rosselló 2024** (IJMF 175:104822): a 2.84 ± 0.03 mm drop with a laser focused 853 µm below centre. The simulation initiates the cavity at 4.5 MPa, the threshold of Rosselló 2023 (p. 3). It provides no independent threshold.

**Field, Dear & Ögren 1989** (JAP 65:533)
- Liquid: 2-D "drops" cut from 3 mm sheets of **12 % by weight gelatine in water** (p. 533), between glass plates. This is not water.
- Fig. 5: a 10 mm drop hit by a metal slider at 110 m s⁻¹, Imacon framing at 1 µs interframe.
  - Jetting is visible in frame c.
  - "The shock reflects from the drop surfaces to produce a reflected tensile wave, R, in frame (i) which focuses at a point labeled F" in frame (j) "to produce a cavitation darkened region".
  - Geometric optics places F at d/3 from the top. F is "fractionally higher because of the convective motion given to the liquid by the shocks" (p. 534; Fig. 5 caption p. 535).
- No tension values.

**Field et al. 2012** (Wear 290–291:154)
- Re-shows the Fig. 5 sequence: "This cavitation is too far from the solid to cause damage".
- Interface roughening is "also caused by cavitation" (Fig. 6 caption).
- Water drops ≈ 2 mm (Camus) at 70 m s⁻¹ show cavitation at the interface (Fig. 2). A 5 mm silicone drop at ≈ 60 m s⁻¹ shows near-interface cavities (Fig. 3).
- "The cavitation processes are transient and may only last a few microseconds or even less" (p. 158).

**Field, Lesser & Dear 1985** (PRSA 401:225)
- 12 % (by mass) gelatine wedges (p. 234, verified on the page image).
- Cavitation occurs behind the tension wave reflected at the free edge, and where relief waves from two free edges cross (pp. 237, 243–244). Qualitative only.

**Agrež et al. 2026** (Ultrason. Sonochem. 134:108121)
- Set-up:
  - acoustically levitated water drops, ellipsoidal, major axis 1.40–3.16 mm;
  - hit by a PTFE projectile with a stainless-steel face at 80–180 m s⁻¹;
  - 10 Mfps shadowgraph, 16 µm px⁻¹;
  - **water type and temperature are not stated** (c₀ = 1481 m s⁻¹ "at 20 °C" is used in eq. 1).
- Observations:
  - Cavitation nucleates in a caustic near the distal surface 1.2–1.5 µs after impact (abstract).
  - Bubbles and jetting are "observed whenever the impact velocity exceeded approximately 140–150 m/s, irrespective of the droplet shape" (pp. 4, 9–10).
  - Below that, "neither bubble formation nor jetting is observed". No size dependence of the onset speed is reported.
  - Size changes the jet morphology: coherent jets for < 2 mm drops, spray for > 2 mm, with a spray delay of 8 ± 0.5 µs.
- Water-hammer estimates: 118–266 MPa (eq. 1), or 131–331 MPa with Heymann's correction.
- OpenFOAM (2-D axisymmetric, Δx = 2 µm, no phase change), R = 1.3 mm at 165 m s⁻¹: the S2 tension wave reaches "approximately −60 bar" (p. 6).
  - [I] The same simulation shows a compression peak "exceeding 300 bar" at 0.9 µs, far below the water-hammer estimate, so the simulated amplitudes should be treated with caution.
- Threshold range quoted from the literature: −1 to −30 MPa, citing Hong & Son and Herbert 2006 (p. 7).

**Ando, Liu & Ohl 2012** (microchannel; air-saturated water; laser-induced shock reflected at a flat air–water surface): −60 ± 5 MPa (see §1.1). Ethanol gives ≈ −30 MPa, matching CNT with 22 mN m⁻¹ (−33 MPa).

**Oguri & Ando 2018** (Phys. Fluids 30:051904)
- Set-up: 10 wt % gelatin (Type-A) in deionised water, cooled and gas-*supersaturated*. A laser shock (≈ 6 ns pulses) hits a pre-existing gas bubble (R_GB = 37–62 µm, standoff 52–85 µm). Probability is measured over 50 runs.
- Result: inception at P = ½ at −24.4 MPa (abstract), similar to −20.1 ± 3.4 MPa in ultrapure water (Quinto-Su & Ando 2013, cited p. 051904-1; not in the index).
- "viscoelasticity of the 10 wt. % gelatin gel has a limited impact on bubble nucleation".

**Kondo & Ando 2016** (experimental facts quoted only)
- The Field et al. case is a "cylindrical, 12 wt. % gelatin droplet" at 110 m s⁻¹ (p. 033303-2).
- "Micron-sized gas bubbles exist naturally in tap water or sea water" (p. 033303-2, citing refs. 21–22).

### 3.5 Accelerated columns
**Sobral et al. 2024** (arXiv pages)
- Water: distilled, "degassed in situ by lowering the pressure to around 1 kPa for 2–5 minutes … until no bubbles are visible". Dissolved gas and T not measured (p. 3).
- Set-up: polycarbonate tube, 38.1 mm ID; acceleration 4,000–90,000 m s⁻²; peak pressure 1–6 MPa; tube-compliant wave speed c = 430 m s⁻¹ predicted, 436 m s⁻¹ measured (pp. 3, 6, 9).
- Onset 0.4–1 ms after turnaround, mid-column. The wall sensor shows only a small negative excursion: ≈ −0.04 MPa smoothed [F, Fig. 6b].
- "likely heterogeneous nucleation" (p. 12). Ca < 1 fails (p. 11).

**Kiyama et al. 2016** (gas-saturated 10 cSt silicone oil, not water)
- Cavitation probability: 0 % at L = 15–30 mm, then 43.3 % (45 mm), 100 % (60 mm), 30 % (75 mm) and 60 % (90 mm).
- Degassed at 60 mm: 6.7 % (Table 1, p. 229).
- About 80 % of events are near the tube bottom (p. 229).

**Pan et al. 2017**: distilled water (USU/BYU), silicone oil and ethanol (TUAT). No degassing is stated for the water [checked]. Onset follows Ca < 1 (Fig. 3).

---

## 4. Which water do the drop and column experiments use?
| Experiment | Liquid | Treatment stated | Gas | T | Onset tension (how obtained) | Regime [I] |
|---|---|---|---|---|---|---|
| Field 1985, 1989; Field 2012 Fig. 6 | 12 wt % gelatine gel | cast sheet | not stated | room | none | gel; heterogeneous (Maxwell: gelatin intrinsic threshold ≈ water's at MHz) |
| Sembian 2016 | water | none stated (syringe-injected) | not stated; bubbles seen with Plexiglas windows | not stated | none measured; simulated focal −2.3 MPa (Ms 2.4, cavitates), −0.42 MPa (Ms 1.75, no cavitation) | gas/particle nuclei; onset between 0.4 and 2.3 MPa if the simulation is right |
| Rosselló 2023; Reese 2024 | deionised water | not filtered (stated) | not stated (air-exposed free-falling drop) | room | ≈ 4.5 MPa (isobar matching) | heterogeneous (authors) |
| Agrež 2026 | water | none stated | not stated | ≈ 20 °C (assumed in eq. 1) | not measured; simulated −6 MPa at 165 m s⁻¹, above the 140–150 m s⁻¹ onset speed | heterogeneous, few MPa [I] |
| Ando 2012 | water, air-saturated | none (microchannel) | saturated | room | −60 ± 5 MPa (Euler isobar matching) | authors claim homogeneous; small V and < 10 ns |
| Stan 2016 | Milli-Q deionised | — | not stated | −7 to +10 °C at spall | −137 to −152 MPa | "cannot conclude homogeneous" |
| Oguri 2018 | 10 wt % gelatin in deionised water | gas-supersaturated | supersaturated | cooled | −24.4 MPa (Euler matching) | clean-water plateau |
| Bogach 2000 | distilled (one shot fresh tap) | none | not stated | 20 °C | 39–46 MPa (VISAR) | shock-precompressed; tap = distilled |
| Kedrinskii Table 6.2 | distilled | settled (k₀ ≈ 10⁻¹² for distilled, p. 307) | free µm bubbles, 10³–10⁶ cm⁻³ | room | 1.8–6.5 MPa (shock amplitude) | gas nuclei |
| Sobral 2024 | distilled | degassed in situ, 1 kPa | not measured | not stated | ≈ 0.04 MPa (wall sensor) | gas nuclei |
| Pan 2017 | distilled | none stated | not stated | room | p_b < p_v (Ca < 1) | gas nuclei |

Findings [I]
- No shock-drop or impact-drop experiment in the set reports degassing, filtering or a measured gas content. Rosselló states that the water was *not* filtered.
- All threshold numbers for drops and columns are inferred by matching simulations made without phase change (Ando, Rosselló, Oguri, Sembian, Agrež), or from wall sensors that cannot read tension (Sembian).
- The inferred values (0.4–4.5 MPa for drops at µs scale; ≈ 0.04 MPa for ms columns) lie in the gas/particle-nucleus regime, 1–2 orders below the clean-water plateau (20–30 MPa). The one microchannel value (60 MPa) and the spall values (39–46 MPa) lie above the plateau.
- The Field 1989 benchmark is a 12 % gelatine gel. Maxwell 2013 shows 5–15 % gelatin has the same intrinsic MHz threshold as water (26.4–29.4 MPa), but nothing is known about gel nuclei under µs shock loading. Oguri & Ando find −24.4 MPa in 10 % gelatin for shock–bubble interaction.

---

## 5. Open issues in the physics literature (relevant to modelling onset in µs shock/impact loading of lab water)
1. **No measured tension at onset in drop or column experiments.**
   - Every drop/shock-column threshold (0.4–4.5 MPa, 60 MPa) comes from matching non-cavitating simulations to bubble locations.
   - The values depend on numerical diffusion (Rosselló p. A19-11) and focal resolution, and are spread over two orders of magnitude.
   - No experiment combines a µs-resolved tension measurement in the bulk with characterised water.
2. **Water quality is uncharacterised exactly where it decides the regime.**
   - Drop and column studies do not report gas content, filtration, settling time or temperature (§4).
   - Nucleus inventories vary by orders of magnitude with settling, filtering and history: k₀ from 2.8×10⁻⁴ to < 10⁻⁶ within 24 h (Kedrinskii Table 6.3); ±1 decade over years and ×10 in a week (Khoo).
3. **The physical nature of the ≈ 25 MPa clean-water plateau is unresolved, so it cannot be extrapolated to other volumes, times or histories.**
   - Candidate explanations: type-I barrier-lowering impurities (Herbert) versus ≈ 2–5 nm stabilised gas nuclei (Mancia, Maxwell, Vlaisavljevich).
   - The two readings predict different Vτ scaling (logarithmic versus counting) and different behaviour under shock precompression.
   - Spall (39–46 MPa, nearly rate-independent) and ns experiments (60 to ≈ 150 MPa) lie between the plateau and the homogeneous limit (≈ 125 MPa).
   - No single model in the literature covers ms (Sobral), µs (Kedrinskii, drops), sub-µs (spall) and ns (Ando, Stan) with one nucleus description. Stan's growth-limited picture is the only attempt, and it is fitted (n_c = 10⁻¹⁰–10⁻⁹ mol L⁻¹).
4. **History and precompression effects are documented but not quantified for shock loading.**
   - Compression strengthens or suppresses gas nuclei (Mørch: ×4 per bar, Arora suppression after 240 bar; Bogach/Sosikov pore-collapse argument).
   - Strong shocks *weaken* water (Bogach test 8: 22.5 MPa at 1 GPa, unexplained by mean T).
   - There is no relation p_c(R, compression history) usable for water drops.
5. **Duration dependence at µs scale is sparse and model-laden.**
   - Kedrinskii Table 6.2 (6 points, shock amplitude rather than tension) and Coulombel & Denner's τ^{−β} (single optimal bubble, no experiment) are the only quantitative threshold-versus-duration relations for water at µs.
   - CNT forms (A/√ln(B/ε̇)) fit 20 °C spall only with inconsistent constants and fail at 0.7 °C (Sosikov).
   - Low-temperature (0–5 °C) behaviour is anomalous in Briggs and Sosikov but monotonic in Herbert. Relevant for cooled drops (Stan) [I].

---

## 6. 2024–2026 papers in the index, checked

| Year | Paper (index row) | Content | Used here? |
|---|---|---|---|
| 2024 | Bibal et al., compressible solver for two-phase flows with phase change for bubble cavitation (rows 122, 126, 128) | CFD | no (modelling) |
| 2024 | Multicomponent droplet evaporation, VOF (123); VOF Robin BC evaporation (124); evaporation-induced flow, sessile drops (125); low-Mach VOF suspended drops (127) | evaporation | no (off-topic) |
| 2024 | Cazé et al., cavitation in turbopumps (129) | CFD | no |
| 2024 | Reese, Ohl & Rosselló, shock refocusing near convex surfaces (130) | experiment + CFD | yes (§3.4) |
| 2024 | Sobral et al., impulsively accelerated column (131) | experiment | yes (§3.5) |
| 2025 | Six-equation model framework (132); VOF + chemistry droplet combustion (133); detonation relaxation MG EOS (134) | CFD | no |
| 2025 | Ezzatneshan et al., shock on tandem droplets (135) | CFD with cavitation model | no (modelling) |
| 2025 | Zhang et al., shock-induced bubbles inside a spherical droplet (136) | CFD | no (modelling) |
| 2025 | Vozhakov et al., review of high-speed drop-impact modelling (137) | review | no (modelling) |
| 2025 | Gatica et al., ML classification of acoustic cavitation (138) | single-bubble criteria | noted only: the criteria disagree; Blake R_crit is common |
| 2025 | Lin et al., MD of ultrasound-induced cavitation (139) | MD, nm box, wall-pull | noted: no threshold reported; box Vτ ≈ 10⁻³³ m³s [D], 15 decades from µs/mm scales |
| 2025 | Shen et al., cavitation threshold from bubble-cluster dynamics (140) | KM + mean field, gassy µm nuclei | noted: thresholds 0.03–2 MPa vs frequency, not applicable |
| 2026 | Three-phase relaxation (141); finite-rate relaxation (142, 147) | CFD | no |
| 2026 | Damianos et al., gas nuclei in shock–droplet interaction (143, 148) | CFD vs Sembian | only its reading of Sembian (§3.4) |
| 2026 | Coulombel & Denner, cavitation onset in transient pressure fields (144) | single-bubble theory | yes (§2.7) |
| 2026 | Liu et al., cavitation model with 2nd-order inertia + NCG (145) | CFD | no |
| 2026 | Viqueira-Moreira et al., hypervelocity impingement shock structures (146) | schlieren + CFD; 3 mentions of cavitation, none on onset | no |
| 2026 | Hao et al., analytical-numerical drop impact (149); Zhao et al., shock on drops with a solid rod (150); Hao et al., drop morphology and blade erosion (151); Liu et al., high-speed impact with compressibility and cavitation (152) | CFD | no |
| 2026 | Agrež et al., direct observation inside impacting drops (153) | experiment | yes (§3.4) |
| 2026 | Pardo-Vigil et al., nuclei activation two-equation model (154) | model; power-law spectrum N(R) = a/R^b, Blake activation | no (modelling); spectrum form consistent with §2.12 |

Not in the index (cited only through other papers): Wurster 1995; Davitt, Arvengas & Caupin 2010 *EPL* (the De Andrade fit source [21]); Caupin et al. 2012 *J. Phys.: Condens. Matter*; Quinto-Su & Ando 2013; Zheng et al. 1991; Galloway 1954; Greenspan & Tschiegg 1967; Atchley 1988; Ida 2009; Apfel & Holland 1991; Bader & Holland 2013; Wilson et al.; Carlson & Henry.

---

## 7. BibTeX

DOIs and pages were taken from the PDFs unless a `note` says otherwise. Entries marked "Crossref-checked" were verified in an earlier session (work/literature_notes.md); "unverified" means from memory.

```bibtex
@article{Briggs1950, author={Briggs, Lyman J.}, title={Limiting Negative Pressure of Water}, journal={J. Appl. Phys.}, volume={21}, number={7}, pages={721--722}, year={1950}, doi={10.1063/1.1699741}}
@article{Field1985, author={Field, J. E. and Lesser, M. B. and Dear, J. P.}, title={Studies of two-dimensional liquid-wedge impact and their relevance to liquid-drop impact problems}, journal={Proc. R. Soc. Lond. A}, volume={401}, number={1821}, pages={225--249}, year={1985}, doi={10.1098/rspa.1985.0096}}
@article{Grady1988, author={Grady, D. E.}, title={The spall strength of condensed matter}, journal={J. Mech. Phys. Solids}, volume={36}, number={3}, pages={353--384}, year={1988}, doi={10.1016/0022-5096(88)90015-4}, note={DOI Crossref-checked earlier}}
@article{Field1989, author={Field, J. E. and Dear, J. P. and {\"O}gren, J. E.}, title={The effects of target compliance on liquid drop impact}, journal={J. Appl. Phys.}, volume={65}, number={2}, pages={533--540}, year={1989}, doi={10.1063/1.343136}}
@article{Holland1989, author={Holland, Christy K. and Apfel, Robert E.}, title={An improved theory for the prediction of microcavitation thresholds}, journal={IEEE Trans. Ultrason. Ferroelectr. Freq. Control}, volume={36}, number={2}, pages={204--208}, year={1989}, doi={10.1109/58.19152}, note={DOI Crossref-checked earlier}}
@article{Bogach2000, author={Bogach, A. A. and Utkin, A. V.}, title={Strength of water under pulsed loading}, journal={J. Appl. Mech. Tech. Phys.}, volume={41}, number={4}, pages={752--758}, year={2000}, doi={10.1007/BF02466877}, note={DOI Crossref-checked earlier}}
@book{Franc2004, author={Franc, Jean-Pierre and Michel, Jean-Marie}, title={Fundamentals of Cavitation}, series={Fluid Mechanics and Its Applications}, volume={76}, publisher={Kluwer Academic Publishers}, address={Dordrecht}, year={2004}, doi={10.1007/1-4020-2233-6}, note={DOI unverified}}
@article{Hsiao2005, author={Hsiao, Chao-Tsung and Chahine, Georges L.}, title={Scaling of Tip Vortex Cavitation Inception Noise With a Bubble Dynamics Model Accounting for Nuclei Size Distribution}, journal={J. Fluids Eng.}, volume={127}, number={1}, pages={55--65}, year={2005}, doi={10.1115/1.1852476}}
@book{Kedrinskii2005, author={Kedrinskii, Valery K.}, title={Hydrodynamics of Explosion: Experiments and Models}, publisher={Springer}, address={Berlin}, year={2005}, doi={10.1007/b138067}, note={DOI unverified; cite by book page}}
@article{Caupin2006, author={Caupin, Fr{\'e}d{\'e}ric and Herbert, Eric}, title={Cavitation in water: a review}, journal={C. R. Physique}, volume={7}, number={9--10}, pages={1000--1017}, year={2006}, doi={10.1016/j.crhy.2006.10.015}}
@article{Herbert2006, author={Herbert, Eric and Balibar, S{\'e}bastien and Caupin, Fr{\'e}d{\'e}ric}, title={Cavitation pressure in water}, journal={Phys. Rev. E}, volume={74}, pages={041603}, year={2006}, doi={10.1103/PhysRevE.74.041603}}
@article{Sosikov2008, author={Sosikov, V. A. and Utkin, A. V. and Fortov, V. E.}, title={Cavitation in water under tension near the freezing point}, journal={J. Exp. Theor. Phys.}, volume={106}, number={5}, pages={905--909}, year={2008}, doi={10.1134/S1063776108050087}}
@article{Davitt2010, author={Davitt, Kristina and Rolley, Etienne and Caupin, Fr{\'e}d{\'e}ric and Arvengas, Arnaud and Balibar, S{\'e}bastien}, title={Equation of state of water under negative pressure}, journal={J. Chem. Phys.}, volume={133}, pages={174507}, year={2010}, doi={10.1063/1.3495971}}
@article{Kuksin2010, author={Kuksin, A. Yu. and Norman, G. E. and Pisarev, V. V. and Stegailov, V. V. and Yanilkin, A. V.}, title={Theory and molecular dynamics modeling of spall fracture in liquids}, journal={Phys. Rev. B}, volume={82}, pages={174101}, year={2010}, doi={10.1103/PhysRevB.82.174101}}
@article{Ando2012, author={Ando, Keita and Liu, Ai-Qun and Ohl, Claus-Dieter}, title={Homogeneous Nucleation in Water in Microfluidic Channels}, journal={Phys. Rev. Lett.}, volume={109}, pages={044501}, year={2012}, doi={10.1103/PhysRevLett.109.044501}}
@article{Field2012, author={Field, J. E. and Camus, J.-J. and Tinguely, M. and Obreschkow, D. and Farhat, M.}, title={Cavitation in impacted drops and jets and the effect on erosion damage thresholds}, journal={Wear}, volume={290--291}, pages={154--160}, year={2012}, doi={10.1016/j.wear.2012.03.006}}
@article{Azouzi2013, author={Azouzi, Mouna El Mekki and Ramboz, Claire and Lenain, Jean-Fran{\c{c}}ois and Caupin, Fr{\'e}d{\'e}ric}, title={A coherent picture of water at extreme negative pressure}, journal={Nature Phys.}, volume={9}, pages={38--41}, year={2013}, doi={10.1038/nphys2475}}
@article{Maxwell2013, author={Maxwell, Adam D. and Cain, Charles A. and Hall, Timothy L. and Fowlkes, J. Brian and Xu, Zhen}, title={Probability of Cavitation for Single Ultrasound Pulses Applied to Tissues and Tissue-Mimicking Materials}, journal={Ultrasound Med. Biol.}, volume={39}, number={3}, pages={449--465}, year={2013}, doi={10.1016/j.ultrasmedbio.2012.09.004}}
@incollection{Brennen2013ch1, author={Brennen, Christopher E.}, title={Phase Change, Nucleation, and Cavitation}, booktitle={Cavitation and Bubble Dynamics}, publisher={Cambridge University Press}, year={2013}, chapter={1}, pages={1--29}, doi={10.1017/CBO9781107338760.002}, note={end page unverified}}
@incollection{Brennen2013ch2, author={Brennen, Christopher E.}, title={Spherical Bubble Dynamics}, booktitle={Cavitation and Bubble Dynamics}, publisher={Cambridge University Press}, year={2013}, chapter={2}, pages={30--59}, doi={10.1017/CBO9781107338760.003}, note={end page unverified}}
@article{Morch2015, author={M{\o}rch, K. A.}, title={Cavitation inception from bubble nuclei}, journal={Interface Focus}, volume={5}, pages={20150006}, year={2015}, doi={10.1098/rsfs.2015.0006}}
@article{Sembian2016, author={Sembian, S. and Liverts, M. and Tillmark, N. and Apazidis, N.}, title={Plane shock wave interaction with a cylindrical water column}, journal={Phys. Fluids}, volume={28}, pages={056102}, year={2016}, doi={10.1063/1.4948274}}
@article{Kondo2016, author={Kondo, Tomoki and Ando, Keita}, title={One-way-coupling simulation of cavitation accompanied by high-speed droplet impact}, journal={Phys. Fluids}, volume={28}, pages={033303}, year={2016}, doi={10.1063/1.4942894}}
@article{Menzl2016, author={Menzl, Georg and Gonzalez, Miguel A. and Geiger, Philipp and Caupin, Fr{\'e}d{\'e}ric and Abascal, Jos{\'e} L. F. and Valeriani, Chantal and Dellago, Christoph}, title={Molecular mechanism for cavitation in water under tension}, journal={Proc. Natl. Acad. Sci. U.S.A.}, volume={113}, number={48}, pages={13582--13587}, year={2016}, doi={10.1073/pnas.1608421113}}
@article{Vlaisavljevich2016, author={Vlaisavljevich, Eli and Xu, Zhen and Maxwell, Adam D. and Mancia, Lauren and Zhang, Xi and Lin, Kuang-Wei and Duryea, Alexander P. and Sukovich, Jonathan R. and Hall, Timothy L. and Johnsen, Eric and Cain, Charles A.}, title={Effects of Temperature on the Histotripsy Intrinsic Threshold for Cavitation}, journal={IEEE Trans. Ultrason. Ferroelectr. Freq. Control}, volume={63}, number={8}, pages={1064--1077}, year={2016}, doi={10.1109/TUFFC.2016.2565612}}
@article{Stan2016, author={Stan, Claudiu A. and Willmott, Philip R. and Stone, Howard A. and Koglin, Jason E. and Liang, Mengning and Aquila, Andrew L. and Robinson, Joseph S. and Gumerlock, Karl L. and Blaj, Gabriel and Sierra, Raymond G. and Boutet, S{\'e}bastien and Guillet, Serge A. H. and Curtis, Robin H. and Vetter, Sharon L. and Loos, Henrik and Turner, James L. and Decker, Franz-Josef}, title={Negative Pressures and Spallation in Water Drops Subjected to Nanosecond Shock Waves}, journal={J. Phys. Chem. Lett.}, volume={7}, number={11}, pages={2055--2062}, year={2016}, doi={10.1021/acs.jpclett.6b00687}}
@article{Cai2016, author={Cai, Yang and Huang, Junyu and Wu, Heng-An and Goddard, III, William A. and Luo, Sheng-Nian}, title={Tensile Strength of Liquids: Equivalence of Temporal and Spatial Scales in Cavitation}, journal={J. Phys. Chem. Lett.}, volume={7}, pages={806--810}, year={2016}, doi={10.1021/acs.jpclett.5b02798}, note={volume and pages unverified (read from the Just-Accepted manuscript)}}
@article{Kiyama2016, author={Kiyama, Akihito and Tagawa, Yoshiyuki and Ando, Keita and Kameda, Masaharu}, title={Effects of a water hammer and cavitation on jet formation in a test tube}, journal={J. Fluid Mech.}, volume={787}, pages={224--236}, year={2016}, doi={10.1017/jfm.2015.690}}
@article{Pan2017, author={Pan, Zhao and Kiyama, Akihito and Tagawa, Yoshiyuki and Daily, David J. and Thomson, Scott L. and Hurd, Randy and Truscott, Tadd T.}, title={Cavitation onset caused by acceleration}, journal={Proc. Natl. Acad. Sci. U.S.A.}, volume={114}, number={32}, pages={8470--8474}, year={2017}, doi={10.1073/pnas.1702502114}}
@article{Oguri2018, author={Oguri, Ryota and Ando, Keita}, title={Cavitation bubble nucleation induced by shock-bubble interaction in a gelatin gel}, journal={Phys. Fluids}, volume={30}, pages={051904}, year={2018}, doi={10.1063/1.5026713}}
@article{Huneault2019, author={Huneault, Justin and Higgins, Andrew J.}, title={Shock wave induced cavitation of silicone oils}, journal={J. Appl. Phys.}, volume={125}, pages={245903}, year={2019}, doi={10.1063/1.5093028}, note={DOI Crossref-checked earlier; read as arXiv:1906.00310}}
@article{Khoo2020, author={Khoo, M. T. and Venning, J. A. and Pearce, B. W. and Takahashi, K. and Mori, T. and Brandner, P. A.}, title={Natural nuclei population dynamics in cavitation tunnels}, journal={Exp. Fluids}, volume={61}, pages={34}, year={2020}, doi={10.1007/s00348-019-2843-x}}
@article{DeAndrade2021, author={de Andrade, Matheus O. and Haqshenas, Seyyed Reza and Pahk, Ki Joo and Saffari, Nader}, title={Modeling the Physics of Bubble Nucleation in Histotripsy}, journal={IEEE Trans. Ultrason. Ferroelectr. Freq. Control}, volume={68}, number={9}, pages={2871--2883}, year={2021}, doi={10.1109/TUFFC.2021.3097118}}
@article{Magaletti2021, author={Magaletti, Francesco and Gallo, Mirko and Casciola, Carlo Massimo}, title={Water cavitation from ambient to high temperatures}, journal={Sci. Rep.}, volume={11}, pages={20801}, year={2021}, doi={10.1038/s41598-021-99863-z}}
@article{Mancia2021, author={Mancia, Lauren and Rodriguez, Mauro and Sukovich, Jonathan R. and Haskel, Scott and Xu, Zhen and Johnsen, Eric}, title={Acoustic Measurements of Nucleus Size Distribution at the Cavitation Threshold}, journal={Ultrasound Med. Biol.}, volume={47}, number={4}, pages={1024--1031}, year={2021}, doi={10.1016/j.ultrasmedbio.2020.12.007}}
@article{PLamas2023, author={Lamas, Cintia P. and Vega, Carlos and Noya, Eva G. and Sanz, Eduardo}, title={The water cavitation line as predicted by the {TIP4P/2005} model}, journal={J. Chem. Phys.}, volume={158}, pages={124504}, year={2023}, doi={10.1063/5.0139470}}
@article{Rossello2023, author={Rossell{\'o}, Juan Manuel and Reese, Hendrik and Raman, K. Ashoke and Ohl, Claus-Dieter}, title={Bubble nucleation and jetting inside a millimetric droplet}, journal={J. Fluid Mech.}, volume={968}, pages={A19}, year={2023}, doi={10.1017/jfm.2023.542}}
@article{Reese2024, author={Reese, Hendrik and Ohl, Claus-Dieter and Rossell{\'o}, Juan Manuel}, title={Cavitation and jetting from shock wave refocusing near convex liquid surfaces}, journal={Int. J. Multiphase Flow}, volume={175}, pages={104822}, year={2024}, doi={10.1016/j.ijmultiphaseflow.2024.104822}}
@article{Sobral2024, author={Sobral, T. and Kokkalis, J. and Romann, K. and Nedi{\'c}, J. and Higgins, A. J.}, title={Cavitation onset in an impulsively accelerated liquid column}, journal={Phys. Fluids}, volume={36}, pages={127147}, year={2024}, doi={10.1063/5.0243186}, note={DOI Crossref-checked earlier; read as arXiv:2412.10332v1}}
@mastersthesis{Coulombel2025, author={Coulombel, Pierre}, title={Simulating Cavitation Bubble Dynamics: Acoustic Interactions and Characterization of the Onset of Cavitation}, school={Polytechnique Montr{\'e}al}, year={2025}, url={https://publications.polymtl.ca/66992/}}
@article{Lin2025, author={Lin, W. and Duan, X. and He, S. and Wang, J. and Wang, S.}, title={Molecular dynamics simulation study of ultrasound induced cavitation}, journal={Ultrason. Sonochem.}, volume={120}, pages={107445}, year={2025}, doi={10.1016/j.ultsonch.2025.107445}, note={initials from earlier notes}}
@article{Shen2025, author={Shen, X. and Wu, P. and Lin, W.}, title={Numerical simulation of cavitation threshold in water and viscoelastic medium based on bubble cluster dynamics}, journal={Ultrason. Sonochem.}, volume={119}, pages={107414}, year={2025}, doi={10.1016/j.ultsonch.2025.107414}, note={initials from earlier notes}}
@article{Gatica2025, author={Gatica, Trinidad and van 't Wout, Elwin and Haqshenas, Reza}, title={Classifying acoustic cavitation with machine learning trained on multiple physical models}, journal={Phys. Fluids}, volume={37}, pages={037116}, year={2025}, doi={10.1063/5.0255579}}
@article{Coulombel2026, author={Coulombel, Pierre and Denner, Fabian}, title={Cavitation onset in transient pressure fields}, journal={Int. J. Multiphase Flow}, volume={194}, pages={105489}, year={2026}, doi={10.1016/j.ijmultiphaseflow.2025.105489}}
@article{Damianos2026, author={Damianos, Sotirios and Papoutsakis, Andreas and Karathanassis, Ioannis K. and Gavaises, Manolis}, title={Effect of gas nuclei on the primary stage of shock--droplet interaction}, journal={Int. J. Multiphase Flow}, volume={194}, pages={105478}, year={2026}, doi={10.1016/j.ijmultiphaseflow.2025.105478}}
@article{Agrez2026, author={Agre{\v{z}}, Vid and Gonzalez-Avila, Silvestre Roberto and Horvat, Darja and Xie, Run-Ze and Zeng, Qingyun and Petkov{\v{s}}ek, Rok and Ohl, Claus-Dieter}, title={Direct observation of shockwaves, cavitation, and jetting inside liquid droplets during high-speed impact}, journal={Ultrason. Sonochem.}, volume={134}, pages={108121}, year={2026}, doi={10.1016/j.ultsonch.2026.108121}}
@article{PardoVigil2026, author={Pardo-Vigil and others}, title={Nuclei activation and bubble population dynamics in cavitation: A comprehensive two-equation model}, journal={Int. J. Multiphase Flow}, volume={202}, pages={105807}, year={2026}, doi={10.1016/j.ijmultiphaseflow.2026.105807}, note={full author list not extracted}}
```
