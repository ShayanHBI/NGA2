# Cavitation onset: detailed literature review (paper companion)

Purpose: everything a new session needs to know about the literature behind `paper.tex` without re-reading the PDFs.
Compiled 2026-11-28 from two page-checked passes over the user's Zotero library (collection "Cavitation Onset" + all 2024-2026 drop/cavitation items).
Conventions: every number carries source + page/eq/table; [D] = derived/reproduced by us, [I] = our inference. BibTeX keys = keys in `refs.bib` (same folder).
PDF index: `lit/pdf_index.tsv`; extracted texts: `lit/text/`.

Contents
- Part 1 — cavitation physics, experiments, relations/correlations, benchmark data, water types, open issues
- Part 2 — modelling and CFD: onset-treatment families F1-F10, table of drop/column/impact CFD studies, verification test cases, the gap

Key take-aways for the paper (short)
1. Three nuclei classes: homogeneous (~ -120 to -130 MPa at 20 C), intrinsic clean-water plateau (-20 to -33 MPa, steep probability curve xi~44), free gas/crevice nuclei (~ -0.1 to -1 MPa; Blake).
2. De Andrade 2021 Psi(T) was FITTED to Vlaisavljevich 2016, Davitt 2010 (EPL) and Briggs 1950: those are not independent tests of Model 1; Herbert 2006 is quasi-independent.
3. Spall (Bogach & Utkin 2000): 39-46 MPa at 20 C, rate-insensitive, tap = distilled; growth-limited relief lowers strength ~20 % vs nucleation alone (Kuksin 2010).
4. Kedrinskii 2005 Table 6.2: distilled water, threshold 6.5 -> 1.8 MPa for 2.9 -> 6 us pulses (duration dependence = gas-nuclei/growth regime).
5. No drop/column experiment reports water treatment or gas content; every quoted threshold (-2.3 MPa Sembian, -4.5 MPa Rossello, -24.4 MPa Oguri gel) is a simulated pressure, not a measurement.
6. CFD: no drop/column study tests mesh convergence of the negative-pressure minimum; thresholds are p_sat, ad hoc constants, or pre-seeded gas with calibrated rates; Saurel/Pelanti-family solvers need initial vapour to cavitate at all.
7. Only Pardo-Vigil 2026 transports and activates nuclei (incompressible RANS).

---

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

---

# Literature notes, part 2: modelling and computational studies of cavitation

Scope: (a) how compressible multiphase solvers decide when and where cavitation starts; (b) CFD of drops, liquid columns and drop impact that include cavitation. Physics and experiments are covered in a separate notes file.

## Conventions

- **Sources.** PDFs are listed in `paper/lit/pdf_index.tsv`. Extracted texts are in `paper/lit/text/r<row>_<Author><year>.txt`, where `<row>` is the row number in `pdf_index.tsv`.
- **Duplicates removed.** Rows 54, 71, 82, 99, 112, 116, 118, 126, 128, 147 and 148 were exact or near copies of other rows. HAL/preprint copies kept: rows 43, 63, 69 and 79.
- **Page numbers** are journal pages. Article-number journals (PoF, JFM A-papers, IJMF, PRF) use the article sub-page, e.g. 013312-6 or A19-11.
- **Markers.**
  - [inferred] marks my arithmetic or interpretation.
  - "not found" means a grep of the full text found nothing.
  - "(via X)" means the paper is not in the index and is described as X cites it.
- **Verification.** Three extraction passes (relaxation frameworks; drop/column CFD 2002–2024; drop/column CFD 2023–2026) were run on the texts. The following quotes were re-grepped against the text by the main session:
  - Pelanti 2026 "numerically necessary";
  - Saurel 2008 metastable switch;
  - Pelanti 2022 "does not allow the description of metastable states";
  - BP&S 2023 μ-range sentence;
  - Xiang 2017 "negative peak pressure";
  - Damianos "convergence point";
  - Zhao −2.3 MPa;
  - Ezzatneshan "clamps";
  - Wu 2018 eq. 2.17;
  - Singhal eqs. 17–25;
  - Cazé §3.3.2;
  - Brandao eq. 2.9 and Table 2;
  - Coulombel & Denner §3–4;
  - Shen Table 1 and criteria;
  - Stan Table 1;
  - Pelanti 2019 and 2026 UNDEX p_min;
  - all DOIs.
- **Requested but not in the index** (not read; mentioned only "via" citing papers):
  - Zein, Hantke & Warnecke 2010 (via Pelanti & Shyue 2014);
  - Schnerr & Sauer 2001 and Zwart et al. 2004 (via Liu J. 2026, Pardo-Vigil 2026, Forehand 2023);
  - a Pelanti & Shyue JFM six-equation paper (only the JCP 2014 paper is present);
  - the "Benchmarks" collection;
  - "Effects of raindrop aerobreakup history on high-speed impact damage predictions" (2026);
  - the Sembian 2016 simulation part is covered here (row 50).

---

## 1. Families of onset treatment

**Summary table**

| # | Family | What starts vapour/void growth | Parameter that controls onset | Can liquid sustain tension? |
|---|---|---|---|---|
| F1 | Single-phase or immiscible, no phase change; a posteriori threshold | nothing (post-processing) | chosen p_th applied to p_min | yes, unbounded |
| F2 | Equilibrium (barotropic, HEM, or pTg everywhere) | p < p_sat(T) | none (p_sat) | no |
| F3 | Instantaneous relaxation gated by metastability and an interface band | T_l > T_sat(p) and ε ≤ α ≤ 1−ε | ε band, seed α_v | only in cells outside the band (pure liquid), never below 0 in tests |
| F4 | Phase change triggered by a fixed cavitation pressure | p < p_threshold | p_threshold | yes, down to p_threshold |
| F5 | Finite-rate relaxation (metastable up to spinodal) | Gibbs or T disequilibrium × rate ν | ν (or τ_g), plus seed | yes, transiently |
| F6 | Pre-seeded free gas with (finite) pressure relaxation | expansion of uniform α_g | α_g, μ | partially (finite μ) |
| F7 | Transport-equation mass transfer (Singhal / SS / ZGB / Saito) | p < p_v (+ turbulence offset) | n0, R0 (or C_e, C_c), α_nuc | no (or ~0) |
| F8 | Transported nuclei population with Blake activation | p∞ < p_c(R0) for nuclei in a spectrum | spectrum a, b; history n0 | yes, if nuclei are deplete |
| F9 | Euler–Lagrange or one-way bubble ODEs | prescribed nuclei follow RP/KM/Gilmore | R0, n, kernel h | carrier can, bubbles relieve it |
| F10 | Single-bubble or MD onset criteria (input to F4/F8/F9) | Blake p_c, dynamic R_Ue, R_max ≥ 2R0, NAG | R0, pulse duration τ, J(p) | — |

### F1. No phase change; cavitation judged a posteriori from p_min

**Model and its stated basis**
- Stiffened-gas (SG) or Tait liquid; diffuse-interface, VOF or front tracking.
- Negative pressure is allowed because "the stiffened gas EOS is used and the phase transition is not considered" (Xiang & Wang 2017, p.830).
- Sembian 2016: "cavitation dynamics is not modelled" (p.056102-6).
- Kondo & Ando 2016: the liquid "can support negative pressure… owing to cohesion (represented by P∞)… unless cavitation occurs" (p.033303-6).

**How onset is set**
- Compare p_min with a chosen threshold:
  - Xiang 2017: p_sat = 2339 Pa (p.837).
  - Xu 2023: −2.3 MPa "reported by Sembian" (p.A12-17).
  - Biasiori-Poulanges & El-Rabii 2021: −134 MPa (Fisher CNT) or −2.3 MPa (Sembian), giving onset Ms = 5.0 or 1.7 (Table I, p.097104-8). The threshold "has to be chosen, somewhat arbitrarily" (p.-6).
  - Liu Y. 2026: p < p_sat proxy, 3 kPa iso-surface (p.107429-12).
- Alternatively, match a simulated isobar to an observed cloud:
  - Rosselló 2023: the −4.5 MPa isobar of the cumulative minimum pressure (p.A19-11).
  - Kondo & Ando 2016: "roughly within the contour line of −20 MPa" (p.033303-7/8).
  - Oguri & Ando 2018: sigmoid fit of measured inception probability against simulated |p_min|, p_th = −24.4 MPa, σ = 6.2 MPa (eq. 3, p.051904-5).

**Assumption.** The flow up to onset is unaffected by nuclei. BP-ER state the results are valid only "up to the instant at which the first inception of cavitation is observed" (p.097104-7).

**Reported artefact.** Viqueira-Moreira 2026: the five-equation model "artificially sustains tensile stresses inside the jets at stages where water should have already atomized" (p.4–5).

### F2. Equilibrium phase change at p_sat (no metastability)

**Barotropic / HEM**
- Kyriazis 2018:
  - Linear barotropic EOS, eq. (11): c_l = 1482.35 m/s for p ≥ p_sat and c_m = 1 m/s below; p_sat = 2340 Pa (App. A, p.61).
  - "the bulk liquid tension cannot be captured with the present methodology" (p.54).
- Zhang 2025: piecewise barotropic EOS, eq. (3): "p_s … below which water undergoes cavitation", p_s = 2340 Pa, p_cut = 1341.85 Pa (p.083378-3).
- Kashyap & Jaiman 2021 (FE, isothermal): barotropic EoS for the density of the mixture (p.2–3); background only.
- Coutier-Delgosha 2003 (venturi, RANS): barotropic law (p.1–2); background only.

**Instantaneous pTg relaxation everywhere**
- Chiapolino, Boivin & Saurel 2017a (Comput. Fluids):
  - "ν is considered very large, so that relaxation to thermodynamic equilibrium is immediate" (p.35).
  - Equilibrium reached "typically in 1 to 3 time steps" (p.36).
  - Pure-phase bound Y_min = ε ≈ 1e-8 (eq. 4.1).
- Chiapolino 2017b (IJNMF), eq. (18), p.589: pure liquid stays pure only if T < T_sat ("subcooled liquid"). Superheated liquid is not retained [inferred].
- Le Métayer, Massoni & Saurel 2013: λ, μ, κ, ν → ∞ (pp.106–111). Interfacial area "cannot be obtained easily and accurately… A realistic method is to consider instantaneous exchanges" (p.103).
- Cazé, Petitpas, Daniel, Queguineur & Le Martelot 2024 (turbopumps):
  - Kapila model with μ, θ, ν → ∞ (p.8).
  - §3.3.2 "Heat and mass transfer triggering without threshold conditions" (p.9): ρ0 and e0 are assigned to each pure phase. If T_l < T_sat(p_l) the cell stays as subcooled liquid; if T_v > T_sat it stays superheated vapour; otherwise full equilibrium.
  - Volume-fraction thresholds "being not based on physical neither mathematical considerations may result in a radically different steam production" (p.9).
  - Liquid crossing the saturation curve is therefore relaxed immediately [inferred]. In the pocket "the pressure is limited by the saturation" (p.~16, line 979).

**What controls onset.** Nothing but p_sat(T). Onset is earliest and the cloud largest. BP&S 2023 say Kyriazis' equilibrium model "significantly overestimates the size of the bubble cloud" (p.013312-2).

### F3. Instantaneous relaxation gated by metastability and an interface band (Saurel–Pelanti family)

**Saurel, Petitpas & Abgrall 2008 (JFM 607)**
- Model: 5-equation Kapila model, Q = H(T2−T1), Ẏ1 = ν(g2−g1) (p.330).
- Choice of rates: determining H and ν "is a difficult issue… To circumvent these difficulties, we use… infinite relaxation parameters, but at selected spatial locations only" (pp.330–331).
- Switch (§5.5, p.331): H, ν = +∞ if ε ≤ α1 ≤ 1−ε, else 0, "in order to retain metastable states".
- §6.2 (p.333):
  - pure fluid is detected with ε1 = 1e-8 and the interface with ε2 = 1e-6;
  - ε2 "has to be chosen in order that evaporation occurs only in the interfacial zone and not during expansion waves that produce metastable states";
  - "Mass transfer is allowed if one of the fluids in the mixture cell is metastable (T_k > T_sat(P))".
- Expansion tube (§7.5, p.341): "the only evaporation criterion used to activate the phase transition process corresponds to the metastability criterion".

**Pelanti & Shyue 2014 (JCP 259)**
- Model: 6-equation mixture-energy-consistent model, Q = θ(T2−T1), ṁ = ν(g2−g1) (eq. 9). μ → ∞; θ, ν ∈ {0, ∞}.
- Eq. (10a–b), p.335:
  - θ = ∞ if ε_I ≤ α1 ≤ 1−ε_I;
  - ν = ∞ if additionally T_liq > T_sat;
  - "e.g. ε_I = 10⁻⁴".
- In rarefaction fronts "the metastability condition is not met and therefore Gibbs free energy relaxation is not activated" (p.344).

**Three-phase liquid–vapour–gas: Flåtten, Pelanti & Shyue 2018; Pelanti & Shyue 2019 (IJMF 113)**
- Same switch, written as min(α_k, α_j) > ε. No ε value is given (2018 p.426; 2019 pp.209–210).
- "Thermal and chemical relaxation processes are typically activated at interfaces only" (2019 p.217).
- Cavitation tube: activation if T_liquid > T_sat(p) (2018 p.432; 2019 pp.220–221).
- Pelanti & Shyue 2019 conclusions (p.226): instantaneous heat and mass transfer is listed as a limitation.

**Pelanti 2026 (Comput. Fluids 305)**
- "chemical relaxation is activated when the liquid temperature… is greater than the saturation one, T_l > T_sat(p), therefore here we allow only evaporation" (p.8).
- **"Note that an initial vapor content in the liquid is numerically necessary to model cavitation"** (p.8).
- General interface tolerance 1e-3 (p.8).

**Sirianni & Re 2026 (JCP 545)**, water test: "chemical relaxation (ν → ∞) is enabled only if the liquid phase is in metastable conditions, as done by Pelanti et al." (p.12).

**Assumptions and controls**
- A vapour seed is required. All water cavitation tubes use α_v = 1e-2.
- The ε band decides where transfer is allowed.
- The "metastable" state is the superheat T_l > T_sat(p), with no tensile limit.
- A grep of all 17 relaxation-framework texts found no tensile strength, nucleation or cavitation-pressure threshold. No test reports negative liquid pressure. Minima reported without mass transfer are 1e-3 atm (Saurel 2008 p.344), 28 Pa (Pelanti & Shyue 2019 p.222) and 76 Pa (Pelanti 2026 p.9).

### F4. Phase change triggered by a fixed cavitation pressure

**Wu, Xiang & Wang 2018 (JFM 857)**
- Model: 4-equation liquid/vapour/air model with chemical-potential relaxation, ν = ∞ when triggered.
- Condensation trigger: p > p_sat(T).
- Evaporation trigger: p < p_threshold, eq. (2.17), p.857: p_threshold = p_ref,1 + (p_ref,0 − p_ref,1)(T − T_ref,1)/(T_ref,0 − T_ref,1).
  - T_ref,0 = 273.15 K, T_ref,1 = 288.15 K; p_ref,0 = −115.0 MPa, p_ref,1 = −100.0 MPa (Caupin & Herbert 2006).
  - "with the assumption of pure water, only the homogeneous cavitation process is considered".
  - Runs are at 300 K, outside the fit range. Extrapolated p_threshold ≈ −88 MPa [inferred].

**Wu, Liu & Wang 2021 (JFM 909)**
- Adds a near-surface heterogeneous threshold from the CNT barrier with a contact-angle factor [(2−cos ξ)(1+cos ξ)²/4]^{1/2} (eq. A2, p.A7-25).
- With ξ = 150°, p_surface ≈ p_bulk/9; the printed sentence is garbled as "p_bulk is approximately 1/9 of p_bulk" (p.A7-25).
- The axisymmetric convex case reaches "approximately −100 MPa" at the focus with no cavity (p.A7-23). That is below the ≈ −88 MPa bulk threshold extrapolated to 300 K [inferred inconsistency].

**Zhao, Wang, Xu & Wang 2026 (PRF 11)**
- "the phase transition is initiated when the local pressure drops below the cavitation threshold… set at p_threshold = −2.3 MPa according to the experiment [8,37]", where [8] = Sembian 2016 and [37] = Briggs 1950 (p.044301-7).
- The relaxed solution still reaches ≈ −8.9 MPa at full focus (p.-15/16, Fig. 13).

**Controls and evidence**
- A single static p_threshold, independent of time scale, volume and nuclei.
- The −2.3 MPa value is Sembian's simulated focal minimum (−23.29 bar, Table IV, p.056102-14), not a measured threshold (see Gap G2).
- Wu 2019 and Wu 2022 state only the condensation trigger p > p_sat(T) (2019 p.1063; 2022 p.A52-8). The evaporation trigger is not stated (not found).

### F5. Finite-rate thermo-chemical relaxation (metastable liquid allowed)

**De Lorenzo, Lafon & Pelanti 2019 (JCP 379)**
- Rate law: dm1/dt = −[(g1−g2)/τ_g]·(A_int/V) (eq. 61, p.289).
- "the mass transfer occurs when one of the phases is metastable… the spinodal curve is the limit beyond which phase change has already happened" (p.284).
- Possible closures are "nucleation models…, statistical mechanics theory…, or simpler relaxation models" (p.289).
- Result: "For values lower than τ_g = 10⁻² the results do not change anymore" (p.296, IAPWS tube).

**Pelanti 2022 (IJMF 153)**
- Arbitrary ϑ and ν, solved by semi-exact exponential solutions; assumes τ_μ ≪ τ_ϑ ≪ τ_ν.
- "the activation of instantaneous mass transfer does not allow the description of metastable states" (p.16).
- Cavitation tube rates: ϑ = 2000 Pa/(s K); ν = 1e-4 Pa kg²/(s J²) (pp.12–13).
- Barták rate, eq. (84): ν = C_r α2^0.6 ((p_sat−p)/(p_crit−p_sat))^1.76, with C_r = 1 Pa kg²/(s J²) and p_crit = 22.064 MPa.

**Pelanti 2026**: ν = 0.4e-3 and 1e-4 kg s/m⁵ (pp.8–9).

**Sirianni & Re 2026**
- Full 7-equation model with finite μ, λ, θ, ν.
- "infinitely fast relaxation… cannot predict the appearance of metastable states" (p.2).
- Barták: ν = 1e2 follows saturation; ν = 1e-1 and 1e-2 do not match (§5.2).

**Controls.** The rate constant. Its values and even its units differ between papers. All rates are tuned (Barták) or swept, never derived for water under tension [inferred]. The metastable liquid is superheated, p < p_sat(T), but none of the tests reaches p < 0 (not found).

### F6. Pre-seeded free gas ("heterogeneous cavitation" without phase change)

**Saurel, Petitpas & Berry 2009 (JCP 228)**
- "As gas is present, the pressure cannot become negative. To maintain positive pressure, the gas volume fraction increases and creates a cavitation pocket" (§4.5, p.1696).
- On barotropic models: "Cavitation is thus modeled as a mechanical relaxation process, occurring at infinite rate… a deficiency when pure liquid is present" (App. A, p.1707).

**Neron, Saurel, Chiapolino & Fraysse 2023**: "thanks to the small amount of air present in the liquid, sub-scale bubbles grow during pressure relaxation, maintaining pressure positivity… This simplified modeling of cavitation is in principle representative enough in explosion situations" (p.116112-18).

**Niu & Wang 2016**: α_g = 1e-6 in the drop (p.211). Mass transfer is excluded "due to insufficient saturation model for the two-fluid model" (p.201).

**Biasiori-Poulanges & Schmidmayer 2023 (PoF 35:013312)**
- Model: p- and T-disequilibrium multicomponent model with finite pressure relaxation δp_k = Σ μ α_k α_j (p_k − p_j) (eq. 18, p.-5).
- Seed: α_g = 1e-6 "corresponds to the preexisting nuclei in non-purified water" (p.-6), but App. B calls it "representative of purified water" (p.-16).
- μ range from a Keller–Miksis collapse test (1D bubble, 100 cells per **bubble** diameter):
  - μ ∈ [0.1, ∞], which "can be extended when refining the mesh size, so that μ ∈ [a, ∞] with a → 0 for an infinitely small mesh size" (p.-8, Table II).
- Calibration:
  - μ = 3.5 from Sembian's cloud centre x_c and collapse time t_c (pp.-11/12);
  - μ = 0.5 for the Field 1989 gelatin case (p.-13);
  - "only valid for the two configurations… and for an initial gas volume fraction α_g = 10⁻⁶" (p.-15).
- Sensitivity to α_g (App. B, p.-16): α_g = 1e-5 and 1e-7 with μ = 3.5 give 40–60 % error on the maximum gas volume (vs ≈ 650 % for μ = ∞). Recalibration gives μ = 2.50 and 4.60.

**Schmidmayer & Biasiori-Poulanges 2023**: same μ = 3.5 and α_g = 1e-6; "In the case of pure water, cavitation is absent" (p.063315-5).

**Damianos, Papoutsakis, Karathanassis & Gavaises 2026 (IJMF 194)**
- Model: six-equation model with p and T relaxed simultaneously, θ = μ. Analytic ΔP* = ΔP·exp(−(ρ1C²/a1 + ρ2C²/a2)μΔt) (eqs. 7–10, pp.5–6).
- Mechanism: "cavitation appears as a heterogeneous phenomenon driven by the expansion of pre-existing nuclei rather than by mass transfer" (p.6).
- GVF range 1e-6 to 1e-2. The lower bound is "a convergence point for low GVF in non-purified water, since… it yields identical results as GVF = 10⁻⁵" (p.6).
- "At high relaxation rates (μ → ∞), the negative pressure peak completely disappears, regardless of the GVF" (p.7).
- "for high initial GVF values (GVF ≥ 10⁻³), cavitation is absent due to the strong attenuation of the rarefaction wave" (p.9).
- Best fit GVF = 1e-3 with μ = 0.2–2, which "should not be generalised" (p.11).

**Controls.** α_g and μ. Both are calibrated per configuration (BP&S p.-15; Damianos p.11). The equivalent bubble size and number are undefined, since the gas is a homogenised fraction [inferred].

### F7. Transport-equation mass-transfer models (incompressible / weakly compressible)

**Singhal, Athavale, Li & Jiang 2002, "full cavitation model" (JFE 124)**
- Assumption: "there are plenty of nuclei for the inception of cavitation. Thus, our primary focus is on proper account of bubble growth and collapse" (p.618).
- Bubble pressure P_B = P_v (p.618).
- Turbulent offset: P′_turb = 0.39ρk (eq. 17) and P_v = P_sat + P′_turb/2 (eq. 18), the "phase-change threshold pressure" (p.619).
- Rates: R_e = C_e (√k/σ) ρ_lρ_v [2(P_v−P)/(3ρ_l)]^{1/2} (1−f_v−f_g) (eq. 23), and R_c analogous with f_v (eq. 24). C_e = 0.02, C_c = 0.01 (eq. 25), chosen "to completely eliminate negative pressure regions, obtain minimum pressures close to saturation pressures" (p.619).
- NCG effect on the threshold "has been neglected due to lack of a general correlation" (p.619).

**Schnerr & Sauer 2001** (via Pardo-Vigil 2026 eqs. 14–17 and Liu J. 2026 p.4–6)
- α = n(4/3)πR³/(1 + n(4/3)πR³).
- ṁ ∝ sign(p_v−p)(ρ_vρ_l/ρ)α(1−α)(3/R)√((2/3)|p_v−p|/ρ_l).
- Defaults n0 = 1.6e13 m⁻³ and R0 = 1 µm (Liu J. 2026, p.6). α_nuc ~ 1e-5 "according to Schnerr and Sauer" (Liu J. 2026, p.5).

**Zwart et al. 2004** (ZGB): cited as a simplified-Rayleigh–Plesset model (Roohi 2016 p.3; Liu J. 2026 p.2). Not read.

**Liu, Wang & Liu 2026 (IJMF 195)**
- Keeps the second-order RP inertia term.
- Critical radius R_c = √(9 n_g K T/(8πγ)) (eq. 13, p.4).
- Evaporation for p < p_v: ṁ⁺ = (4.5 n K T ρ_v/γ)(1−α_v)√((2/3)(p_v−p)/ρ_l) (eq. 19, p.5).
- NCG molar density n = 0.4 mol/m³ (range 0.1–0.8), R0 = 1 µm, C_e = 1, C_c = 0.1 (p.5).
- Applied to a NACA0015 hydrofoil and a venturi, not drops.

**Brandao, Bhatt & Mahesh 2020 (JFM 885)**
- Compressible homogeneous mixture with finite-rate (Saito-type) mass transfer, eq. (2.9), p.A19-6: S_e = C_e(α_v+α_g)²(1−α_v−α_g)² ρ_l max(p_v−p, 0)/(ρ_v√(2πR_vT_s)); C_e = C_c = 0.1 m⁻¹.
- Seeds α_v0 = 1e-9 and α_g0 = 1e-6, or 1e-2 and 1e-2 (Table 2, p.A19-10).
- "The simulations are initialized with a spatially uniform void fraction of vapour (α_v0) that nucleates the cavitation".

**Drop/column uses of F7**
- Forehand et al. 2023 (STAR-CCM+, Schnerr–Sauer and full RP):
  - "liquid turns into vapor when the local pressure falls below an activation pressure. For some models, this is the vapor pressure" (p.023315-5).
  - Seed density 5e4 m⁻³ with a 7e-7 m nucleus diameter is "very conservative" (p.-9) and "unrealistically small" (abstract).
  - Peak vapour fraction ≈ 2.5e-10, equivalent radius 3.43e-9 m, "less than the assumed nucleus size" (pp.-11/12).
- Ezzatneshan, Mohammadiha & Akbari 2025 (STAR-CCM+, Schnerr–Sauer): evaporation for p ≤ p_v (eq. 4). The p_v, n0 and R_B values are not found.

**Controls.** p_v (+ offset) is the onset. n0 and R0 (or C_e) set the rate. Background flows: Roohi 2016 (Kunz/SS/Zwart behind a disk), Huang 2014 (LES, Zwart), Yang 2022 (submerged jet, ZGB). These are listed as checked, with no drop relevance.

### F8. Transported nuclei population with Blake activation (Pardo-Vigil, Pandal & González Pérez 2026, IJMF 202)

**Equations**
- Bubble-number transport, eq. (9). History variable n0 (all nuclei ever activated), eq. (53).
- Spectrum N(R) = a/R^b (eq. 33).
- Smallest nucleus activated at p∞, eq. (41): R0,min = (32S³/(27 p_G,0 (p_V−p∞)²))^{1/3}.
- Equilibrium active count n_eq(p∞) = ∫_{R0,min}^{R_max} N dR (eq. 42).
- Activation source S_n,act = ρ_m (dn_eq/dp∞)(Dp∞/Dt) (eq. 50).
- Limiters (eqs. 51–55, pp.8–9): no deactivation, and no double activation once n0 ≥ n_eq. So n0 = n_eq(min p∞ along the Lagrangian path) [inferred].
- Growth: Schnerr–Sauer form with the Rayleigh velocity (eq. 17).

**Results**
- Nuclei-deplete water (a = 1.89e-23 m^1.34, b = 5.34, n = 2.3e5 m⁻³; p.13) sustains tension. Minimum pressure "in the order of −28 kPa" (p.29); cavitation "does not take place due to the lack of available nuclei" (p.~25).
- Abundant water (n = 1.1e8 m⁻³) behaves like constant-n Schnerr–Sauer.

**Mesh study.** GCI on the time-averaged drag only: three meshes, C_D = 0.5028/0.5026/0.5063, apparent order 12.29 (pp.15–17).

**Limitations**
- Wall-nucleation source divided by the wall-cell thickness (eq. 65), so it is mesh dependent [inferred].
- Incompressible liquid, no energy equation (p.2).

### F9. Euler–Lagrange and one-way bubble models

**Hsiao & Chahine 2005 (JFE 127)**
- One-way Lagrangian nuclei with a surface-averaged-pressure RP model (eq. 6). Spectrum n(R) ∝ R^{−β}, β = 2.5–4 (p.59).
- Blake-type critical pressure (eq. 13, p.60): P_cr = p_v − (3k−1)(2γ/3k)^{3k/(3k−1)}(p_g0R0^{3k})^{−1/(3k−1)}.
- Inception is defined acoustically, as a rate of peaks above a level (Table 2, p.63). Acquisition time 0.2 s vs 1 s changes the cavitating fraction (Fig. 9, p.60).

**Maeda & Colonius 2018 (JCP 371)**
- Point bubbles (Keller–Miksis with reduced heat and mass transfer, eqs. 24–27). Gaussian kernel β(x) = ΣV_nδ(d_n,h) (eqs. 20–21).
- p∞ correction removes the bubble's own scattered field (eq. 31, App. C).
- Validity: {R_b, Δ} ≤ h < L_b (eq. 32, p.1000).
- Nuclei are prescribed; there is **no activation model**.
- Convergence: scattered-pressure error decreases at roughly half to first order for Δ = 50–300 µm with R0 = 10 µm, "some saturation of the error is evident" (Fig. 4b, p.1005–1006).

**Kondo & Ando 2016 (PoF 28)**
- One-way Gilmore bubbles (eq. 3) driven by the pressure at Lagrangian markers, with R0 = 10 µm or 10 nm and κ = 1 or 1.4.
- Recorded marker minimum −33 MPa vs Blake −5.6 MPa for R0 = 10 nm (p.033303-8). No two-way relief.

### F10. Onset criteria from single-bubble and molecular models (inputs to thresholds)

**Blake threshold** (static, quasi-static R → R_c)
- Pardo-Vigil eq. (40): R_c = √(3p_G,0R0³/(2S)), p_c = p_V − 4S/(3R_c).
- Gatica 2025 eq. (10) uses R_crit as a classifier.

**Coulombel & Denner 2026 (IJMF 194:105489)**
- Onset is defined as R(t) > R_Ue(t), the unstable equilibrium radius with Ṙ ≠ 0 (§3.2, pp.2–3).
- Blake is "the lower bound for cavitation across all conditions" (abstract). For τ/t_i ≳ 10³ the onset equals Blake (p.4).
- Minimum critical tension −p*_ng,C ∝ τ^{−β} with ½ ≲ β ≲ ⅔ (Fig. 9, p.5–6).
- Fracture limit p_frac from Fisher (eq. 8) at T = 300 K, t_frac = 1e-6 s.
- Keller–Miksis model with a sin² pulse; no experimental validation (p.7–8).

**Gatica, van 't Wout & Haqshenas 2025 (PoF 37)**
- Four stable/transient classifiers (Flynn, acoustic emission, Ṙ/c > 1, R_max > R_crit) × RP/KM/Gilmore.
- They disagree often. Random-forest ensemble accuracy 0.823 (Table III).

**Shen, Wu & Lin 2025 (Ultrason. Sonochem. 119)**
- Bubble-cluster ODEs, 6 radii from 0.5 to 10 µm, "Number" = 4e5 in a 3 mm cube (Table 1, p.3).
- Five criteria: R_max ≥ 2R0, U_max ≥ c_g, U_max ≥ c_l, T_max ≥ 1550 K, T_max ≥ 5000 K. The threshold fits P = A f^α + B, with α between 0.5 and 1 in water (p.3).
- At 2500 kHz: 2000 kPa (T_max ≥ 5000 K) vs 600 kPa (R_max ≥ 2R0) in water (p.3–4).
- Threshold vs bubble number is non-monotonic (abstract).
- Blake threshold of the largest bubble (10 µm) = 102.5 kPa (p.3).

**Kuksin et al. 2010 (PRB 82:174101)**
- Nucleation-and-growth (NAG) model: void volume from J[P(τ)] convolved with RP growth. Lennard-Jones MD scaled to hexane.
- "an order of magnitude change in strain rate changes spall strength just by several percent" (p.174101-8).

**Stan et al. 2016 (JPCL 7:2055)**
- Measured P_spall = −146 ± 34, −137 ± 41 and −152 ± 35 MPa (Table 1, p.2058).
- NAG model with heterogeneous nucleation "at −30 MPa" plus inertial growth (Fig. 4, p.2059).
- Relief time t90 = 0.353 ρ^{1/2} K^{−1/3} |p|^{−1/6} n_c^{−1/3}. Nuclei concentration 1e-10 to 1e-9 mol/L (p.2059).

---

## 2. Drop, column and impact CFD studies

Notation:
- cells/D = cells per drop or column diameter.
- "MS on" = the quantity on which the mesh study was done.
- "Vapour only via relax." = whether vapour or void appears only by relaxation to saturation.
- All values carry the page references in the paragraphs of §1 or in the extraction notes; the key page is given in each cell.

| Study | Configuration, loading | Model / EOS | Onset criterion and value | Source of value | Vapour only via relax. to sat.? | cells/D | MS on | Experiment compared, agreement |
|---|---|---|---|---|---|---|---|---|
| Haller 2002 JAP | 200 µm sphere, 500 m/s, rigid wall, axisym. | Front tracking Euler, SG water Γ = 4.0, P∞ = 6.13e8 (p.2823) | none; "could produce cavitation" (p.2825) | — | no phase change | not inferable (0.5–4 M pts, domain not found) | axial ρ, p, T and shock position at 10 ns (Fig. 5, p.2824) | none; jetting time 2.5–3.0 ns vs analytic (Table I) |
| Sembian 2016 PoF (simulation) | 22 mm column, Ms 1.75 and 2.4 blast, 2D | Star-CCM+ VOF, Tait B = 3050 bar, γ = 6.68 (p.-6) | none; "cavitation dynamics is not modelled" (p.-6) | computed focal p_min −4.24 / −23.29 bar (Table IV, p.-14) | no phase change | 440 (p.-6) | blast wave without the column only (p.-7) | sensors T2 19.6/19.1, T3 7.89/11.4 bar exp/comp (Table III); sensors "not designed to measure negative pressure" (p.-13) |
| Niu & Wang 2016 CF | 200 µm drop, 200–500 m/s, 2D/3D | 6-eq. two-fluid, SG γ = 1.932, P∞ = 1.1645e9 (p.202) | none; dilation of α_g = 1e-6 seed (p.211) | arbitrary seed | no mass transfer (p.201) | ambiguous (Δx = 0.0001, unit missing) | 3D shock position (100³–140³, p.212) | none; max wall p vs theory (Fig. 20) |
| Kondo & Ando 2016 PoF | 10 mm 12 % gelatin "drop", slider 110 m/s (Field 1989), 2D | Multicomponent Euler SG + one-way Gilmore | nucleation "roughly within the −20 MPa contour" (p.-7/8) | overlay of own sim on Field photo | no phase change | 200 (p.-5) | none (not found) | schlieren "well reproduced" (Fig. 4); water hammer vs Heymann |
| Xiang & Wang 2017 JFM | 9.6 mm column ± air cavity, Ms 1.47/2.0/2.4, 2D | 2-eq. diffuse interface, SG 6.12 / 0.343 GPa | a posteriori p < p_sat = 2339 Pa (p.837) | p_sat | no phase change | 333 (p.831) | contours and axial p; "slight variation of the negative peak pressure" (p.830) | qualitative schlieren vs Sembian (Fig. 4) |
| Wu, Xiang & Wang 2018 JFM | 10 mm cylinder, 50–200 m/s, rigid wall, 300 K, 2D | 4-eq. L/V/A, SG (Han 2017), chemical relaxation | p < p_threshold(T) = −115 to −100 MPa (eq. 2.17, p.857) | Caupin & Herbert 2006 homogeneous fit | no: triggered below threshold, then ν = ∞ | 500/1000/1500 (p.858) | p along axis behind confined shock at 4 µs (p.858–859) | Field 1989 frame (j) zone F, qualitative; θ_c vs analytic (Table 2) |
| Kyriazis 2018 ACIS | 10 mm planar, 110 m/s; axisym. 27.5–550 m/s | Barotropic HEM, c_m = 1 m/s below p_sat = 2340 Pa | p < p_sat (EOS) | p_sat | yes (equilibrium) | 300 (planar, p.52) | max wall p and α_v line (p.54) | Field 2012 frames "similar"; vapour on upper sides vs centre in exp. (p.53–54) |
| Oguri & Ando 2018 PoF | laser shock on gas bubble in 10 % gel, axisym. | Euler SG | probability sigmoid, p_th = −24.4 MPa, σ = 6.2 MPa (eq. 3, p.-5) | own sim |p_min| + measured probabilities | no phase change | Δx = 0.24 µm (bubble scale) | none (not found) | shock/bubble radius well reproduced (p.-4) |
| Wu, Wang & Xiang 2019 JFM | 10 mm cylinder with air/vapour cavity, 50–200 m/s | as Wu 2018 | only condensation p > p_sat stated (p.1063) | — | — | 500/1000/1500 (App. A) | wall/centre/shock lines at t* = 0.5 | Rayleigh collapse vs Quinto-Su 2009 |
| Marzbali & Dolatabadi 2020 PoF | 200–1000 µm, 100–500 m/s, dry or wetted wall | OpenFOAM VOF, Tait N = 7.415 | none; phase change "not integrated" (p.-9) | — | no phase change | 400/500/666 (p.-4) | positive peak p, < 0.25 % (p.-5) | none; Heymann correlation |
| Biasiori-Poulanges & El-Rabii 2021 PoF | sphere, Ms 1.1–6.0, axisym. | ECOGEN immiscible, SG; "phase changes are not modeled" (p.-6) | p_min vs −134 MPa or −2.3 MPa; onset Ms 5.0 / 1.7 (Table I, p.-8) | Fisher CNT; Sembian (called "experimental", actually simulated) | no phase change | AMR 3 levels, size not found | none (not found) | ray theory only |
| Wu, Liu & Wang 2021 JFM | 5 mm drop, flat/concave/convex wall, 50–300 m/s | as Wu 2018 | p_bulk(T) (Wu 2018) and p_surface ≈ p_bulk/9 (eq. A2, p.A7-25) | CNT with contact-angle factor ξ = 150° | triggered | 1000 (p.A7-7) | refers to 2018/2019 | none quantitative |
| Wu, Wang & Liu 2022 JFM | 5 mm drop into 180° wall, 300 m/s, tandem cavities | as Wu 2018 | condensation only (p.A52-8) | — | — | 4000 (p.A52-8) | pressure fields and p_max(t); cavity on p_wh (pp.A52-8 to -12) | qualitative vs Sturtevant & Kulkarny |
| Biasiori-Poulanges & Schmidmayer 2023 PoF | 22 mm column Ms 1.75–2.4; gelatin drop 110 m/s | ECOGEN p,T-disequilibrium, SG water γ = 2.35, p∞ = 1e9; finite μ | growth of α_g = 1e-6; onset Mc ∈ [1.9, 2.0] (p.-13) | α_g assumed; μ = 3.5 calibrated on Sembian x_c, t_c | no phase change | 100 + 3 AMR levels = 800 [inferred] | equivalent cloud radius R(t) at μ = 10, 100–800 cells/D, order 1.7 (Fig. 4–5) | Sembian cloud "very well agrees" (Fig. 13), M 1.75 no cloud; Field gel "relatively well" |
| Schmidmayer & BP 2023 PoF | 22 mm column vs sphere, M 1.6–6 | as BP&S | δV_max indicator; onset [1.8, 2.0] column, [2.0, 2.2] sphere (p.-7) | inherited μ, α_g | no phase change | 400 (p.-4) | none new | none new |
| Forehand 2023 PoF | 22 mm circle M 2.4; square; 2 mm sphere M 1.5–5 | STAR-CCM+ 3-phase VOF, SS / full RP | p < p_v,t (eq. 12); seeds 5e4 m⁻³, d = 0.7 µm (p.-9) | tap-water nucleus size; "unrealistically small" density | yes (p < p_v), seed-limited | 157/314/629 for the 2 mm sphere [inferred] | max (positive) pressure at probe P8, Richardson < 2 % (p.-4) | Sembian sensor 3 "not good" (p.-8) |
| Xu 2023 JFM | 4.8 mm column, planar/converging/diverging, M0 1.2–4.5 | 5-eq., SG 6.12 / 343.44 MPa | a posteriori; −10 MPa "far exceeded… −2.3 MPa" (p.A12-17) | Sembian (simulated value) | no phase change | 800/1200/1600 (App. B) | axial p at 3.6 µs, before full focus [inferred] | Sembian qualitative; "stronger focus pressures" (p.A12-10) |
| Rosselló 2023 JFM | 2.84 mm free drop, internal laser shock | OpenFOAM VOF, Tait (B = 303.6 MPa, γ = 7.15), no phase change | ≈ −4.5 MPa isobar of cumulative p_min (p.A19-11) | own unconverged sim matched to clouds; VoF "may underestimate the pressures" (p.A19-12) | no phase change | ≈ 284 [inferred, 10 µm] | none (not found) | cloud shape vs isobar (Fig. 5) |
| Reese 2024 IJMF | 2.84 mm drop, laser at r = 853 µm | same solver | none; seeded bubble at 4.5 MPa "corresponds to the cavitation threshold" (p.3) | Rosselló 2023 | no phase change | ≈ 284 [inferred]; 2.5 µm jet stage | none (not found) | jet speed 60 vs 46 m/s (p.4) |
| Sobral 2024 (arXiv; PoF) | piston-driven column, h ≈ 80–220 mm | 1D spring–mass chain | thresholds 0 bar and −1 bar (p.12) | assumed "likely heterogeneous" | — | n = 10–50 masses | p_t,max (App. A) | own phase maps; "close" (p.12) |
| Zhang 2025 PoF | 22 mm / 2.84 mm drop with internal 100/200 MPa bubble, 3D | barotropic HEM | p < p_s = 2340 Pa (eq. 5, p.-3) | p_sat | yes (equilibrium) | ≈ 147 / 122 [inferred] | none (not found) | Obreschkow 2011, Reese 2024 cloud shapes, qualitative |
| Ezzatneshan 2025 JAE | 22 mm column M 2.4; tandem drops | STAR-CCM+ VOF, Tait, SS | p ≤ p_v (eq. 4); values not found | p_v | yes | not inferable (5000×750 pts) | none (not found) | Sembian sensor 3 "acceptable… but discrepancies" (p.-5/6) |
| Damianos 2026 IJMF | 22 mm column, M 2.4 | 6-eq. (+7th energy), SG, finite μ = θ | growth of GVF 1e-6 to 1e-2; best GVF 1e-3, μ 0.2–2 (p.11) | GVF from literature; μ tuned to sensor attenuation | no phase change | 50 + 4 AMR = 400 (p.6) | front-sensor (5 mm) history (Fig. 3) | Sembian attenuation 59.74 %: GVF 1e-6 gives 31.5 % (14.32 vs 7.89 bar); GVF 1e-3, μ = 0.5 gives 57.6 % (Table 2, p.8) |
| Liu Y. 2026 PoF | 0.9 mm sphere, 50–750 m/s, oblique | OpenFOAM v13 VOF, Tait, no phase change | p < p_sat proxy, 3 kPa iso; onset 90–99 m/s (p.-12) | p_sat | no phase change | 70/80/90 (Field 10 mm case) | schlieren and shock-front y_s (Fig. 2) | Field 1989 fronts "agree well"; Avila 2024 cloud qualitative |
| Zhao 2026 PRF | 4.8 mm column with rigid rod, M0 2.4, 3.0 | 3-comp. diffuse interface, SG, chemical relaxation | p < −2.3 MPa (p.-7) | Sembian 2016 + Briggs 1950 | triggered, then ν = ∞ | not found (2.88–15.68 M cells) | line profile at t* = 1.17 (Fig. 4) | IBM validation only |
| Viqueira-Moreira 2026 SW | 1.9–2.0 mm drop, projectile 1469–1717 m/s | 5-eq. SG, no cavitation | none; notes artificial tension (p.4–5) | — | no phase change | 75 / 140 points per diameter | jet and shock-envelope morphology, 4–7 AMR levels | own schlieren "close agreement" |
| Agrež 2026 US (simulation) | 2.6 mm sphere, 131/165 m/s | OpenFOAM VOF, Tait, no phase change | none; S2 tension ≈ −60 bar (p.6); text quotes −1 to −30 MPa heterogeneous (p.7) | — | no phase change | ≈ 1300 [inferred, 2 µm] | none (not found) | cloud position vs computed tension; exp. onset 140–150 m/s |

Further impact papers checked:
- Hao et al. 2026a (arXiv:2603.04119; potential-flow load plus FE) and Hao et al. 2026b (arXiv:2610.23178; incompressible Basilisk VOF) do not model cavitation (grep: only reference titles). Hao 2026a calls compressible effects "beyond the scope" (p.26).
- Vozhakov et al. 2025 (review) surveys cavitation qualitatively and calls for work on "the conditions for cavitation formation, cavitation pressure" (pp.16–17). It gives no criterion.

**Patterns across the table** [inferred from the rows]
1. **Onset values used:**
   - p_sat (Xiang, Kyriazis, Forehand, Zhang, Ezzatneshan, Liu Y.);
   - CNT −100 to −134 MPa (Wu, BP-ER);
   - −2.3 MPa traced to Sembian's simulation (BP-ER, Xu, Zhao);
   - self-calibrated values (Kondo −20 MPa, Oguri −24.4 MPa, Rosselló −4.5 MPa);
   - seeds without a threshold (Niu, BP&S, S&BP, Damianos).
2. **Mesh studies** (27 rows):
   - None tests the negative-pressure minimum, onset time or onset Mach.
   - Xiang 2017 reports that the negative peak varies with grid (p.830).
   - BP&S 2023 converges a cloud radius at fixed μ = 10 (not the calibrated 3.5).
   - Xu 2023 compares profiles before the focus.
3. **Experiments:**
   - Agreement is judged on cloud shape and position, sensor peaks (positive) and schlieren fronts.
   - The only quantitative cavitation-side comparison is Damianos' sensor-3 attenuation, which their best fit reproduces with GVF = 1e-3, where "cavitation is absent" (p.9).

---

## 3. Verification test cases for cavitation in compressible solvers

All water cases below use the SG "Saurel 2008 water" unless stated (Saurel 2008 Table 1, p.324):
- liquid γ = 2.35, p∞ = 1e9 Pa, Cv = 1816, q = −1167e3 J/kg;
- vapour γ = 1.43, p∞ = 0, Cv = 1040, q = 2030e3, q′ = −23e3 (−23.4e3 in Pelanti 2014, Table 1 p.344).

### 3.1 Two-phase expansion ("cavitation") tube, ±2 m/s
- **Saurel et al. 2008 (§7.5, pp.340–344):**
  - 1 m tube, discontinuity at 0.5 m, ρ_l = 1150 kg/m³, 1 bar, α_v = 1e-2, u = −2 / +2 m/s.
  - Fig. 14 at t = 3.2 ms without mass transfer (exact Kapila solution, Petitpas 2007).
  - Fig. 15 with mass transfer: "Liquid water is expanded until the saturation pressure is reached… then evaporation appears"; vapour mass fraction ~ 4e-4. Grid not found.
- **Pelanti & Shyue 2014 (§5.1, pp.343–345):**
  - T_l = 354.728 K, ρ_v = 0.63 (thermal equilibrium).
  - 5000 cells, CFL 0.5, t = 3.2 ms (Fig. 1). Variants p, p–pT, p–pT–pTg, p–pTg.
  - The pressure is driven to p_sat with transfer and keeps falling without it.
  - The Zein et al. 2010 scheme required Courant 0.15, and "as low as 0.03" for strong rarefactions (p.~345).
- **Sirianni & Re 2026 (§5.1, Table 5 p.15, Fig. 10 p.16):**
  - Domain [−0.5, 0.5], Δx = 1 mm, CFL 1, t = 3.2 ms.
  - Seven-equation model with μ = 1e4 1/(Pa s), λ = 1e11, θ = 1e12 Pa/(K s); thermo-chemical relaxation off, T only, or T and g.
  - "great agreement" with Pelanti 2014.
- **Orlando et al. 2025 (arXiv, §7.2):** mechanical only, 65,536 cells, Courant 0.9. Compared with the analytical Kapila solution. The case "can be subject to the formation of the vacuum state".
- **De Lorenzo et al. 2019 (§7.1, p.295):**
  - SG (4.4, 6e8). |u| = 0.2 m/s with 1000 cells, t = 0.2 ms (Fig. 7), varying τ_p.
  - |u| = 2 m/s with 5000 cells, t = 0.32 ms (Fig. 8), τ_p = Δt/10, hA_int/V varied. At 1e6 W/(m³K) it is "practically indistinguishable" from Pelanti 2014.
- **Pelanti 2022 (§8.2.1, pp.12–13):**
  - NASG Table 3. T = 353 K < T_sat = 372.3 K, α_v = 1e-2, ±2 m/s, 5000 cells, CFL 0.5, t = 3 ms.
  - Finite-rate cases ϑ = 2000 Pa/(s K) and ν = 1e-4 Pa kg²/(s J²). Exact p- and pT-relaxed solutions shown (Figs. 4–5).

### 3.2 Strong expansion tube, ±500 m/s
- Saurel 2008 (Fig. 18): "large cavitation pocket where the gas volume fraction is close to 1".
- Pelanti & Shyue 2014: 5000 cells, CFL 0.1, t = 0.58 ms (Fig. 2, p.345).

### 3.3 Air-seeded cavitation tube, ±100 m/s (mechanical only)
- Saurel, Petitpas & Berry 2009 (§4.5, p.1696, Fig. 12): 1 m, water ρ = 1000, 1 atm, α_air = 1e-2 everywhere, discontinuity at 0.5 m, t = 1.85 ms, 1000 cells.
- "Excellent agreement with the exact solution of the 5-equation model."

### 3.4 Three-phase cavitation tube, ±20 m/s
- Flåtten et al. 2018 (§4.1, pp.431–433); Pelanti & Shyue 2019 (Exp. 5.2.1, pp.220–221, Fig. 7); Pelanti 2026 (§5.1, pp.8–9, Figs. 1–3).
- Setup: α_v = 1e-2, α_g = 0.1 (air γ = 1.4, Cv = 718), p0 = 1e5 Pa, T0 = 354 K, discontinuity at 0.5 of [0,1], 3000 cells, CFL 0.5, t = 6 ms.
- Variants: p, pT(lv), pT, pT(lv)g, pTg. Pelanti 2026 adds finite ν = 0.4e-3 kg s/m⁵.
- "the pressure reaches much lower values here if mass transfer is not activated" (2018, p.432).

### 3.5 Other one-dimensional expansions
- **Subcooled pure-liquid double expansion** (Chiapolino 2017b, §6.6, pp.597–600):
  - pure liquid, 350 K, 1e5 Pa, u = ∓200 m/s, 1 m, 100 cells, first order.
  - Pressure drops "from 0.1 to 0.04 MPa, corresponding to the saturation pressure" (Fig. 13, t ≈ 0.165 ms).
  - Then "a pressure jump from 0.04 to 0.02 MPa"; "about 4 % of the liquid mass evaporates" (Fig. 14, t ≈ 0.65 ms).
  - **Notable: this case has no seed and no tension.** Equilibrium is applied immediately [inferred].
- **Liquid with air, ±1 m/s** (Chiapolino 2017a, §6.4, p.40, Fig. 7): 293 K, 1 bar, Y_air = 1e-5, Y_v ≈ 1.919e-7, 100 cells, t ≈ 3.5 ms.
- **IAPWS-IF97 tube** (De Lorenzo 2019, §7.2, pp.295–296):
  - 10 MPa, T = T_sat, α_v = 1e-2, ∓5 m/s, t = 0.5 ms, τ_p = Δt/10, hA_int/V = 1e11.
  - Results insensitive for τ_g < 1e-2.
- **Barták depressurisation** (Pelanti 2022 §8.2.4; Sirianni 2026 §5.2):
  - 12.5 MPa, 563.15 K, α_v = 1e-3, 1700 mm tube, 1000 cells, t = 17.5 ms, NASG Table 5.
  - The only standard case with a measured metastable pressure undershoot.
  - Fitted ν law (eq. 84).

### 3.6 Multi-dimensional cases with expansion focusing near walls (closest to spall)
- **Cavitating Richtmyer–Meshkov:**
  - Saurel 2009 §4.7, pp.1698–1701: 3 × 1 m, 900 × 400 cells, water at 200 m/s onto a wall, α_gas = 1e-6 in the water. "New interfaces appear dynamically near the solid boundary as a result of expansion waves focusing."
  - Pelanti & Shyue 2014 §5.3: 300 × 100 cells, mechanical only.
- **UNDEX near a rigid wall:**
  - Pelanti & Shyue 2019 Exp. 5.2.2 (p.222): 481 × 280 cells; bubble p = 8290e5 Pa, ρ_g = 1400, r_b = 0.05 m at (0, −0.22) m; water 1e5 Pa, 303 K, α_wv = 1e-4, α_g = 1e-7. At t = 0.529 ms, p = 28 Pa without mass transfer and 4417 Pa with it.
  - Pelanti 2026 §5.2 (p.9): wall p_min at t = 0.375 ms ≈ 4420 Pa (instantaneous), 1342 Pa (ν = 1e-4 kg s/m⁵) and 76 Pa (none).
  - Pelanti 2022 §8.2.1 (mechanical only): "the expansion regions near the wall do not reach very low pressure values as in the case of cavitation occurrence" (p.11).
- **UNDEX near a free surface:** Pelanti & Shyue 2019 Exp. 5.2.3 (p.223), qualitative vs Kleine et al. 2009; 669 × 600 cells, r_b = 3.5 mm.
- **Underwater projectile at 600 m/s:**
  - Saurel 2008 §7.6.1: α_v = 1e-3; pocket at 0.4 atm with transfer vs 1e-3 atm without.
  - Pelanti & Shyue 2014 §5.5: ≈ 0.5 bar vs ~1e-3 bar; 600 × 200 cells, t = 10 ms.

### 3.7 Bubble-scale tests used to qualify onset or rate parameters
- **BP&S 2023 Keller–Miksis collapse** (p.013312-6/8, Table II): spherical bubble, p∞/p_b = 1427, 100 cells per bubble diameter. Sets the admissible μ ≥ 0.1. This is the only published grid-dependence statement on a relaxation rate.
- **Bibal et al. 2024** (§4.3–4.4): methane bubble in a variable-pressure cylinder, and a nozzle with a 0.01 mm seed bubble (T0 = 119.98 K, Δp = 0.4 bar).
  - Three grids (256 × 2048 to 1024 × 8192, Fig. 28, p.27–29): finest converged, radius +86 %, volume × 6.41.
  - The only cavitation mesh-convergence study among the frameworks, but sharp-interface, seeded and not water.

### 3.8 Experimental benchmarks reused by drop/column CFD
- **Sembian 2016 column**, Ms 2.4 (cloud) vs 1.75 (no cloud).
  - Sensors at 5 mm and 18 mm, diaphragm 5.54 mm (Damianos p.2): 19.6 bar and 7.89 bar, attenuation 59.74 % (Damianos Table 2).
  - Sensors cannot read negative pressure (Sembian p.-13).
- **Field, Dear & Ögren 1989**: 10 mm 12 % gelatin disc at 110 m/s, frame (j) cavitation zone (used by Kondo, Wu 2018, BP&S, Liu Y.).
- **Rosselló 2023 / Reese 2024 drops.** Agrež 2026 onset at 140–150 m/s.
- None gives a measured local tension at onset. All thresholds derived from them pass through a simulation (Gap G2).

---

## 4. The gap

**G1. No study converges the quantity that decides onset.**
- In 27 drop/column/impact CFD studies, mesh studies use positive peaks, shock position, wall pressure, sensor histories or cloud radius (§2 table).
- Explicit evidence that the negative peak is not converged: Xiang & Wang 2017, "a slight variation of the negative peak pressure, which will not affect the following analysis" (p.830).
- Xu 2023's grid comparison (3.6 µs) precedes the complete focus (t* ≈ 1.25–1.28) [inferred from Fig. 13 and App. B].
- Among the compressible relaxation frameworks, only Bibal 2024 converges a cavitation case (methane, sharp interface). Every other framework paper has no mesh study of its cavitation tests (not found).
- Consequence: any threshold compared with p_min (F1, F4) inherits the unconverged minimum.

**G2. Threshold values are ad hoc or circular.**
- **−2.3 MPa** is Sembian's simulated focal minimum at Ma 2.4 (Table IV, p.056102-14), computed without a cavitation model on a 440 cells/D Tait VOF grid. It is reused as:
  - an "experimental" threshold (BP-ER p.097104-6);
  - "the cavitation threshold pressure of −2.3 MPa of unpurified water reported by Sembian" (Xu p.A12-17);
  - the activation pressure "according to the experiment" (Zhao p.044301-7).
  - Rosselló cites "a cavitation threshold between 0.42 and 2.33 MPa" from Sembian (p.A19-12); these are Sembian's two simulated minima.
- **−4.5 MPa** (Rosselló p.A19-11) is matched to the authors' own VoF field, which they say "may underestimate the pressures" (p.A19-12). Reese 2024 reuses it as a seed overpressure (p.3).
- **−20 MPa** (Kondo p.033303-8) comes from overlaying simulated contours on a photograph of gelatin, not water.
- **CNT values** (−100 to −134 MPa: Wu 2018 eq. 2.17; BP-ER) are homogeneous limits. Wu 2018 applies a 273–288 K fit at 300 K.
- No study uses a threshold that depends on loading time, sampled volume or nuclei content. Coulombel & Denner 2026 show that the critical tension scales as τ^{−β}, ½ ≲ β ≲ ⅔ (Fig. 9), and equals the Blake value only for τ/t_i ≳ 10³ (p.4).

**G3. Compressible relaxation frameworks have no onset model; they assume a seed.**
- Pelanti 2026: "an initial vapor content in the liquid is numerically necessary to model cavitation" (p.8).
- Every water cavitation-tube benchmark starts with α_v = 1e-2 (§3.1–3.4).
- Transfer is gated by T_l > T_sat(p) and an ε band (ε = 1e-6, 1e-4, 1e-3: Saurel 2008 p.333; Pelanti 2014 p.335; Pelanti 2026 p.8). Cazé 2024 calls such thresholds "not based on physical neither mathematical considerations" (p.9).
- Rates are either infinite because unknown (Saurel 2008 pp.330–331; Le Métayer 2013 p.103; Chiapolino 2017 p.35) or tuned (Pelanti 2022 eq. 84; Pelanti 2026 ν = 0.4e-3 and 1e-4 kg s/m⁵).
- None of the 17 framework papers mentions tensile strength, nucleation statistics or a cavitation pressure (grep). None reports a liquid at negative pressure.

**G4. Pre-seeded gas models replace onset by two calibrated constants.**
- α_g = 1e-6 is called both "non-purified" (BP&S p.-6) and "purified" water (p.-16).
- μ = 3.5 is "only valid for the two configurations… and for α_g = 10⁻⁶" (p.-15).
- The admissible μ range shifts toward 0 as the mesh is refined (p.-8).
- Damianos' best sensor fit (GVF = 1e-3, μ = 0.2–2, p.11) lies in the regime where "cavitation is absent due to the strong attenuation of the rarefaction wave" (p.9). It also lowers the wave speed by 34 % (Table 3). The fit therefore tests acoustic attenuation, not onset [inferred].
- With μ → ∞ "the negative pressure peak completely disappears, regardless of the GVF" (Damianos p.7). Onset is set by the seed, and tension exists only through the finite μ.

**G5. Nuclei-based models are incompressible, tuned to tunnels, or seed-starved.**
- Singhal assumes "plenty of nuclei" and fits C_e, C_c to "completely eliminate negative pressure regions" (pp.618–619).
- Forehand's seed density (5e4 m⁻³) is "unrealistically small" and gives α_v ≈ 2.5e-10 (abstract; p.-11).
- Pardo-Vigil 2026 is the only transported-activation model. It is incompressible RANS, deterministic, and its GCI covers only drag (pp.15–17).
- Maeda & Colonius converge only once nuclei are prescribed; they have no activation model and need {R_b, Δ} ≤ h < L_b (eq. 32).
- No drop/column CFD study transports nuclei or activates them by a Blake or dynamic criterion. Kondo & Ando's Gilmore bubbles are one-way (no relief).

**G6. Equilibrium models cannot hold tension and misplace the cloud.**
- Kyriazis 2018: "the bulk liquid tension cannot be captured" and vapour sits on the upper sides, not at the centre as in experiments (pp.53–54).
- BP&S: equilibrium "significantly overestimates the size of the bubble cloud" (p.-2).
- Zhang 2025 uses p_s = 2340 Pa with bubble pressures "chosen… [for] the desired appearance of the cavitation bubble clouds" (p.-5).

**G7. Onset is statistical in experiments but deterministic in CFD.**
- Hsiao & Chahine define inception as an event rate that depends on sampled volume and time (Fig. 9, p.60; Table 2, p.63).
- Oguri & Ando fit an inception probability with σ = 6.2 MPa (eq. 3).
- Gatica 2025: four single-bubble criteria disagree, ensemble accuracy 0.82 (Table III).
- Shen 2025: the threshold changes by ×3 between criteria at 2.5 MHz (p.3–4).
- No drop CFD reports an onset probability or uncertainty; onset Mach numbers are brackets of the run grid (BP&S [1.9, 2.0]; S&BP [1.8, 2.0] and [2.0, 2.2]).

**G8. Quantitative validation of onset is missing.**
- Sensors cannot measure negative pressure (Sembian p.-13; Xu p.A12-10; Forehand p.-8).
- Comparisons are cloud shape and position (BP&S Fig. 13; Rosselló Fig. 5; Zhang Fig. 4; Liu Y. Fig. 11) or onset/no-onset at two Mach numbers (Sembian 1.75 vs 2.4).
- Measured strengths at ns–µs loading (Stan 2016: −137 to −152 MPa; Table 1) are far below the −2.3 to −24 MPa values used in drop CFD. This gap is unexplained in the CFD literature [inferred].

**G9. Untested assumptions.** [inferred; each supported above]
1. That the pre-onset field is independent of nuclei: F1 and F4 runs are "valid only up to inception" (BP-ER p.-7).
2. That a cell-local, static pressure threshold is mesh-independent: never tested (G1).
3. That a uniform seed is equivalent to a nuclei population: α_g and μ are calibrated (G4).
4. That instantaneous relaxation is acceptable at shock time scales: rates are "infinite because unknown" (G3). Pelanti 2022 notes it removes metastability (p.16).

---

## 5. Papers from 2024–2026 in the index, checked

Cavitation modelling or drop/shock CFD (read):
- 2024
  - Bibal et al., compressible solver for bubble cavitation (JCP 500)
  - Cazé et al., cavitation in turbopumps (JCP 502)
  - Reese et al., shock refocusing near convex surfaces (IJMF 175)
  - Sobral et al., impulsively accelerated column (arXiv/PoF)
- 2025
  - Orlando et al., MEC six-equation framework (arXiv 2509.26284)
  - Chiapolino & Saurel, detonations with MG EOS (PoF 37; no cavitation content)
  - Ezzatneshan et al., tandem droplets (JAE 38)
  - Zhang et al., shock-induced cavitation bubbles in a spherical drop (PoF 37)
  - Vozhakov et al., review of high-speed drop impact (Exp. Fluids 66)
  - Gatica et al., ML classification of acoustic cavitation (PoF 37)
  - Shen et al., cluster-dynamics cavitation threshold (Ultrason. Sonochem. 119)
  - Coulombel MASc thesis (index row 1, undated; Polytechnique Montréal): model aspects in the companion Coulombel & Denner 2026
- 2026
  - Pelanti, three-phase mass-transfer relaxation (CF 305)
  - Sirianni & Re, finite-rate relaxation (JCP 545)
  - Damianos et al., gas nuclei in shock–drop (IJMF 194)
  - Coulombel & Denner, onset in transient pressure fields (IJMF 194)
  - Liu J. et al., second-order RP + NCG cavitation model (IJMF 195)
  - Viqueira-Moreira et al., hypervelocity impingement (Shock Waves 36)
  - Hao et al. 2026a, analytical–numerical impact model (arXiv; no cavitation)
  - Zhao et al., shock on drop with rod (PRF 11)
  - Hao et al. 2026b, droplet morphology and blade erosion (arXiv; no cavitation)
  - Liu Y. et al., drop impact with compressibility and cavitation (PoF 38)
  - Agrež et al., shocks, cavitation and jetting in impacting drops (US 134; simulation part)
  - Pardo-Vigil et al., two-equation nuclei activation model (IJMF 202)

Checked by title, out of scope (evaporation or combustion VOF, MD):
- 2024: multicomponent droplet evaporation in geometric VOF; VOF multicomponent evaporation with Robin BCs; evaporation-induced flow around sessile drops; low-Mach VOF for suspended drops
- 2025: VOF plus chemical kinetics for droplet combustion; Lin et al., MD of ultrasound-induced cavitation (nm boxes; covered in prior pass 6 as unusable)

Requested but absent from the index: Zein et al. 2010; Schnerr & Sauer 2001; Zwart et al. 2004; "Effects of raindrop aerobreakup history on high-speed impact damage predictions" (2026); "Benchmarks" collection.

---

---

BibTeX: see `refs.bib` (93 entries).
