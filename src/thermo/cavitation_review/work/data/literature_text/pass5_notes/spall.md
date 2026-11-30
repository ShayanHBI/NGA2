# Liquid spall / pulsed-tension literature notes

Conventions: page numbers are journal pages (Huneault: arXiv preprint pages, journal version not in hand). [D] = number I derived and checked numerically; [I] = my inference or a value read off a figure. Everything else is quoted from the paper.

### Bogach & Utkin 2000 (J. Appl. Mech. Tech. Phys. 41:752)
**What it is:** planar spall of water at 20 °C over a wide range of compression amplitude, with a CNT interpretation.

**Loading (p. 753, Fig. 1)**
- Al striker 0.2–0.4 mm thick, Ø60 mm, launched by an explosive thrower to 200–600 m/s. It hits the acrylic (PMMA) bottom of a dish (the "screen", 2 mm thick); then a water layer of thickness h_w; then a 7 µm Al foil; then air.
- Loading was varied through the charge size, striker thickness and h_w.
- Test 8 is different: plane-wave generator through a steel screen (p. 754).
- Per-test striker velocities are not given. The pulse reaching the free surface was triangular, checked by a foil placed inside the water (test 1, 8 mm from the screen; Fig. 2a curve 1).
- 1D geometry; no lateral release during the record.

**Water**
- Distilled, 20 °C initial, except test 3: fresh tap water (p. 753). No degassing is mentioned.

**Diagnostic**
- VISAR on the Al foil: interferometer constant 80.8 m/s, error ±2 m/s, time resolution ≈5 ns (p. 753).
- Measured quantity: free-surface velocity W(t). Velocity doubling was checked (profiles 1 vs 2), so the foil does not separate from the water.

**Reduction (p. 753)**
- P_s = 0.5 ρ0 c0 ΔW, with ΔW = W0 − W_m. W_m is the minimum before the spall pulse; ρ0, c0 are at 20 °C and 10^5 Pa.
- ε̇ = (dW/dt)/(2c0), taken on the unloading part.
- No nonlinear correction is applied.
- [D] The tabulated values match ρ0c0 = 1.50×10^6 kg m⁻² s⁻¹ exactly (e.g. 0.75×56 = 42.0).
- [D] P0 is also the acoustic value ρ0c0W0/2 (test 8: 1.5×10^6 × 701.5 = 1052 MPa). With the Woolfolk universal liquid Hugoniot, the true shock pressures are ≈400 (tests 2, 3), 171 (5), 565 (6), 608 (7) and ≈2070 MPa (test 8). Use W0, not P0, to set up a simulation.

**Table 1 (p. 753)**

| Test | h_w (mm) | P0 (MPa) | W0 (m/s) | ΔW (m/s) | P_s (MPa) | ε̇ (10^4 s⁻¹) |
|---|---|---|---|---|---|---|
| 1 | 8 | 310 | 206 (in-situ foil) | — | — | 9 |
| 2 | 8 | 310 | 413 | 56±2 | 42.0±1.5 | 9 |
| 3 (tap water) | 8 | 300 | 403 | 55±2 | 41.0±1.5 | 5 |
| 4 | 8 | 40 | 52 | >50 | >38 | 2.7 |
| 5 | 8 | 150 | 200 | 62±5 | 46.0±4.0 | 5 |
| 6 | 2 | 406 | 542 | 59±2 | 44.0±1.5 | 14 |
| 7 | 4 | 430 | 574 | 52±2 | 39.0±1.5 | 10 |
| 8 | 8 | 1050 | 1403 | 30±2 | 22.5±2.0 | 2 |

- Test 4 is a lower bound: the minimum is cut off by a second shock from the steel attenuator (p. 754).
- Abstract: "as the compression-pulse amplitude increases from 150 to 1050 MPa, the strength of water decreases from 46 to 22 MPa"; "the deformation rate was found to have little effect on the strength."

**Profile features (p. 754)**
- The spall-pulse front is "very steep", meaning porosity grows fast after onset.
- No ring-down oscillations in the spall plate, because the cavitation region grows toward the free surface.
- Spall-pulse amplitude ≈ the maximum velocity. In test 3 it exceeds it, beyond the error; attributed to motion of the cavitation-region boundary.

**Thermodynamic path (p. 755, Fig. 3)**
- Hugoniot up to P0, then isentropic release to the measured tension (states at roughly 20–30 °C) [I, read from Fig. 3].
- Test 8's average residual temperature is only ≈10 °C above test 4's (p. 756).

**Heterogeneous viscous model (p. 755)**
- Eq. 1: V̇_p = 4Nπ R² Ṙ = −3V_p P/(4η).
- The spall minimum forms when V̇_p ≥ γε̇, with γ ~ 1 (Utkin 1997 [26]).
- With N ~ 10^3–10^4 cm⁻³ and R0 = 1.5 µm (Kedrinskii) they claim V̇_p ~ 10^5 s⁻¹. [D] I get only ≈4×10^3 s⁻¹ at |P| = 40 MPa, N = 10^4 cm⁻³, η = 1 mPa s.
- The model gives P_s ∝ √ε̇ (Fig. 4 curve 1), which contradicts the data.
- They argue that ~0.5 µs of precompression collapses the pores, so homogeneous nucleation dominates. Support: tap water = distilled water.

**Homogeneous-nucleation model (p. 756)**
- Eq. 2: J = N0 (σ/η) √(σ/kT) exp(−16πσ³/(3P_s² kT)), with R_c = 2σ/P_s.
- Zel'dovich obtained ≈200 MPa for water.
- Eq. 3: V̇_p = (4/3)πR_c³J + ∫0^t 4πR²Ṙ J dt ≈ (4/3)πR³J.
- Eq. 4: Ṙ = −(PR + 2σ)/η. Integration starts at R_c + ΔR, with ΔR = √(3kT/(8πσ)).
- For R ~ 10 nm the surface tension falls linearly with R, giving an exponential rise of J. With σ reduced threefold, J ~ 1?×10^? m⁻³ s⁻¹ (exponent illegible in the scan); the initial porosity rate is still only ~10 s⁻¹, but a minimum still forms because V̇_p grows.
- Eq. 5: P_s ≈ A/√ln(B/ε̇). Lower bound B ~ 10^15 s⁻¹. Curve 2 of Fig. 4 is drawn for A = 110 MPa, B = 10^16 s⁻¹.
- [D] A = 110 MPa, B = 10^16 s⁻¹ gives only 21–22 MPa for ε̇ = 2×10^4–1.4×10^5 s⁻¹. The plotted curve (≈38→44 MPa) fits instead A ≈ 112 MPa, B ≈ 1×10^8 s⁻¹. The printed B is inconsistent with the figure.

**Amplitude effect (pp. 756–757, Fig. 5)**
- The temperature rise cannot explain test 8: A would need a 40 % drop, but temperature gives ≈10 %.
- Proposed explanation: hot spots from collapsing pores (micron pores can reach ~1000 °C; the hot region grows as √t). Test 8 is consistent if the hot regions are ≈60 °C above the mean.
- Fig. 5 is a linear fit of P_s decreasing with P0. For small P0 the tension cannot exceed P0 (dotted line Ps = P0). This explains Marston & Urgen's low values (filled points).

### Sosikov, Utkin & Fortov 2008 (JETP 106:905)
**What it is:** the same group's technique applied to water at 0.7 °C.

**Loading (pp. 906–907, Fig. 2, Table 2)**
- Conical plane-wave generator gives ≈4 GPa in a damper. A free run of 2 or 4 mm launches the flyer plate (0.2 or 0.4 mm). The flyer material is not stated.
- Flyer → PMMA spacer → water sample 8 mm (all tests) in a watertight cell in a water–ice bath → Al foil → air.
- Held 1 h to stabilise at 0.7 °C.
- Table 2:
  - free run (mm): 2, 2, 4, 2, 2
  - flyer (mm): 0.2, 0.2, 0.2, 0.4, 0.4
  - sample (mm): 8 for all five tests
- Flyer velocities are not given.

**Diagnostic and reduction**
- VISAR (p. 906).
- Eq. 3: P_s = ρ0 c0 (W0 − W_m)/2.
- Eq. 4: ε̇ = |dW/dt|/(2c0), with the slope taken between the arrivals of the shock and the spall-pulse front (p. 907).
- Repeatability ≈10 % (p. 908).

**Profiles (Figs. 3–4, p. 907)**
- [I] W0 ≈ 430, 420, 305 m/s (tests 1–3).
- [I] Fig. 4 compares an in-situ foil record (No. 4, ≈113 m/s peak) with a free-surface record (No. 5, ≈228 m/s) for the same assembly. Velocity doubling holds. The triangular pulse extrapolates to zero at ≈2.2 µs after arrival.
- Spall-pulse rise time ≈30 ns (p. 907).
- "Void growth rate is estimated at 5×10^6 s⁻¹ [11], which is higher than the strain rate ... by at least two orders of magnitude."
- Test 1 spall-pulse velocity exceeds the incident maximum; attributed to compression waves from collapsing voids.

**Result (abstract; p. 908, Fig. 5)**
- P_s rises from 20 to 50 MPa as ε̇ goes from 1.8×10^4 to 5.2×10^4 s⁻¹ at 0.7 °C, versus a nearly flat ≈38–44 MPa at 20 °C (open symbols = Bogach & Utkin data).
- [I] Points read from Fig. 5. The axis is linear 0.01–0.15 µs⁻¹; its inner tick labels are misplaced, and this reading is calibrated on the abstract's end points.
  - 0.7 °C: (0.018 µs⁻¹, 21), (0.044, 35), (0.048, 39), (0.053, 49 MPa).
  - Unexplained off-trend pair at ε̇ ≈ 0.10 µs⁻¹ with no error bars: closed ≈27 MPa, open ≈24 MPa. Probably high-amplitude shots (cf. Bogach test 8); not discussed in the text.
- The 0.7 °C curve cannot be described by Eq. 1, P_s ≈ A/√ln(B/ε̇), nor by Eq. 2 (Utkin et al. 2003 viscosity-relaxation form): P_s = A/√ln(B exp(−αε̇+β/ε̇)/ε̇), with α ~ τ, β ~ 1/τ (glycerol fit: A = 970 MPa, B = 10^15 s⁻¹, β = 5 µs⁻¹, α = 0). Eq. 2 "predicts a steeper increase".
- Proposed cause: ε̇ dependence of surface tension through the size of the voids (p. 908).

**Other content**
- Eq. 1 constants for 20 °C fits (p. 906):

  | Liquid | A (MPa) | B (s⁻¹) |
  |---|---|---|
  | hexane | 85 | 10^13 |
  | ethanol | 41 | 10^11 |
  | water | 110 | 10^16 |

  [D] Same inconsistency as Bogach: the drawn water curve needs B ~ 10^8 s⁻¹.
- Table 1 (p. 905): water tensile strengths by method.

  | Method | T (°C) | P_s (MPa) |
  |---|---|---|
  | Berthelot | 40 | 16 |
  | Berthelot | 53 | 18.5 |
  | centrifuge (Briggs) | 10 | 27.7 |
  | shock waves [Bogach] | 25 | 40 |
  | acoustic | 30 | 21 |
  | inclusions (Zheng) | 40–47 | 140 |

- States reached (Fig. 6, p. 908): the isentrope from the Hugoniot point crosses the extrapolated ice-I melting curve at negative pressure ("double metastable"). Residual temperature ≈1.5 °C (Fig. 6 shows ≈2 °C). The thermal-expansion coefficient α < 0 below 4 °C.

### Kuksin, Norman, Pisarev, Stegailov & Yanilkin 2010 (Phys. Rev. B 82:174101)
**What it is:** theory plus molecular dynamics (MD) of homogeneous spall in a Lennard-Jones (LJ) liquid scaled to hexane (ε/k_B = 413 K, σ = 5.909 Å; p. 174101-2). There is no water parameterisation; the only water-relevant number is a temperature estimate (below).

**Direct MD (p. 174101-2, Fig. 2)**
- Constant ε̇ = V̇/V0; spall = the stress maximum, reached when the void-volume rate equals ε̇.
- P_sp is flat for ε̇ > 3×10^8 s⁻¹ (kinetic limit ≈ spinodal).
- Required system size scales as ε̇^−3: the void spacing scales as 1/ε̇.

**Nucleation (p. 174101-4, Eqs. 1–2)**
- Eq. 1: J = J0 exp(−W/k_BT), with W = 16πγ³/(3(P−P′)²).
- Eq. 2: classical J0 = ρ_l (2ρ_lγ/(2η(P′−P))) √(k_BTγ), which gives J0 ~ 1 in reduced units.
- The MD lifetime method gives J = 1/(⟨t⟩V), with exponential survival (Fig. 3).
- CNT with flat-interface γ underestimates J "by many orders of magnitude".
- The fit needs J0 = 3×10^5 (reduced units) and a radius-dependent γ (Tolman: γ/γ∞ = 1/(1+2δ/r); δ* ≈ 0.25 at T* = 0.5–0.7, ≈0.1 at T* = 0.8).

**Growth (p. 174101-6, Eqs. 5–6)**
- Rayleigh–Plesset (Eq. 5) reproduces MD void growth from R(0) = R_cr.
- Asymptotically linear growth: R ≈ √(−2P/3ρ)·t, nearly linear by t ≳ 50τ.
- The viscous law (Eq. 6, R = R0 exp[−Pt/(4η)]) has the "wrong asymptotics" and is inapplicable.

**NAG ("nucleation-and-growth") model (p. 174101-7)**
- V_cav(t) = ∫0^t v_cav(t−τ) ṅ(τ) dτ, with v_cav = (4/3)πR³ and ṅ = J[P(τ)]V.
- Spall when (1/V0) dV_cav/dt (t_sp) = ε̇.
- P(t) = P[ρ0/(1+ε̇t), T], isothermal.
- Neglecting growth (R = R_cr) overestimates P_s by ~20 %.
- At the spall moment there are a few large early voids plus many small ones. The large ones hold most of the volume (Fig. 8b, ε̇ = 3×10^8 s⁻¹).

**Analytic rate law (p. 174101-8)**
- Linear ramp P = −K_Tρ0ε̇t; voids grow at constant Ṙ = μ0; voids that matter nucleate in a window around t_m = αt_sp, of width δt_sp.
- Number of voids: N = J(t_m)V0Δt ∝ exp[−b²/P²(t_m)]·δt_sp.
- Volume rate: V̇_cav/V0 = N·4π[μ0(1−α)t_sp]²μ0 ∝ t_sp³ exp[−b²/P²].
- With ε̇t_sp ≈ const: exp[−b²/P²(t_m)] = (ε̇/B)^4.
- Result: P_sp = (t_sp/t_m)·b/(2√ln(B/ε̇)). Fit: b = 115 MPa, B = 2.1×10^11 s⁻¹, with b² ≈ 16πγ³/(3k_BT).
- MD at 292 K gives √(16πγ³/3k_BT) = 96 MPa. Dominant voids form at t_m ~ 0.8 t_sp.
- [D] b/(2√ln(B/ε̇)) without the t_sp/t_m factor reproduces Fig. 8a curve 1 (14.0 MPa at 10^4 s⁻¹, 22.5 MPa at 3×10^8 s⁻¹). With the 1/0.8 factor the curve would be 25 % higher.
- "A several percent increase in stress leads to a several orders of magnitude increase in the nucleation rate. Thus an order of magnitude change in strain rate changes spall strength just by several percent."

**Energy criterion (Eq. 7)**
- P_sp = (6ρ²c_s³γε̇)^{1/3} (Grady) is "several times lower" than experiment. They state it applies only when enough pre-existing centres exist.

**Experimental comparison**
- Hexane data from Utkin et al. 2003, ≈13–16 MPa at 10^4–10^5 s⁻¹ (Fig. 8a), agree with NAG.

### Grady 1988 (J. Mech. Phys. Solids 36:353)
**What it is:** an energy/horizon spall theory. §6 (pp. 372–377) covers liquids.

**Assumptions and equations**
- Kinematics (Eq. 29): P = ρc0²ε̇t.
- Horizon (Eq. 30): s ≤ 2c0t.
- Energy (Eq. 31): P²/(2ρc0²) + ρε̇²s²/120 ≥ 6γ/s + ηε̇. Here s is the fragment size, γ the surface energy, η the shear viscosity, and the void strain at failure is taken as ε_c ~ 1.
- The mechanism is assumed to be spherical void cavitation in a Newtonian liquid. "Energy-limited" means equality, i.e. ample nucleation sites (p. 373).

**Spall strength**
- Eq. 32: P_s³ − 2ηρc0²ε̇P_s − 6ρ²c0³γε̇ = 0.
- Eq. 33, transition rate: ε̇_t = (9/2)ργ²/η³. For mercury: 5×10^12 s⁻¹ (p. 374).
- Surface-energy limit:
  - Eq. 34: P_s = (6ρ²c0³γε̇)^{1/3}
  - Eq. 35: t_s = (1/c0)(6γ/(ρε̇²))^{1/3}
  - Eq. 36: s = (48γ/(ρε̇²))^{1/3}
- Viscous limit:
  - Eq. 37: P_s = (2ηρc0²ε̇)^{1/2}
  - Eq. 38: t_s = (2η/(ρc0²ε̇))^{1/2}
  - Eq. 39: s = (8η/(ρε̇))^{1/2}

**Table 4 (p. 375), water**
- ρ = 1000 kg/m³, c0 = 1450 m/s, γ = 0.07 J/m².
- P_s(exp) = 1–1.7 MPa (Bull 1956; Couzens & Trevena 1969, bullet-piston).
- P_s(thy) = 0.23–1.1 MPa for ε̇ = 10–10^3 s⁻¹. "Calculated spall strengths for water are about a factor of three smaller than the reported data."
- Fisher 1948 (nucleation theory) gives 0.13 GPa for water.
- [D] Eq. 34 for water gives 2.4 MPa at 10^4 s⁻¹ and 5.1 MPa at 10^5 s⁻¹. That is 8–17× below the 39–46 MPa plate-impact values, so plate-impact water spall is not energy-limited.

**Rate dependence and other effects**
- P_s ∝ ε̇^{1/3} (surface-energy limit) or ε̇^{1/2} (viscous limit).
- Glycerol (ρ = 1260, c0 = 1900, γ = 0.064, η = 1.5 Pa s) has ε̇_t ≈ 7 s⁻¹. Erlich's data near 10^5 s⁻¹ fall in the viscous regime (Fig. 11, p. 376).
- Bull's lower-rate point is ~5× above the prediction: "Possibly, at these lower strain rates, spall in liquids becomes flaw limited" (p. 377).
- Liquids turn solid-like for ε̇ ~ B0/η (p. 377).
- Shock heating lowers spall strength: tin falls from 0.6–0.8 GPa to ≈0.05 GPa after melt on release (Fig. 12, pp. 378–379).

### Huneault & Higgins 2019 (J. Appl. Phys. 125:245903; arXiv:1906.00310)
**What it actually is:** an original plate-impact experimental study of three silicone (PDMS) oils. It is not a review of liquid spall data. It does contain a small literature table (Table IV, p. 10) and model comparisons.

**Liquids (Tables I–II, p. 3)**

| Oil | η (Pa s) | ρ0 (kg/m³) | c0 (m/s) | σ (N/m) | K (GPa) | Notes |
|---|---|---|---|---|---|---|
| 0.5 St | 4.80×10⁻² | 960 | 1004 | 2.08×10⁻² | 0.97 | shear thinning from 2×10² s⁻¹ |
| 10 St | 0.971 | 971 | 1004 | 2.12×10⁻² | 0.98 | shear thinning from 2×10³ s⁻¹ |
| 300 St | 29.3 | 976 | 1004 | 2.13×10⁻² | 0.98 | |

- Degassed under vacuum (≈100 Pa) "until free bubbles no longer appeared" (p. 3).

**Loading (p. 3, Fig. 2)**
- 64 mm single-stage gas gun; PMMA or Al-6061 flyer on a sabot.
- Target: 3 mm polycarbonate driver plate → liquid in an Al ring → 51 µm aluminised Mylar free surface (acoustic transit ≈30 ns) → sealed air gap.
- Chamber at 200 Pa He; the capsule at 1 atm.
- The shock is unsupported on arrival (p. 4).

**Diagnostic and reduction**
- PDV on the Mylar: ±2 m/s, ≈10 ns resolution (p. 3).
- Eq. 1: P_s = ½ρ0c0Δu_fs, with Δu_fs = u_max − u_min.
- Eq. 2: ε̇ = −u̇_fs/(2c0), a linear fit to the pull-back (p. 5).
- Eq. 3: u_p ≈ u_max/2. Eq. 4: P_h = ρ0U_s u_p. Eq. 5: Woolfolk universal Hugoniot, U_s = 1.37c0 − 0.37c0 exp(−2u_p/c0) + 1.62u_p.

**Table III (p. 7): full shot list (21 shots)**
- Columns: w_l (liquid) 9–17 mm; flyer Al 4.1–6.3 mm or PMMA 1.6 mm; v_i 120–628 m/s; u_max 191–842 m/s; P_h 114–767 MPa; Δu_fs 39–57 m/s; ε̇ (0.6–4.5)×10^4 s⁻¹; P_s 19–27 MPa.
- Example: shot 1, 0.5 St, w_l = 13 mm, Al 4.8 mm at 124 m/s → u_max = 203, P_h = 120 MPa, Δu = 54, ε̇ = 1.1×10^4, P_s = 26.
- Mean P_s: 22.7 (0.5 St), 22.6 (10 St), 22.8 MPa (300 St) (p. 6).
- [D] Eq. 1 reproduces the table (0.5×960×1004×54 = 26.0 MPa).

**Findings**
- No dependence of P_s on ε̇ (Fig. 7), on P_h up to ≈770 MPa (Fig. 8), or on viscosity over 2.8 decades (Fig. 9).
- Homogeneous model: Eq. 6, J = (N0σ/η)(σ/kT)^{1/2} exp(−16πσ³/(3P²kT)) (from Bogach & Utkin). Eq. 7: P_s ≈ A/[ln(B/ε̇)]^{1/2}, with A = 1.24×10^8 Pa, B = 1.00×10^17 s⁻¹ (Fig. 7). Eq. 6 is evaluated at J = 1 m⁻³ s⁻¹ (Fig. 9). [D] A, B give 22.7–23.3 MPa over 10^4–4.5×10^4 s⁻¹, consistent with the data.
- Heterogeneous model: Eq. 8 (Rayleigh–Plesset); Eq. 9, Ṙ/R = P/(4η); Eq. 10, V̇_b = πR³P/η. Grady Eqs. 11–13: ε̇_t = 1.7×10^4, 2.2, 7.9×10⁻⁵ s⁻¹ for the three oils; the viscous limit gives P_s ∝ (ηε̇)^{1/2}, which is not observed.
- Spall forms when the damage rate exceeds the strain rate: V̇_v > 4ε̇/ρ0 (Antoun et al. 2003; p. 6).

**Table IV (p. 10), water**
- Bullet-piston 0.9–1.5 MPa (Couzens & Trevena 1969) and 1.8 MPa (Bull 1956).
- Plate impact 32 MPa (their ref. 21, Huneault et al. 2018 AIP Conf. Proc.) and 22.5–46.0 MPa (Bogach & Utkin).
- Glycerol: bullet-piston 6.3; plate impact 22–24 (Erlich) and 57–142 MPa (Utkin et al. 2003).

**Interpretation**
- The order-of-magnitude rise from bullet-piston (10² s⁻¹) to plate impact (10⁴ s⁻¹) suggests a change from heterogeneous to homogeneous cavitation (pp. 9–10).
- [I] The conclusion sentence states the direction backwards ("homogeneous to heterogeneous ... as the strain rate is increased").
- Later bubbly-spray and spall-layer stages (tens of µs to ms) "should be expected to be influenced by heterogeneities ... regardless of the strain rate at the onset of cavitation" (p. 10).

### Kedrinskii 2005 (Hydrodynamics of Explosion, Springer; Ch. 6 pp. 223–267, §7.2 pp. 300–313)
**What I read:** Ch. 6 §§6.1–6.2.4 and §§7.2.2.3–7.2.3 only.

**Nuclei spectrum (§6.1.1, pp. 224–229)**
- Even purified water contains micro-inhomogeneities (gas microbubbles, solid particles, combinations).
- Light scattering on distilled water gives R ≈ 1.5±0.2 µm, nearly monodisperse (p. 227).
- Malvern sizing: distribution maximum ≈4 µm in fresh water and 0.85 µm in water settled 10–12 h.
- Eq. 6.1: N_i = N0 (V_i/V*)²/(1+(V_i/V*)^4). With R* = 0.85 µm and the tail fitted to the Hammitt/Strasberg data for R ≥ 3 µm, the total N ≈ 1.5×10^5 cm⁻³. This is consistent with 10^5–10^6 cm⁻³ from diffraction-spot tracks (pp. 227–228).
- Table 6.1 (p. 229):

  | Source | R0 | N0 (cm⁻³) | k0 |
  |---|---|---|---|
  | Strasberg | 6–22 µm | ≤1 | (2–6)×10⁻¹⁰ |
  | Gavrilov | 50–0.5 µm | ≤1 | 10⁻⁸–10⁻¹² |
  | Hammitt | 3 µm | ≈100 | |
  | Besov et al. 1984 | 1.5 µm | 10^3–10^4 | <10⁻⁶ |
  | Kedrinskii 1989 | spectrum | 10^5–10^6 | |

- The shock-tube scattering experiment shows the nuclei are free gas microbubbles: they shrink in the shock (6–7 MPa, 3 µs pulses) and grow synchronously to 4–5 µm in the rarefaction (p. 229).
- §7.2.2.3 (p. 307): k0 ≈ 10⁻¹² for distilled water; 10⁻¹²–10⁻¹⁰ for tap water settled 7–12 h; 10⁻⁹–10⁻⁸ after 1 h of settling. R0 ≈ 5×10⁻⁵ cm with stabilised gas content; 5×10⁻³ cm in fresh tap water.

**Growth time and activation threshold (§6.1.2, pp. 231–233)**
- Eq. 6.2 is the first integral of the Rayleigh equation: V̇²/V^{1/3} = 6ηF(V,V0,p). Here V = (R/R_v)³, R_v is the visible radius (100 µm), η = p0/(ρ0c0²), τ = tc0/R_v, We = 2σ/(p0R_v).
- Time to visible size: τ_v ≈ 3/√(6η|p|) for R0 ≪ R_v.
  - [D] Dimensionally t_v = R_v/√(2|p∞|/(3ρ0)), i.e. inertial (Rayleigh) asymptotic growth, independent of R0.
- Strong tension makes the whole spectrum visible almost simultaneously: 10–100 µm nuclei all visible by ≈12 µs at p = −1 (normalised), with little change at p = −10.
- Weak tension (p = −0.1): 50 µm nuclei visible in 12.5 µs, 5 µm in >47.5 µs. Nuclei of 4.3 µm "are a kind of threshold" (infinite growth time). This is a Blake-type activation cut-off on the spectrum.
- "Avalanche" nucleus multiplication is rejected for single rarefaction pulses (p. 230). The proposed mechanism has a fixed spectrum of 10⁻⁷–10⁻³ cm and N = 10^5–10^6 cm⁻³, plus delayed visibility.

**Two-phase pk model (§6.1.3, pp. 233–234)**
- Eq. 6.3: Δp − c0⁻²p_tt = −ρ0k0 k_tt.
- Eq. 6.4: k_tt = (3k^{1/3}/(ρ0R0²))(p0k^{−γ} − p) + k_t²/(6k). The variable k is the gas–vapour volume fraction; [I] k is normalised by k0, since k = (R/R0)³.
- Neglecting gas pressure and inertia: k_tt ≈ −3k^{1/3}p/(ρ0R0²). This leads to the Helmholtz-type equation Δp ≈ p (Eq. 6.5) in a stretched coordinate, with α = √(3k0)/R0.

**Dynamic strength (§6.1.4, pp. 234–235, Fig. 6.8)**
- The rise time Δt* of the tension front controls the attainable tension. During Δt*, k rises by orders of magnitude.
- Underwater explosion, 1.2 g charge at 5 cm: p_min ≈ −17 MPa versus −100 MPa one-phase for Δt* = 0.1 µs; ≈ −3 MPa for Δt* = 1 µs.
- Fig. 6.8b: experiment matches R0 = 5 µm, k0 = 10⁻¹¹, Δt* = 5 µs.

**Relaxation of tension in a vertically accelerated tube (§6.1.5, pp. 236–238)**
- Experiment with Hansson & Mørch (DTU): a tube impacted downward; a cavitation zone forms at the bottom and can become a vapour layer that detaches the column (Fig. 6.9, qualitative only).
- Boundary condition: ∂p/∂z = −ρ0a(t) at z = 0, with a half-space of liquid.
- Eq. 6.6: p = −ρ0|a| exp(−αk^{1/6}z)/(αk^{1/6}). Eq. 6.7: d/dt(k^{−1/6}dk/dt) = 3a(t)/(αR0²).
- Exponential pulse a = a_max e^{−t/t*}:
  - Eq. 6.8: k^{5/6} = 1 + (5t*a_max/(2αR0²))[t − t*(1−e^{−t/t*})]
  - p/p_max ≈ (1/e)[2αR0²e/(5t*²a_max)]^{1/5}
  - e-fold relaxation time: t_cav ≈ 14.3(k0R0²a_max⁻²)^{1/4}
  - For k0 = 10⁻¹⁰, R0 = 1 µm, a_max = 5×10^7 cm/s² ("−30 MPa"), t* = 10 µs: the tension is 20× lower than the one-phase 1/e value, and t_cav < 0.1 µs.
  - [D] p_1ph = ρ0a/α = 28.9 MPa; t_cav = 0.064 µs; amplitude ratio 0.052 ≈ 1/19.
- Linear ramp a = a_max t/t*: ultimate tension p ≈ −ρ0(a_max²R0³/(3k0))^{2/5}t*^{−2/5}. This gives −3 MPa instead of −30 MPa for k0 = 10⁻¹¹, R0 = 0.5 µm, t* = 1 µs.
  - [D] From Eqs. 6.6–6.7 I get the same law with a factor (12/5)^{1/5} = 1.19.
  - [D] With k0 = (4π/3)NR0³ it becomes p ≈ −1.19ρ0(a_max²/(4πN))^{2/5}t*^{−2/5}: R0 drops out and only the nucleus count N matters. a_max = 5×10^5 m/s² gives −4.0 MPa (−4.8 with the factor).
- The full model with gas heat transfer (Nigmatullin Nu correlation), for a "shock rarefaction tube" with k0 = 10⁻⁴, R0 = 50 µm: the wave splits into a frozen-sound-speed precursor and an equilibrium-speed oscillating main wave (Fig. 6.10).

**Late stages (§6.1.6–6.1.8, pp. 238–249)**
- Short relaxation times justify the instantaneous-relaxation two-phase model (Chernobaev): tension vanishes behind the rarefaction front and the zone grows by inertia (p. 239).
- X-ray of piston-driven shock tube, 5–30 MPa, tens of µs, Ø30 mm column (p. 242).
  - Mean density: ρ̄ = ρ0(1+ε̇t)⁻¹ (Eq. 6.9), so the time to bulk-density foam is t* ≈ 1/ε̇.
  - ε̇ ≈ 1330 s⁻¹ → ≈700 µs; ε̇ ≈ 500 s⁻¹ → ≈2000 µs (p. 245).
- Frozen mass velocities (§6.1.7): SW 11.4±0.6 MPa, 70 µs. Trace velocities stay constant for 0.6–0.8 ms and match the instantaneous-relaxation model (N = 10^4 cm⁻³, R = 1 µm): u(ξ) = (2p_fr/ρ0c0)f(2ξ−x0), ε̇ = ∂u/∂ξ, 1/ρ̄ = (1/ρ0)[1+ε̇(t−ξ/c0)] (p. 248).
- Typical times (p. 249): tension relaxation ~µs; dense cluster ~tens of µs; foam ~hundreds of µs; fragments ~ms. Minimum fracture energy 0.15±0.03 J/cm²; 0.4 J/g specific (p. 248).

**Spall in a liquid layer (§6.2.3, pp. 262–264)**
- 1 cm water layer, membrane-driven 50 atm (5 MPa), ≈1 µs pulse, k0 = 10⁻⁷, R0 = 1.5 µm.
- Tension is practically relaxed in the right half by 14.7 µs (to <5 %). After that the "frozen" velocity model agrees with the bubbly (Iordansky–Kogarko–van Wijngaarden) model until ≈45 µs (k ≈ 20 %).
- Two foamy spall zones form by 255–380 µs. The spall series is set by the oscillating rarefaction-wave structure (Figs. 6.30–6.33).
- Drop version (§6.2.2): membrane 0→10 m/s in 1 µs, 15 MPa, R0 = 1.5 µm, k0 = 10⁻⁶. Tension is almost fully relaxed by 14 µs (p. 261).

**Cavitation thresholds versus pulse duration (§6.2.4, pp. 264–267)**
- Distilled water, free-surface (capacitance) technique:
  - pre-threshold 2.9 MPa
  - threshold 3.4 MPa
  - cavitation 5.9 MPa
- Gas content φ = U/c ≈ 10⁻⁴–10⁻³ at threshold.
- Table 6.2 (shock-wave duration in µs → threshold in MPa):

  | Duration (µs) | Threshold (MPa) |
  |---|---|
  | 2.9 | 6.5 |
  | 3.2 | 5.25 |
  | 4 | 3.4 |
  | 4.5 | 3.1 |
  | 4.8 | 2.7 |
  | 6 | 1.8 |

- Fitted by the incubation-time criterion (Eq. 6.11): (1/τ)∫_{t−τ}^{t} sign(σ)|σ/σc|^α dt′ < 1. Parameters: σc = 2σ_w/r = 0.1 MPa (r = 1.5 µm), α = 0.4–0.5 (best α = 0.5, τ = 19 µs); pulse σ(t) = −P_A sin(πt/T)e^{−t/T1}, T1 = 2.85 µs (Eq. 6.12).

**Explosion near the free surface (§7.2.3, pp. 310–312)**
- k0 = 10⁻¹¹, R0 = 5×10⁻⁵ cm. A front steepness of 1 µs cuts the attainable tension by two orders of magnitude, while k(t) is "not so much affected".
- The medium holds hundreds of atm only for ≈0.1 µs (Fig. 7.9).
- "a real liquid subject to instantaneous tension of 100 atm preserved the pressure only over 0.2 µs" (p. 311).

**Caveats**
- [I] The chapter's reference list is mis-numbered relative to the in-text citations, so cite by book page.

## Relevance to the model

### (a) 1D validation cases

**1. Planar spall of water at 20 °C: Bogach & Utkin 2000 (primary case)**
- Geometry: Al flyer (0.2–0.4 mm) → PMMA 2 mm → water h_w = 2/4/8 mm → free surface. The 7 µm foil can be ignored.
- No per-test flyer velocity is given. Fit the flyer velocity and thickness so the simulated W0 and the pre-spall unloading slope (ε̇ = Ẇ/2c0) match Table 1, then predict the rest.
- Compare the full W(t):
  - W_m, hence ΔW and the inferred P_s, processed with the same acoustic formula (ρ0c0 = 1.5×10^6)
  - arrival time of the spall pulse
  - rise time of the spall pulse (VISAR resolution 5 ns)
  - spall-pulse amplitude relative to W0 (≈W0; overshoots in test 3)
- Range covered: ε̇ = 2×10^4–1.4×10^5 s⁻¹ (rate dependence; tests 5, 3, 2, 7, 6) and W0 = 52–1403 m/s (amplitude dependence; tests 4, 5, 2, 8).
- Test 8 needs a ≈2 GPa Hugoniot state [D] and a steel-screen plane-wave drive. It is the hardest case and the one CNT with mean T fails on.

**2. Planar spall at 0.7 °C: Sosikov 2008**
- Same reduction, h = 8 mm. Rate dependence is strong: 21→49 MPa for ε̇ = 1.8→5.2×10^4 s⁻¹.
- [I] NASG cannot represent water's negative thermal expansion below 4 °C, so the release path (Fig. 6) will be wrong. Treat it as a stress test of p_cav(T) near 0 °C, not a first validation.
- Flyer velocities and material are unknown; fit from W0 (≈113–430 m/s) and the slope. The Fig. 4 in-situ/free-surface pair (tests 4/5) gives the input pulse directly: triangular, ≈2.2 µs to zero.

**3. Silicone-oil spall: Huneault & Higgins 2019 (secondary; needs a PDMS EOS)**
- The most completely specified 1D data set: flyer material, thickness and velocity, driver, and liquid thickness per shot (Table III). Compare u_max, Δu_fs and ε̇.
- It tests independence of P_s from ε̇, P_h and η, which is useful to confirm the relief model is not viscosity-controlled.
- Not water. Use it only if a PDMS NASG fit is made (ρ0 ≈ 960–976, c0 = 1004 m/s, σ ≈ 0.021 N/m).

**4. Accelerated column: Kedrinskii §6.1.5**
- 1D liquid half-space with ∂p/∂z = −ρ0a(t) at the bottom.
- Compare the maximum tension and its e-fold relaxation time against the closed forms: t_cav ≈ 14.3(k0R0²/a_max²)^{1/4}; the ramp law p ≈ −ρ0(a²R0³/3k0)^{2/5}t*^{−2/5}; and the "−30 → −3 MPa" and "20×" examples.
- These are model-to-model checks with heterogeneous, inertia-limited nuclei. The DTU experiment is only qualitative (Fig. 6.9).

**5. Shock tube / free surface at MPa level: Kedrinskii §§6.1.6–6.2.4**
- Late-stage checks:
  - density ρ̄ = ρ0/(1+ε̇t)
  - foam time ≈1/ε̇ (700 µs at 1330 s⁻¹)
  - velocity field frozen for 0.6–0.8 ms after a 11.4 MPa, 70 µs shock
- Threshold-versus-duration data (Table 6.2) for low-amplitude, heterogeneous activation in distilled water.

### (b) Activation statistics (part 1)
- **20 °C spall data:** P_s ≈ 39–46 MPa (a lower bound of the true tension, since the acoustic formula is used) is almost rate-independent for ε̇ = 2×10^4–1.4×10^5 s⁻¹. Tap water equals distilled water.
  - At µs/mm scales after shock precompression, activation is not set by the pre-existing gas-nucleus population. Our λ = 1 threshold (−30 MPa) is too weak for these shots: λ > 1, or the ΔN integral over a spall-layer V·t, must give |p| ≈ 40–46 MPa.
- **Origin of the A/√ln(B/ε̇) law:** it is what an activation count gives when J ∝ exp(−b²/P²) and the requirement is ΔN = ∫J dV dt ~ O(1) at fixed ε̇t (Bogach Eq. 5; Kuksin p. 174101-8 derivation).
  - The ΔN form of part 1 should therefore reproduce the weak rate dependence automatically.
  - A quantitative check: the fitted constants (A ≈ 110–112 MPa; B from the figure ≈ 10^8 s⁻¹ [D], printed 10^16) against our J(p,T) prefactor.
  - Kuksin shows flat-γ CNT under-predicts J by orders of magnitude (Tolman δ, J0 = 3×10^5 reduced). That is the physical counterpart of a λ or prefactor correction.
- **Amplitude dependence (Bogach test 8, Fig. 5):** P_s halves (46 → 22.5 MPa) for a ~2 GPa shock while the mean residual temperature rises only ≈10 °C. CNT with the cell-mean T cannot give this; the authors need hot spots ≈60 °C above the mean.
  - [I] Our p_cav(T) with mean T will over-predict P_s for strong shocks. Either a shock-history term or a hot-spot temperature would be needed. This is a model limitation to report, not to patch.
  - Huneault sees no P_h effect in PDMS up to 0.77 GPa.
- **0.7 °C (Sosikov):** strong rate dependence that steady CNT forms (Eqs. 1–2) cannot fit. A steady J(p,T) activation model will fail there. Flag as outside scope or as a test of a T-dependent σ.
- **Heterogeneous counts (Kedrinskii):**
  - Nuclei density 10^5–10^6 cm⁻³ (spectrum Eq. 6.1, R* ≈ 0.85 µm); 10^3–10^4 cm⁻³ at R ≈ 1.5 µm (Besov); k0 ≈ 10⁻¹² (distilled) to 10⁻⁸ (fresh tap).
  - The Blake-like cut-off (4.3 µm nuclei never grow at p∞ = −0.01 MPa) gives a direct template for Δn_act(p_min): the number of nuclei whose critical tension lies below |p_min|.
  - Table 6.2 (1.8–6.5 MPa for 6–2.9 µs pulses) is a duration-dependent heterogeneous threshold. It should come out of ∫ over the pulse rather than a fixed p_cav; the incubation-time fit has τ = 19 µs, α = 0.5.
- **Grady:** energy-limited spall predicts only 2.4–5.1 MPa at 10^4–10^5 s⁻¹ [D], so water spall at these rates is nucleation-limited, not energy-limited.

### (c) Growth-limited relief (part 2)
- **Bound from the measured spall-pulse rise:** ≈30 ns at |p| ≈ 20–50 MPa (Sosikov p. 907); "very steep" with 5 ns VISAR (Bogach p. 754). [I] This bounds the local relief time from above.
  - With Stan's t90 = 0.353ρ^{1/2}K^{−1/3}|p|^{−1/6}n^{−1/3} (ρ = 1000, K = 2.2 GPa), t90 ≤ 30 ns needs n ≳ 4–5×10^6 cm⁻³ activated nuclei (|p| = 40/20 MPa); t90 = 10 ns needs ~10^8 cm⁻³ [D].
  - That is above the 10^5–10^6 cm⁻³ heterogeneous inventory, consistent with homogeneous activation supplying the nuclei in spall.
  - The relief zone is c0·t90 ≈ 45 µm thick, which is what part 3 must resolve.
- **Same scaling from a uniform growth argument:** N(4π/3)(Ut)³ = |p|/K with U = √(2|p|/3ρ) gives t = 0.76ρ^{1/2}K^{−1/3}|p|^{−1/6}N^{−1/3} [D], the same scaling as Stan with a prefactor 2.2× larger.
  - Kedrinskii's ramp law, rewritten with N, depends only on N and not on R0 [D]. Both support a relief rate set by inertial (Rayleigh asymptotic) growth and the activated count alone.
  - Kedrinskii's t_v = R_v/√(2|p|/3ρ0) [D] is the same inertial velocity.
- **Kuksin is the closest published analogue of parts 1+2 combined.**
  - Total void volume = ∫v(t−τ)J[P(τ)]V dτ with Rayleigh–Plesset growth; spall at V̇_cav/V0 = ε̇.
  - Growth lowers P_s by ~20 % relative to pure nucleation. Voids born at ≈0.8 t_sp dominate.
  - The viscous growth law is wrong (wrong asymptotics), so use inertial growth for water.
- **Relief criterion:** "spall minimum forms when V̇_p ≥ γε̇, γ ~ 1" (Bogach, after Utkin 1997), or V̇_v > 4ε̇/ρ0 (Huneault, after Antoun 2003). This is the condition our finite-rate relief must satisfy at the measured P_s; the pull-back depth is set by when porosity growth outruns ε̇.
- **No viscous control:** Huneault finds P_s independent of η over 0.05–29 Pa s, and Bogach's viscous-growth model gives P_s ∝ √ε̇, which is not observed. Relief is not viscosity-limited at these rates.
- **Heterogeneous, low-amplitude regime (Kedrinskii):** relaxation ≲0.1 µs for k0 = 10⁻¹⁰, R0 = 1 µm; tension capped at −3 MPa for a 1 µs ramp; "100 atm preserved only over 0.2 µs".
  - After relaxation, instantaneous-relaxation plus frozen-velocity models match X-ray data over ms. Growth-limited relief matters only on sub-µs scales; instantaneous relaxation is adequate afterward.

## Bibitems

```latex
\bibitem[Bogach and Utkin(2000)]{bogach2000}
A.~A. Bogach and A.~V. Utkin, Strength of water under pulsed loading, J. Appl. Mech. Tech. Phys. 41 (2000) 752--758. doi:10.1007/BF02466877.

\bibitem[Sosikov et~al.(2008)]{sosikov2008}
V.~A. Sosikov, A.~V. Utkin, V.~E. Fortov, Cavitation in water under tension near the freezing point, J. Exp. Theor. Phys. 106 (2008) 905--909. doi:10.1134/S1063776108050087.

\bibitem[Kuksin et~al.(2010)]{kuksin2010}
A.~Yu. Kuksin, G.~E. Norman, V.~V. Pisarev, V.~V. Stegailov, A.~V. Yanilkin, Theory and molecular dynamics modeling of spall fracture in liquids, Phys. Rev. B 82 (2010) 174101. doi:10.1103/PhysRevB.82.174101.

\bibitem[Grady(1988)]{grady1988}
D.~E. Grady, The spall strength of condensed matter, J. Mech. Phys. Solids 36 (1988) 353--384. doi:10.1016/0022-5096(88)90015-4.

\bibitem[Huneault and Higgins(2019)]{huneault2019}
J.~Huneault, A.~J. Higgins, Shock wave induced cavitation of silicone oils, J. Appl. Phys. 125 (2019) 245903. doi:10.1063/1.5093028. arXiv:1906.00310.

\bibitem[Kedrinskii(2005)]{kedrinskii2005}
V.~K. Kedrinskii, Hydrodynamics of Explosion: Experiments and Models, Springer, Berlin, 2005. ISBN 978-3-540-22481-5. doi:10.1007/b138067.
```

The Kedrinskii DOI is from memory and not in the extracted text; verify it before use.
