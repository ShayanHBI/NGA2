# Nuclei populations, Blake activation, growth-limited relief: literature notes

Legend: plain bullets = quoted/paraphrased from the source (page/eq./fig. given); [D] = derived and checked numerically (python, S = 0.072 N/m, ρ = 1000 kg/m³ unless stated); [I] = my inference.
Page numbers: journal/book pages. Exceptions: Khoo 2020 and Cai 2016 are accepted manuscripts, so their pages are manuscript pages (Khoo AAM pp. 1–21; Cai JPCL "Just Accepted" pp. 1–16).

---

### Brennen 2013 (Cavitation and Bubble Dynamics, CUP, ch. 1, pp. 1–28)

**Tensile strength, theory vs data**
- Frenkel estimate: liquids should withstand p_T ≈ −3×10⁹ to −3×10¹⁰ Pa. The real tensile strength is set by "weaknesses at points within the liquid", which are "ephemeral and difficult to quantify". There is a "dependence on the time of application of the tension" (pp. 5–6).
- Tension Δp = p_V − p. Small-tension Clausius–Clapeyron link: ΔT_C ≈ Δp_C·T/(Lρ_V) (eq. 1.2, p. 7). Example: 1 atm of tension ≈ 20 K of superheat at 373 K (p. 7).
- Homogeneous vs heterogeneous: heterogeneous nucleation on "sub-micron sized contaminant particles … would be hard to distinguish from homogeneous nucleation" (p. 8). Micron-sized air microbubbles "seem to persist almost indefinitely and are almost impossible to remove completely" (p. 8). Cosmic radiation is another trigger (p. 8).
- CNT (§1.7, pp. 8–10): p_C = 2S/R_C (eq. 1.4); W_CR = (4/3)πR_C²S (eq. 1.5) = 16πS³/(3Δp_C²) (eq. 1.6); Gb = W_CR/kT (eq. 1.7); J = J₀e^{−Gb} (eq. 1.8); J₀ = N(2S/πm)^{1/2} (eq. 1.9, Blander & Katz); Δp_C = [16πS³/(3kT ln(J₀/J))]^{1/2} (eq. 1.10, p. 11).
  - Errors in J₀ are minor because they enter only through ln(J₀/J) (p. 10).
  - Critical Gb ≈ 11.5 for superheat-limit data (Fig. 1.5, p. 12). Lienhard & Karimi recommend W_CR/kT_C = 11.5 for water at low T (p. 13).
  - "homogeneous nucleation theory becomes virtually irrelevant in water at normal temperatures" (p. 13).
- Measured tensile strengths in water (§1.9, p. 13): Berthelot 50 bar; Dixon 200 bar. Steel Berthelot tubes give much less than glass. The data are "very scattered" and depend on contamination and the wall.
- Heterogeneous nucleation (§1.10, p. 14): flat hydrophobic wall Δp_C = 2S sinθ/R; conical crevice gives zero strength at θ = α + π/2. A 10⁻⁵ m cavity mouth needs only ≈ 0.1 atm (p. 15).

**Nuclei populations (§1.11, pp. 15–18)**
- Boiling sites: n(ΔT) = ∫_{βST/(Lρ_VΔT)}^∞ N(R_P) dR_P (eqs. 1.11–1.12). With β = 2 this fits Griffith & Wallis (Fig. 1.7, p. 16). This is the same "activated = everything above a critical size" construction we want for cavitation.
- Free-stream nuclei: number density distribution N(R_N) in m⁻⁴. Holography in three water tunnels and the Pacific (Fig. 1.8, p. 17) gives N ≈ 10⁸–10¹³ m⁻⁴ for R_N = 1–10³ µm. Distributions are "of similar general shape (roughly N ∝ R_N⁻⁴ for R_N > 5 µm) but with larger values at higher air contents" (Billet 1985) (p. 17).
- Optical/acoustic counts cannot separate particles from microbubbles. CSMs count only nuclei that cavitate and are limited to < 10 cm⁻³ (p. 18).
- "If all of the free stream nuclei were uniform in composition and character, one could conclude that a certain tension Δp would activate all nuclei larger than βΔp/S [sic; should be βS/Δp]. … the lack of knowledge of the composition … greatly reduces the value of such a statement" (p. 18).

**Gas content (§1.12, pp. 18–19)**
- With gas in the nucleus, equilibrium is p = p_V + p_G − 2S/R and the critical tension is 2S/R − p_G, which can be negative (p. 18).
- Deaeration below 3 ppm takes weeks; saturation is ≈ 15 ppm (p. 18).
- Degassing or high-pressure treatment raises the strength less than expected. Three explanations: Harvey crevice, cosmic-ray production, Fox–Herzfeld organic skin. The skin is "now more widely accepted" (pp. 18–19).

**Flowing liquids (§1.13–1.17, pp. 19–27)**
- σ_i = −C_pmin for a liquid with no tensile strength (eq. 1.15, p. 20). With tensile strength: σ_i = −C_pmin − Δp_C/(½ρU²) (p. 21).
- Residence time: "growth of a nucleus to a finite, observable size requires a finite time under conditions p < p_V − Δp_C. This residence time effect will cause the observed σ_i to be less than…" (p. 21). Brennen gives no closed formula for the time to reach critical size in ch. 1; see ch. 2 eqs. 2.35 and 2.51 and Holland & Apfel eq. 7.
- Keller 1974 (Fig. 1.11, p. 23): treated vs untreated tap water nuclei histograms (R = 3–20 µm, up to ~20 cm⁻³). Higher nuclei counts give a larger σ_i.
- Cavitation creates nuclei (residual air). Tunnels therefore need resorbers and deaerators set to 20–50 % saturation, and N(R_N) "can change according to the operating condition" (p. 24). This causes cavitation hysteresis σ_d ≠ σ_i (p. 24).
- Inception judged by event rate necessarily rises with nuclei population (p. 24).
- No nuclei distributions are known for liquids other than water (p. 27).

### Brennen 2013 (Cavitation and Bubble Dynamics, CUP, ch. 2, pp. 30–)

**Rayleigh–Plesset (RP)**
- Generalised RP (eq. 2.10, p. 32): (p_B − p_∞)/ρ_L = RR̈ + (3/2)Ṙ² + 4ν_LṘ/R + 2S/(ρ_LR). Assumptions: incompressible liquid, spherical, uniform bubble contents, ρ_V ≪ ρ_L (eqs. 2.2–2.4).
- Bubble contents: p_B = p_V(T_B) + p_Go(T_B/T_∞)(R_o/R)³ (eq. 2.11).
- Full form with the thermal term (2) = [p_V(T_B) − p_V(T_∞)]/ρ_L (eq. 2.12, p. 33).
- Polytropic gas, no thermal term (eq. 2.27, p. 36). Equilibrium initial condition p_Go = p_∞(0) − p_V + 2S/R_o (eq. 2.28).

**Tension step p_∞ → p*_∞ (inviscid, §2.4, pp. 36–39)**
- Exact first integral for Ṙ² (eq. 2.29); implicit t(R) (eq. 2.31).
- Asymptotic growth for R ≫ R_o: **Ṙ → [2(p_V − p*_∞)/(3ρ_L)]^{1/2}** (eq. 2.33, p. 38). This is "explosive growth", with volume ∝ t³.
- Initial acceleration R̈(0) = (p_∞(0) − p*_∞)/(ρ_LR_o) (eq. 2.34).
- Acceleration time **t_A = [2ρ_LR_o²(p_V − p*_∞)/(3(p_∞(0) − p*_∞)²)]^{1/2}** (eq. 2.35). After t_A the wall velocity is roughly constant.
- [D] Numbers for the asymptotic speed: |Δp| = 0.1/1/10/24/30 MPa give Ṙ = 8.2/25.8/81.6/126/141 m/s. The wall Mach number at 24 MPa is Ṙ/c ≈ 0.085, so the incompressible-RP error is O(10 %).
- [D] For R_o = 2.32 nm at 24 MPa, t_A ≈ 1.2×10⁻¹¹ s, so the acceleration phase is negligible for nanoscale nuclei driven well above threshold.
- Rayleigh collapse t_TC = 0.915(ρ_LR_o²/(p*_∞ − p_V))^{1/2} (eq. 2.40, p. 39). Collapse results are "quite misleading" (compressibility, asymmetry); growth results are "quite practical" (p. 39).

**Blake stability (§2.5, pp. 39–43)**
- Equilibrium p_V − p_∞ + p_GE − 2S/R_E = 0 (eq. 2.41).
- Two cases: (i) constant p_G, slow enough for diffusion, which is always unstable; (ii) constant gas mass, fast. Case (ii) is stable iff p_GE > 2S/(3kR_E) (eqs. 2.42–2.44).
- Blake critical radius R_C = [9k m_G T_B K_G/(8πS)]^{1/2} (eq. 2.45, p. 40).
- **Blake threshold p_∞c = p_V − (4S/3)[8πS/(9k m_G T_B K_G)]^{1/2}** (eq. 2.46), i.e. tension 4S/(3R_C) on the critical locus (Fig. 2.4).
- The critical tension is 4S/3R, not 2S/R. No stable equilibria exist for 4S/3R < p_V − p_∞ < 2S/R (eq. 2.47, p. 41).
- **Quasi-static assumption:** Fig. 2.4 "is useful in visualizing the quasistatic response of a bubble when subjected to a decreasing pressure". "Though the actual response of the bubble is dynamic and p_∞ is changing continuously, we can nevertheless anticipate that the critical nuclei size will be given approximately by 4S/3(p_V − p_∞)* where (p_V − p_∞)* is some representative measure of the tension" (p. 42).
- "the lower the pressure level, p_∞, the smaller the critical size and the larger the number of nuclei that are activated" (p. 42).
- Pressure oscillations can push a stable bubble past R_C (turbulence, acoustics) (p. 41).
- Flow scaling (Ceccio & Brennen, Fig. 2.5):
  - R_C ≈ κS/[ρ_LU_∞²(−σ − C_pmin)] with κ ≈ 1 (eq. 2.48, p. 42).
  - All unstable nuclei reach roughly the same R_M, because both the asymptotic growth rate and the time available are nearly independent of nucleus size (p. 43).
  - Growth rate dR/dt = U_∞(−σ − C_pmin)^{1/2} (eq. 2.49).
  - Time available t_G ≈ 2R_H(−σ − C_pmin)^{1/2}/(C*_p^{1/2}U_∞(1 − C_pmin)^{1/2}) (eq. 2.51).
  - R_M/R_H ≈ 2(−σ − C_pmin)/(C*_p^{1/2}(1 − C_pmin)^{1/2}) (eq. 2.52).

**Mass diffusion (§2.6, pp. 43–45)**
- Henry p_GE = Hc_∞ (eq. 2.53); D ≈ 2×10⁻⁵ cm²/s for air in water.
- Epstein–Plesset (eq. 2.56); R² − R₀² ≈ 2D(c_∞ − c_S)t/ρ_G (eq. 2.57).
- Dissolution time t_CS ≈ ρ_GR(0)²/(2D(c_S − c_∞)) (eq. 2.58): a 10 µm bubble dissolves in ≈ 2.5 s (pp. 44–45). Diffusion is therefore frozen on µs relief time scales [I].
- Rectified diffusion is deferred to §4.9 (p. 45).

**Thermal effects (§2.3, 2.7–2.8, pp. 33–49)**
- Plesset–Zwick thin-boundary-layer result (eqs. 2.19–2.20). For R = R*tⁿ: thermal term = Σ(T_∞)C(n)R*t^{n−1/2} (eq. 2.24), with **Σ = L²ρ_V²/(ρ_L²c_PL T_∞ α_L^{1/2})** in m/s^{3/2} (eqs. 2.25, 2.62).
- Inertial growth has n = 1 and R* = [2(p_V − p*_∞)/3ρ_L]^{1/2} (eq. 2.59). The thermal term grows like t^{1/2} (eq. 2.60).
- **First critical time t_c1 = (p_V − p*_∞)/(ρ_L Σ²)** (O(1) constants dropped; eq. 2.61, p. 45).
  - Water at 20 °C has Σ ≈ 1 m/s^{3/2}, so 10⁴ Pa of tension gives t_c1 ≈ 10 s and growth is "inertially controlled".
  - At 100 °C, Σ ≈ 10³ and t_c1 ≈ 10 µs at 2 K superheat (pp. 46–47).
- Beyond t_c1, growth is thermally controlled: R = (p_V − p*_∞)t^{1/2}/(ρ_LΣC(½)) (eq. 2.63), or the Jakob form (eq. 2.64).
- [D] From property values (L = 2.454 MJ/kg, ρ_V = 0.0173, c_p = 4182, α_L = 1.43×10⁻⁷) I get Σ(20 °C) = 3.9 m/s^{3/2}; Brennen's "about 1" is an order of magnitude. Then t_c1 ≈ 66 s at 1 MPa and ≈ 1.6×10³ s at 24 MPa. Thermal limitation is irrelevant for room-temperature cavitation under MPa tension.
- Non-equilibrium (accommodation coefficient) effects are negligible for coefficients of order 1 (§2.9, p. 50).

### Holland & Apfel 1989 (IEEE Trans. UFFC 36:204)

- Context: an analytic threshold for transient (inertial) cavitation of a pre-existing free gas nucleus R₀ under one acoustic cycle. It assumes "stabilized pockets of gas or 'free' bubbles of an appropriate size exist" (p. 208). It extends Apfel 1981 to include Laplace-pressure delay and a surface-tension correction ξ.
- Two-stage growth: positive ΔP stage from t₁ to t₂ up to R₁, then inertial overshoot to R_max (Fig. 1, p. 205).
- Blake pressure (eq. 2, p. 204): p_b ≡ P_B/P₀ = 1 + (4/9)X_B[3X_B/(4(1 + X_B))]^{1/2}, with X_B = 2σ/(R₀P₀).
  - [D] For X_B ≫ 1, P_B − P₀ → (2√3/9)(2σ/R₀) = 0.385·2σ/R₀ = 4σ/(3√3R₀). This is the same small-nucleus Blake limit as Mancia eq. 6 and Khoo eq. 1.
- Growth window (eqs. 1, 3, 4):
  - t₁ ≈ (1/ω)[π/2 − (2(p − p_b)/p)^{1/2}]
  - t₂ ≈ (1/ω)[π/2 + (2(p − 1)/p)^{1/2}]
  - p = P_A/P₀
- Time-averaged driving pressure ΔP = P₀ξ/3, with ξ = p + p_b − 2 + [(p − 1)(p − p_b)]^{1/2} (eqs. 5–6, p. 205). Internal gas pressure is neglected during growth.
- **Laplace start-up delay** (eq. 7, p. 205): Δt_σ ≈ [2σ/(P_A − P_B)]·[2(P_A − P_B)/(3ρ)]^{−1/2}. "For acoustic pressures close to the Blake pressure, Δt_σ becomes large and the bubble does not have enough time to grow, except for the case of static underpressure."
  - [D] For water, P_A − P_B = 0.1/1/5 MPa gives Δt_σ = 176/5.6/0.50 ns. Δt_σ ∝ (P_A − P_B)^{−3/2}.
- Inertial + viscous delays (eq. 8): Δt_I + Δt_µ ≈ (2/3)R₀(ρ/ΔP)^{1/2} + 4µ/ΔP. Net growth time τ = t₂ − t₁ − (Δt_σ + Δt_I + Δt_µ) (eq. 9).
- R_max = [R₀ + (2P₀ξ/(9ρ))^{1/2}τ][ξ/3 + 1]^{1/3} (eq. 10).
  - [D] (2P₀ξ/9ρ)^{1/2} = (2ΔP/3ρ)^{1/2}, i.e. Brennen's asymptotic Rayleigh speed with the cycle-averaged ΔP.
- Threshold criterion: implicit eq. 11 for f(p; R₀, T′, σ, µ, ρ), solved by Newton. It is based on adiabatic collapse to T′:
  - T′ ≈ T₀(γ − 1)(R_max/R₀)³(P_ext/P₀) (eq. 12)
  - T′ ≈ T₀(γ − 1)(R_max/R₀)³ (eq. 13, P_ext = P₀)
- The paper uses T′ = 5000 K. For comparison with Flynn & Church, R_max/R₀ = 2 gives T′ = 960 K (p. 207). Halving T′ changes the threshold by 30 % at f = 10 MHz, R₀ = 1 µm (p. 206).
- **Limits:** the threshold → Blake threshold as R₀ → 0 and as f → 0 (static underpressure) (p. 204). For R₀ = 0.1 µm "surface tension effects dominate the threshold behavior at frequencies below 1 MHz". For larger R₀ and higher f, inertia and viscosity raise the threshold above Blake (pp. 206–207).
- "Optimum" nucleus radius at 1 MHz: 0.7 µm for water, 0.3 µm for ethanol/glycol (Fig. 3, p. 206). Water thresholds at 1 MHz are a few atm near the optimum.
- Agreement with Flynn & Church's Gilmore–Akulichev numerics is "quite good" for small nuclei and low f. For R₀ > 1 µm at high f the analytic threshold is lower (Figs. 4–5, p. 207).
- [I] For us: for nanometre nuclei and µs tensions, the dynamic threshold is the Blake threshold plus a start-up delay Δt_σ ∝ (overdrive)^{−3/2}. The static mapping p_c(R₀) is justified, and the delay becomes a finite-overdrive correction.

### Mancia et al. 2021 (Ultrasound Med. Biol. 47:1024)

- Setup (p. 1025): 88 single-bubble experiments in water deionised to 18 MΩ, filtered to 2 µm, degassed to 4 kPa (~4 % air saturation). The pulse is 1 MHz, 1.5 cycles, with a single rarefactional half-cycle of measured amplitude 24 MPa. Single bubbles nucleate with probability 0.5.
- Model (pp. 1025–1026): Keller–Miksis + full air energy equation (Table 1: p_A = 24 MPa, S = 72 mN/m, c = 1496 m/s). Data collapse with R_max and t_c = 0.92R_max(ρ/p_∞)^{1/2} (Fig. 1b, p. 1027).
- The spread of R(t) is attributed to different nucleus sizes. R₀ is inferred per experiment by nearest-neighbour RMS fit (normalised fit 0.98) (p. 1027).
- **Lower bound:** bubble growth is negligible below R₀ = 2.32 nm (Fig. 2a, p. 1028).
- **Inferred distribution:** R₀ = 2.33–4.99 nm, mean 2.88 nm. Best fit is a log-normal PDF with s = 0.11, m = 1.0 (Fig. 4, p. 1028).
  - [I] The parameters are presumably for ln(R₀/nm): median e^{1.0} = 2.72 nm, close to the 2.88 nm mean.
  - The paper says this is consistent with log-normal distributions measured for larger bubbles (Ben-Yosef 1975, Ando 2011).
- Ion-stabilised nuclei were previously estimated at 2–4 nm (Bunkin & Bunkin; Sankin & Teslenko) (p. 1029). Acoustic thresholds "even in highly purified water, are measuring a threshold for heterogeneous rather than homogeneous cavitation" (p. 1029).
- Thresholds from different groups and waveforms differ by < 4 MPa. The threshold is stable to deliberately added impurities (Herbert 2006) (p. 1029).
- **Gas content:** at 40 kPa (~40 % saturation) the threshold is unchanged at 24 MPa. The 28 data sets give mean R₀ = 3.60 nm (range 2.64–5.78 nm): "slightly larger nuclei", with means within < 1 nm despite 10× gas content (p. 1029).
- Blake with the quasi-static argument (p. 1029). The pulse is "much longer than the resonant period of the bubble, so the quasistatic assumption holds".
  - p_B = p_∞ + (8S/9)[3S/(2(p₀ + 2S/R₀)R₀³)]^{1/2} (eq. 5).
  - For 2S/R₀ ≫ p₀: R₀ = (4S/(3√3))/(p_B − p_∞) (eq. 6), which gives R₀* = 2.32 nm for p_B = 24 MPa.
  - [D] Reproduced: 2.319 nm.
- For comparison: Bunkin & Bunkin ≈ 2.0 nm; Maxwell 2013 ≈ 2.5 nm; CNT critical radii 1.3 nm (Davitt 2010) and 0.88 nm (Azouzi 2013) at 300 K (pp. 1029–1030).
- To predict a threshold from a size distribution "one must know the minimum nucleus size induced to cavitate at this rate in the relevant water sample" (p. 1030).
- [I] Caveats and corollaries:
  - The distribution is that of the **single activated nucleus per shot**, conditional on activation at fixed 24 MPa and 50 % probability. It is not the medium's n(R) and cannot give an exponent for n_act(p).
  - With Poisson statistics, 50 % probability means λ = ln 2 ≈ 0.69 expected nuclei with R₀ ≥ 2.32 nm in the effective focal volume [D].
  - The narrow width (s = 0.11) means the threshold population acts like a near-monodisperse type-I population: n_act jumps at |p| ≈ 24 MPa.

### Mørch 2015 (Interface Focus 5:20150006)

- Ordinary water (tap, sea) has tensile strength "typically well below 1 bar", governed by nuclei. Equilibrium nuclei are "gaseous voids … stabilized by a skin which allows diffusion balance". They may be free bubbles, voids on particles, or voids on walls. "The tensile strength of these nuclei depends not only on the water quality but also on the pressure–time history" (abstract, p. 1).
- Free bubbles are diffusion-unstable (Epstein–Plesset), so a stabiliser is needed: Harvey hydrophobic conical crevice, or Fox–Herzfeld organic skin (pp. 1–2).
- **Pressure history:**
  - Harvey: 1090 bar for 15–30 min raised the strength to ≥ 15 bar (boiling point ≥ 202 °C).
  - Knapp: the strength increased with pre-pressurisation up to ≈ 350 bar and was preserved for 19 days.
  - Strasberg: static pre-pressurisation of a few bar raised the strength by ≈ 4 bar per bar. On later decompression it fell only by the pressure reduction (p. 1).
- Briggs: 277 bar maximum at 10 °C in clean, degassed water, so "contamination is the decisive factor" (p. 2).
- **Johnson & Cooke (seawater):** shrinking bubbles either dissolved or stabilised at ≈ 0.7–13.5 µm diameter, with the number maximum at 3–4 µm shifting smaller over 22 h. Stabilised bubbles were non-spherical, i.e. in diffusion balance. Under pressure they collapsed and left skin particles (Fig. 1, p. 2). Their Blake strengths span 1.1 to 0.014 bar (p. 2).
- Strength vs T (Fig. 2, p. 3): Keller (tap water) and Briggs (pure) both peak near 10 °C, with Briggs ≈ 2 orders higher. Theory and DFT show no maximum, which Mørch attributes to interfacial (SiO₂) water structure (pp. 3–4).
- Particles (p. 4):
  - Greenspan & Tschiegg: filtering motes down to 0.2 µm let water sustain > 200 bar "for seconds" (43 kHz). Below 0.2 µm, gas content did not matter, so solids carried the nuclei. The threshold decreased with exposure time (rectified diffusion).
  - Marschall et al.: tap water filtered to ≈ 1.3 bar strength. Smooth hydrophobic 3 µm particles did not cavitate (> 1.3 bar); 20 µm → 0.7 bar; 76 µm → 0.5 bar (critical radius ≈ 2 µm only); hydrophilic 30 µm → 0.9 bar.
  - Arora et al. (lithotripter, 240 bar compression then ≈ 70 bar tension): smooth 30 µm hydrophilic particles did **not** cavitate ("nuclei were suppressed by the compressive pulse"). Rough particles nucleated at ≈ 100 bar with critical radii ≈ 10 nm.
- Surface nanobubbles (AFM): diameters 50–1000 nm, heights 5–50 nm. "Micro-pancakes" are ~1 µm wide and 2 nm high. Pinned nanobubbles live ~10⁴ s vs ~10 s for a free bubble (pp. 6–7).
- **Skin-stabilised interfacial nucleus model** (Andersen & Mørch 2015) (pp. 7–9):
  - Spherical cap with contact radius R_n and initial γ_eff,0 = 0. On expansion the skin breaks into islands, giving γ_eff = γ(h² − h₀²)/(R_n² + h²) (eq. 4.1).
  - Gas pressure p_g (eq. 4.2); critical height from dp_∞/dh = 0 (eqs. 4.3–4.4).
  - TS = p_v − p_∞,crit = 2γ/R − p_g,crit (eq. 4.5), explicit form eq. 4.6.
  - For θ₀ = 17°, p_∞,0 = 1 bar, TS < 1 bar when R_n > 1 µm (Fig. 9, p. 6).
- Nuclei lose strength while being stressed toward critical conditions (the contact line spreads and gas diffuses in). A weak nucleus can go supercritical ≈ 140 ms after a stronger one (Fig. 10: TS 0.53 vs 0.19 bar) (p. 7). Repeated stressing depletes a surface of nuclei (18 shots) (p. 10).
- TS from measured growth: TS = (3/2)ρ_l(dR/dt)² (eq. 4.7, p. 10). [D] This is Brennen eq. 2.33 inverted.
- **Steep pressurisation** (Sec. 5, p. 10, Figs. 11–12):
  - The interfacial bubble collapses to a free spherical bubble R_sph,0 with partial skin coverage (unstable).
  - For R_n = 1.6 µm: R_sph,0 = 0.4 → 0.3 µm and TS 0.5 → 1.3 bar as p_∞,C rises to 8 bar (eq. 5.1).
  - Under subsequent tension "gas quickly reverted to the nuclei" and strength was lost.
- Drop-tower experiments (Sec. 5.1, pp. 11–12):
  - During 3–4 bar compressive pulses, TS rose from 1–3 bar to 5–8 bar.
  - About 23 bar was reached when tension followed a ~1.7 ms compression.
  - Once tension set in, strength dropped back to ~0.1–1 bar.
- [I] For shock-loaded water: the preceding compression can temporarily raise the activation tension of gas nuclei by an order of magnitude or more. The effect is transient (ms) and reverts under tension. A history-free n_act(p) is therefore an approximation.

### Khoo et al. 2020 (Exp. Fluids 61:34)

- Natural ("background") nuclei measured with a cavitation susceptibility meter (CSM, centrebody venturi). Two facilities: AMC tunnel (365 m³, demineralised water, DO ≈ 30 %) and ATLA FNS (2000 m³, filtered municipal water) (pp. 1, 5).
  - Output is a cumulative concentration C of nuclei with critical tension ≥ |T_c|, where T_c = p_c − p_v is the throat pressure below p_v.
  - Maximum measurable C ≈ 0.3 cm⁻³ (p. 8).
- Blake map used (eq. 1, p. 3): p_c − p_v = −(2/(3√3))[(4S/d)³/(p_∞ − p_v + 4S/d)]^{1/2}, with d the equivalent diameter at p_∞. Inverse form: eq. 6 (p. 17).
  - [D] Checked against the paper's pairs at p_∞ = 50 kPa: d = 5.8 µm → 13.7 kPa (paper 14); d = 1.3 µm → 77 kPa (paper 80).
  - [D] Asymptotes: |T_c| ≈ 0.385·4S/d ∝ d⁻¹ for 4S/d ≫ p_∞ − p_v; |T_c| ∝ d^{−3/2}(p_∞ − p_v)^{−1/2} for 4S/d ≪ p_∞ − p_v.
- Representative natural population (Fig. 7, p. 10): C ≈ 0.4–3×10⁻³ cm⁻³ for |T_c| ≈ 50–110 kPa (d ≈ 0.95–1.9 µm) at p_TS = 50 kPa. At T_c = −80 kPa (d = 1.3 µm), C fell from ~2.4×10⁻³ to 0.57×10⁻³ cm⁻³ over 35 h (Fig. 9, pp. 10–11).
- **Functional form:** "the relationship between concentration and critical tension is a power law" (Venning 2018; p. 4, p. 12). Size form (eq. 7, p. 17): ∂C/∂d = A dⁿ.
  - Two-year AMC baseline fits: n averages ≈ −6.2 "with high probability", range −3.4 to −12.9. A averages ≈ 9.8×10⁸, range 4.6×10⁷–4.3×10⁹ (units not stated in text) (p. 18).
  - No correlation with DO, velocity or pressure (p. 18).
- Other indices quoted (p. 4): Zhang 2001 ocean review −7 to −2, "−4 fits most results reasonably well"; Billet 1985 (tunnels) −3; Gavrilov 1969 (standing tap water) −3.5; Franklin 1992 self-similar model −4; Randolph 2014 −4.2 one day, −6.0 another (p. 18); Hinze-scale breakup −10/3; jet entrainment −3/2.
- Overall the data "tend to follow a power law with an index of about −4" across techniques (Fig. 23, p. 18).
- Sizes: all CSM baselines lie in 0.5–5 µm equivalent diameter (p. 18). Optical/acoustic populations are 10–100 µm, 2–3 orders larger in size at comparable concentration (pp. 18, 20). Fig. 23 (p. 20): −∂C/∂d ~ 10⁹–10¹¹ m⁻⁴ at d = 1 µm for the AMC band; ocean and tunnel 10–1000 µm data are 10⁶–10¹⁴ m⁻⁴.
- **Dependence on history, gas and time:**
  - Invariant to test-section p, U and DO while the plenum water is undersaturated (r_up < 100 %) (Figs. 11–13, 15, pp. 12–13).
  - Population rises (more, weaker nuclei) when water is oversaturated (Fig. 14: p_TS = 10 kPa). At the ATLA FNS the controlling location is the test section, where residence is O(1) s (Figs. 19–20, p. 15).
  - About a 10× decrease in concentration over a one-week campaign, regeneration after weeks, and ±1 decade over 2 years. CSM self-depletion explains only ≈ 23 % of the 35-h decrease (pp. 10–11).
  - Pre-pressurisation (200 kPa, ≥ 10 min) is used before each ATLA measurement because the population depends strongly on operating history (p. 8).
  - Free gas injected into the AMC tunnel is removed within 20 s (Fig. 8, p. 10).
- Ocean and lake CSM data: critical tension increases with depth. Ocean slopes are much steeper, i.e. a narrow tension range (Fig. 22, p. 17).
- [D] **Activation exponent:** with ∂C/∂d ∝ d^{−β} (β = −n) and |T| ∝ 1/d (small-nucleus Blake limit), C_act(|T|) ∝ |T|^{β−1}.
  - β = 4 → m = 3; mean β = 6.2 → m = 5.2; range m = 2.4–11.9.
  - In the large-nucleus/low-tension limit |T| ∝ d^{−3/2}, so m = 2(β − 1)/3, e.g. 2 for β = 4.
- [I] Khoo's tensions (0.14–1.4 bar) are mixed-regime. Extrapolating to MPa tensions (d ~ 10–100 nm) spans 2–3 decades in size with no data.

### Cai et al. 2016 (J. Phys. Chem. Lett. 7:806)

- MD (LAMMPS) of cavitation under isotropic constant-strain-rate tension in Lennard-Jones and EAM Cu liquids (1400 K), N = 10⁴–10⁸ atoms, ε̇ = 1.5×10⁴–1.5×10⁸ s⁻¹ (Cu), 20 runs each (MS pp. 5–8).
  - Tensile strength P* = pressure at maximum tension (pullback), e.g. 4.3 GPa for N ≈ 10⁶, ε̇ = 1.5×10⁸ s⁻¹ (Fig. 1, MS p. 6).
  - Run-to-run scatter is 2–5 % (MS p. 8).
- CNT: J = J₀ exp(−ΔG/k_BT) (eq. 1), ΔG = 4πr²γ + (4/3)πr³P (eq. 2), with J per atom per second. Isothermal constant rate: P = P(ε̇t)|_T (eq. 3).
- Survival probability exp(−N∫J dt). With dt = dε/ε̇, the **cavitation probability p = 1 − exp[−(N/ε̇)∫₀^{ε*} J(ε)dε]** (eq. 4, MS p. 4).
- Size–rate parameter **ζ ≡ ε̇/N** (eq. 5). Equal p implies (1/ζ₁)∫₀^{ε*₁}J dε = (1/ζ₂)∫₀^{ε*₂}J dε (eq. 6). ζ₁ = ζ₂ ⇒ P*₁ = P*₂: "increasing system size is equivalent to decreasing strain rate proportionally". So P*(N, ε̇) = P*(ζ) (MS pp. 5, 9).
- Verified on 14 (N, ε̇) Cu cases from a single reference point (N = 10⁴, ε̇ = 1.5×10⁸ s⁻¹: ε* = 0.096, P* = 5.11 GPa, ζ = 1.5×10⁴ s⁻¹) (Fig. 2, MS p. 8).
- **Extrapolation (Cu):**
  - P* falls from > 5 GPa at ζ ~ 10 s⁻¹ (MD) to < 3 GPa at ζ ~ 10⁻¹⁶ s⁻¹ (experiments). That is a ~40 % drop over ~17–20 decades of ζ (Fig. 4a, MS pp. 9–10).
  - At ε̇ = 10⁸ s⁻¹, P* drops ~50 % from N = 10⁵ to 10³⁰ (Fig. 4b).
  - At N = 10²² atoms, P* goes from 2.5 GPa at 1 s⁻¹ to 3.0 GPa at 10⁹ s⁻¹ (Fig. 4c).
  - MD 4.3 GPa (10⁶ atoms, 10⁶ s⁻¹) corrects to 2.6 GPa for 10²² atoms. "size effects outweigh rate effects" (MS p. 10).
- Bulk Cu prediction ~3 GPa at 10⁹ s⁻¹, vs Hg 1.9 GPa (10⁶ s⁻¹) and Al 2.9 GPa (10⁹ s⁻¹) (MS pp. 10–11).
- [I/D] For us:
  - Eq. 4 is the constant-rate special case of ΔN = ∬J dV dt (N ↔ V, dt = dε/ε̇). The V·τ equivalence holds because P* depends on V and the loading time only through V/ε̇. Strength is logarithmic in V·τ, the "exponent" being ∂ln(Vτ)/∂P* = 2Gb/|P*| (Gb = ΔG*/kT).
  - The equivalence assumes failure at first nucleation and no growth before pullback, which MD includes implicitly.
  - [D] Effective power-law exponent of the CNT activation count: m_CNT = d ln J/d ln|p| = 2Gb, because Gb ∝ p⁻². At water's intrinsic threshold, Gb = ln(J₀Vτ) ≈ 40–45 for J₀ ~ 10⁴⁰ m⁻³s⁻¹ [I: J₀ order], V = (10 µm)³, τ = 1 µs. Hence m_CNT ≈ 80–90.

---

## Relevance

### (a) Activation statistics: n_act(p) per population and mesh convergence of ∫ n_act(p_min) dV

**Common map, Blake [D].** For a gas nucleus of equilibrium radius R₀ with 2S/R₀ ≫ p_∞ − p_v:
- |p_c − p_v| = 4S/(3√3 R₀) = 4S/(3R_c), with R_c = √3R₀ (Brennen eqs. 2.45–2.47; Holland eq. 2; Mancia eq. 6; Khoo eq. 1).
- So |T| ∝ 1/R₀, and if the number density is n(R) dR ∝ R^{−β} dR, then **n_act(|T|) = ∫_{R(T)}^∞ n dR ∝ |T|^{m}, with m = β − 1**.
- In the opposite (low-tension, large-bubble) limit |T| ∝ R^{−3/2}, giving m = 2(β − 1)/3.
- The quasi-static (Blake) activation is justified when the tension lasts much longer than the bubble start-up time (Mancia p. 1029; Holland p. 204). For finite overdrive, Holland eq. 7 adds the delay Δt_σ ∝ (P_A − P_B)^{−3/2}.

**Best-supported n_act per population**

| Population | Best-supported form | Exponent m (n_act ∝ \|T\|^m) | Support / range |
|---|---|---|---|
| Intrinsic (CNT, De Andrade/Herbert type I) | ΔN = ∬J dV dt, J = J₀e^{−Gb}, Gb ∝ (λσ)³/p² (Brennen eqs. 1.6–1.10; Cai eq. 4) | Local exponent m_CNT = 2Gb ≈ 80–90 at threshold [D] | Effectively a step at p_cav; strength depends on V·τ only logarithmically (Cai: ~40 % over ~20 decades in Cu) |
| Threshold "ion-stabilised" nanonuclei (Mancia) | Narrow log-normal of the activated R₀: 2.3–5 nm, s = 0.11, lower bound 2.32 nm ↔ 24 MPa | No power law; n_act ≈ step at \|T\| ≈ 24 MPa (±< 4 MPa between labs) [I] | Behaves like Herbert type I/II with P1 ≈ P2; gas content (4 vs 40 %) has negligible effect |
| Free gas/skin nuclei, tunnel/natural water (Khoo, Brennen) | Power law ∂C/∂d ∝ d^{−β} for d ≈ 0.5–5 µm (CSM) and R > 5 µm (holography) | β ≈ 4 (Brennen p. 17; Franklin; "most results") → **m ≈ 3**. Khoo's mean β = 6.2 → **m ≈ 5.2** (range 2.4–11.9) [D] | Measured only for \|T\| ≲ 1.4 bar. Varies ±1 decade with history, oversaturation and time; compression transiently raises strength (Mørch) |
| Particle/interfacial voids (Mørch) | No distribution given; TS from 0.5 bar (76 µm smooth) to ~100 bar (rough particles, ~10 nm critical radius) | Not determinable [I] | Strongly history-dependent; depleted by activation |

**Convergence criterion** [D]. Let the resolved field contribute a convergent integral. Let the unresolved peak have tension |p_peak| ∝ N^a over an area A ∝ N^{−2} (2D, N cells per length). Then:
- Peak contribution: ΔN_peak ∝ n_act(|p_peak|)·A ∝ N^{am − 2}.
- So ∫n_act(p_min)dA **converges iff a·m < 2**. Equivalently, if near the singularity |p| ~ r^{−a}, then ∫ r^{−am} r dr is finite iff am < 2.
- Required peak-growth rate a for each population:
  - β = 4 (m = 3): a < 0.67.
  - Khoo mean (m = 5.2): a < 0.38.
  - Steepest Khoo fit (m = 11.9): a < 0.17.
  - CNT (m ≈ 85): a < 0.025. Any growing grid-scale peak makes the CNT count mesh-dependent.
- In 3D the bound is a·m < 3. If the peak also shortens in time (τ ∝ N^{−1} with the acoustic CFL), the CNT space–time count gains one more power: a·m < d + 1 [D].

**Caveats** [I]:
1. Any real population has a finite total (a lower size cutoff: Mancia's R₀* = 2.32 nm at 24 MPa, Franklin's minimum cluster, Herbert type II P2).
   - So n_act saturates at n_tot for |T| > |T_c(R_min)|, and the peak contribution is bounded by n_tot·N^{−2} → 0.
   - Divergence is therefore only an intermediate-asymptotic problem in the range where the power law holds. Above it, the intrinsic (CNT) channel takes over and has its own (steep) divergence.
2. The Khoo/Brennen exponents are measured at sub-bar tensions and µm sizes. Using them at MPa tensions (R₀ ~ 10–100 nm) is a 2–3-decade extrapolation with no supporting data.
3. Pressure history (shock compression before tension) can shift the activation tension of gas nuclei by ≥ 10× for ms (Mørch Secs. 5–5.1; Arora: suppression after 240 bar). A history-free n_act(p) is an approximation.

### (b) Growth-limited relief: formulas, assumptions, validity

**Single-bubble growth under a tension step |p| = p_V − p*_∞ (Brennen §2.4)**
- Asymptotic wall speed Ṙ_∞ = (2|p|/3ρ)^{1/2} (eq. 2.33). Equivalently |p| = (3/2)ρṘ² (Mørch eq. 4.7).
  - [D] At 24 MPa: 126 m/s. Mach ≈ 0.085, so Keller–Miksis corrections are O(Ṙ/c) ≈ 10 %.
- Delays before reaching Ṙ_∞:
  - Acceleration t_A (eq. 2.35): ≈ 10⁻¹¹ s for 2–3 nm nuclei at 24 MPa [D].
  - Inertial + viscous (Holland eq. 8): (2/3)R₀(ρ/ΔP)^{1/2} + 4µ/ΔP ≈ 10⁻¹¹ + 1.7×10⁻¹⁰ s at 24 MPa [D].
  - Laplace start-up (Holland eq. 7): Δt_σ = 2σ(3ρ/2)^{1/2}(P_A − P_B)^{−3/2}. This is ≈ 0.5–6 ns at 1–5 MPa overdrive and 176 ns at 0.1 MPa [D]. It is the only delay that matters, and only near threshold.
- Thermal limitation: t_c1 = |p|/(ρΣ²) (eq. 2.61). Σ(20 °C) ≈ 1–4 m/s^{3/2} gives t_c1 ~ 10²–10³ s at MPa tensions [D]. Growth is inertially controlled at room temperature. It becomes thermally limited only near 100 °C and above (Σ ~ 10³, t_c1 ~ 10⁻⁴ s at 1 bar).
- Mass diffusion (eq. 2.58, seconds) and rectified diffusion are frozen on µs scales. Mørch's gas re-entry under tension happens on ms scales [I].

**Relief time** [D] (reproduces the Stan 2016 scaling)
- Model: n activated nuclei per volume grow at Ṙ_∞, so the void fraction is α(t) = n(4π/3)(Ṙ_∞t)³. The tension is relieved when α ≈ |p|/K, with K = ρc² the liquid bulk modulus.
- Result: t* = (3/4π)^{1/3}(3/2)^{1/2} ρ^{1/2} K^{−1/3} |p|^{−1/6} n^{−1/3} = 0.760 ρ^{1/2}K^{−1/3}|p|^{−1/6}n^{−1/3}. This is Stan's t90 ∝ ρ^{1/2}K^{−1/3}|p|^{−1/6}n^{−1/3} up to the O(1) constant: Ṙ actually decays as |p| relaxes, so t90 will be somewhat longer [I].
- Examples (K = 2.2 GPa):
  - n = 10¹² m⁻³: t* = 0.11 µs at 24 MPa and 0.18 µs at 1 MPa.
  - n = 10⁹ m⁻³: t* = 1.1 µs at 24 MPa.
  - Khoo-level n ~ 10³ m⁻³: t* ~ 0.1 ms at 24 MPa.
- **Corollary [D]:** with ℓ = n^{−1/3} the inter-nucleus spacing, c·t*/ℓ = 0.760 (K/|p|)^{1/6}. This equals 1.6 at 24 MPa and 2.7 at 1 MPa, independent of n.
  - So the relief time is always ≈ 2 acoustic transits of one inter-nucleus spacing.
  - The relief signal from one bubble reaches its neighbours only about when relief completes. A cell-local, spatially uniform "relaxation rate" is therefore valid only on scales ≳ ℓ, i.e. for cells with Δx ≳ ℓ and ≳ 1 nucleus per cell. For Δx < ℓ, relief is a discrete event propagating acoustically. This is a natural input for the resolution criterion (part 3) [I].
- Validity [I]:
  - Bubbles stay isolated at relief. The required void fraction α = |p|/K ≈ 0.01 gives R/ℓ = (3α/4π)^{1/3} ≈ 0.13.
  - Spherical, incompressible-RP growth (Mach ≲ 0.1).
  - Constant-tension step. Ramped loading changes the constant, and near-threshold activations add Δt_σ.
  - Nuclei activate simultaneously. With a broad spectrum (m ≈ 3–5), the first-activated nuclei start relieving before the weaker ones activate, so n itself depends on the loading rate. This couples parts (1) and (2) (cf. Cai's ζ = ε̇/N).
  - Room temperature (no thermal limit).

---

## Bibitems

```latex
\bibitem[Brennen(2013{\natexlab{a}})]{Brennen2013ch1}
C.~E. Brennen, Phase change, nucleation, and cavitation, in: \emph{Cavitation and Bubble Dynamics}, Cambridge University Press, 2013, ch.~1, pp.~1--29. \doi{10.1017/CBO9781107338760.002}

\bibitem[Brennen(2013{\natexlab{b}})]{Brennen2013ch2}
C.~E. Brennen, Spherical bubble dynamics, in: \emph{Cavitation and Bubble Dynamics}, Cambridge University Press, 2013, ch.~2, pp.~30--59. \doi{10.1017/CBO9781107338760.003}

\bibitem[Holland and Apfel(1989)]{Holland1989}
C.~K. Holland, R.~E. Apfel, An improved theory for the prediction of microcavitation thresholds, \emph{IEEE Trans. Ultrason. Ferroelectr. Freq. Control} 36 (1989) 204--208. \doi{10.1109/58.19152}

\bibitem[Mancia et~al.(2021)]{Mancia2021}
L.~Mancia, M.~Rodriguez, J.~R. Sukovich, S.~Haskel, Z.~Xu, E.~Johnsen, Acoustic measurements of nucleus size distribution at the cavitation threshold, \emph{Ultrasound Med. Biol.} 47 (2021) 1024--1031. \doi{10.1016/j.ultrasmedbio.2020.12.007}

\bibitem[M{\o}rch(2015)]{Morch2015}
K.~A. M{\o}rch, Cavitation inception from bubble nuclei, \emph{Interface Focus} 5 (2015) 20150006. \doi{10.1098/rsfs.2015.0006}

\bibitem[Khoo et~al.(2020)]{Khoo2020}
M.~T. Khoo, J.~A. Venning, B.~W. Pearce, K.~Takahashi, T.~Mori, P.~A. Brandner, Natural nuclei population dynamics in cavitation tunnels, \emph{Exp. Fluids} 61 (2020) 34. \doi{10.1007/s00348-019-2843-x}

\bibitem[Cai et~al.(2016)]{Cai2016}
Y.~Cai, J.~Y. Huang, H.~A. Wu, M.~H. Zhu, W.~A. Goddard~III, S.~N. Luo, Tensile strength of liquids: equivalence of temporal and spatial scales in cavitation, \emph{J. Phys. Chem. Lett.} 7 (2016) 806--810. \doi{10.1021/acs.jpclett.5b02798}
```
Notes on bibitems [I]:
- From memory, not from the PDFs: the Holland & Apfel DOI, the Cai volume/pages (7:806–810), and the Brennen chapter end pages.
- The Mancia author name "Haskel" is taken from the extracted text; check it against the PDF.
- The Brennen chapter DOIs (.002/.003) are printed in the PDF footers. The last page headers seen are p. 28 (ch. 1) and p. 58 (ch. 2), so the end pages 29 and 59 are unverified.
