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

## 6. BibTeX

```bibtex
@article{Saurel2008,
  author={Saurel, Richard and Petitpas, Fabien and Abgrall, R{\'e}mi},
  title={Modelling phase transition in metastable liquids: application to cavitating and flashing flows},
  journal={Journal of Fluid Mechanics}, volume={607}, pages={313--350}, year={2008},
  doi={10.1017/S0022112008002061}}
@article{Saurel2009,
  author={Saurel, Richard and Petitpas, Fabien and Berry, Ray A.},
  title={Simple and efficient relaxation methods for interfaces separating compressible fluids, cavitating flows and shocks in multiphase mixtures},
  journal={Journal of Computational Physics}, volume={228}, number={5}, pages={1678--1712}, year={2009},
  doi={10.1016/j.jcp.2008.11.002}}
@article{Zein2010,
  author={Zein, Ali and Hantke, Maren and Warnecke, Gerald},
  title={Modeling phase transition for compressible two-phase flows applied to metastable liquids},
  journal={Journal of Computational Physics}, volume={229}, pages={2964--2998}, year={2010},
  note={Not in index; reference as printed in Pelanti and Shyue 2014}}
@article{LeMetayer2013,
  author={Le M{\'e}tayer, Olivier and Massoni, Jacques and Saurel, Richard},
  title={Dynamic relaxation processes in compressible multiphase flows. Application to evaporation phenomena},
  journal={ESAIM: Proceedings}, volume={40}, pages={103--123}, year={2013},
  doi={10.1051/proc/201340007}}
@article{Pelanti2014,
  author={Pelanti, Marica and Shyue, Keh-Ming},
  title={A mixture-energy-consistent six-equation two-phase numerical model for fluids with interfaces, cavitation and evaporation waves},
  journal={Journal of Computational Physics}, volume={259}, pages={331--357}, year={2014},
  doi={10.1016/j.jcp.2013.12.003}}
@article{Chiapolino2017a,
  author={Chiapolino, Alexandre and Boivin, Pierre and Saurel, Richard},
  title={A simple and fast phase transition relaxation solver for compressible multicomponent two-phase flows},
  journal={Computers \& Fluids}, volume={150}, pages={31--45}, year={2017},
  doi={10.1016/j.compfluid.2017.03.022}}
@article{Chiapolino2017b,
  author={Chiapolino, Alexandre and Boivin, Pierre and Saurel, Richard},
  title={A simple phase transition relaxation solver for liquid--vapor flows},
  journal={International Journal for Numerical Methods in Fluids}, volume={83}, number={7}, pages={583--605}, year={2017},
  doi={10.1002/fld.4282}}
@incollection{Flatten2018,
  author={Fl{\aa}tten, Tore and Pelanti, Marica and Shyue, Keh-Ming},
  title={A Numerical Model for Three-Phase Liquid--Vapor--Gas Flows with Relaxation Processes},
  booktitle={Theory, Numerics and Applications of Hyperbolic Problems II},
  editor={Klingenberg, Christian and Westdickenberg, Michael},
  series={Springer Proceedings in Mathematics \& Statistics}, volume={237},
  pages={423--435}, publisher={Springer}, year={2018},
  doi={10.1007/978-3-319-91548-7_32}}
@article{Pelanti2019,
  author={Pelanti, Marica and Shyue, Keh-Ming},
  title={A numerical model for multiphase liquid--vapor--gas flows with interfaces and cavitation},
  journal={International Journal of Multiphase Flow}, volume={113}, pages={208--230}, year={2019},
  doi={10.1016/j.ijmultiphaseflow.2019.01.010}}
@article{DeLorenzo2019,
  author={De Lorenzo, M. and Lafon, Ph. and Pelanti, M.},
  title={A hyperbolic phase-transition model with non-instantaneous {EoS}-independent relaxation procedures},
  journal={Journal of Computational Physics}, volume={379}, pages={279--308}, year={2019},
  doi={10.1016/j.jcp.2018.12.002}}
@article{Pelanti2022,
  author={Pelanti, Marica},
  title={Arbitrary-rate relaxation techniques for the numerical modeling of compressible two-phase flows with heat and mass transfer},
  journal={International Journal of Multiphase Flow}, volume={153}, pages={104097}, year={2022},
  doi={10.1016/j.ijmultiphaseflow.2022.104097}}
@article{Neron2023,
  author={Neron, Loann and Saurel, Richard and Chiapolino, Alexandre and Fraysse, Fran{\c{c}}ois},
  title={Relaxation method for {Mie--Gr{\"u}neisen} type equations of state},
  journal={Physics of Fluids}, volume={35}, number={11}, pages={116112}, year={2023},
  doi={10.1063/5.0169781}}
@article{Bibal2024,
  author={Bibal, M. and Deferrez, M. and Tanguy, S. and Urbano, A.},
  title={A compressible solver for two phase-flows with phase change for bubble cavitation},
  journal={Journal of Computational Physics}, volume={500}, pages={112750}, year={2024},
  doi={10.1016/j.jcp.2023.112750}}
@article{Caze2024,
  author={Caz{\'e}, Joris and Petitpas, Fabien and Daniel, Eric and Queguineur, Matthieu and Le Martelot, S{\'e}bastien},
  title={Modeling and simulation of the cavitation phenomenon in turbopumps},
  journal={Journal of Computational Physics}, volume={502}, pages={112817}, year={2024},
  doi={10.1016/j.jcp.2024.112817}}
@misc{Orlando2025,
  author={Orlando, Giuseppe and Haegeman, Ward and Pelanti, Marica and Massot, Marc},
  title={A robust computational framework for the mixture-energy-consistent six-equation two-phase model with instantaneous mechanical relaxation terms},
  year={2025}, eprint={2509.26284}, archivePrefix={arXiv}, primaryClass={math.NA}}
@article{Chiapolino2025,
  author={Chiapolino, Alexandre and Saurel, Richard},
  title={Relaxation method for detonations in condensed explosives with pressure--temperature-equilibrium models and {Mie--Gr{\"u}neisen} type equations of state},
  journal={Physics of Fluids}, volume={37}, number={1}, pages={016135}, year={2025},
  doi={10.1063/5.0248890}}
@article{Pelanti2026,
  author={Pelanti, Marica},
  title={Numerical relaxation techniques for mass transfer in three-phase liquid-vapor-gas flows},
  journal={Computers \& Fluids}, volume={305}, pages={106893}, year={2026},
  doi={10.1016/j.compfluid.2025.106893}}
@article{Sirianni2026,
  author={Sirianni, Giuseppe and Re, Barbara},
  title={Efficient solution of mechanical and thermo-chemical finite-rate relaxation for compressible liquid-vapor flows under arbitrary equations of state},
  journal={Journal of Computational Physics}, volume={545}, pages={114467}, year={2026},
  doi={10.1016/j.jcp.2025.114467}}
@article{Singhal2002,
  author={Singhal, Ashok K. and Athavale, Mahesh M. and Li, Huiying and Jiang, Yu},
  title={Mathematical Basis and Validation of the Full Cavitation Model},
  journal={Journal of Fluids Engineering}, volume={124}, number={3}, pages={617--624}, year={2002},
  doi={10.1115/1.1486223}}
@inproceedings{SchnerrSauer2001,
  author={Schnerr, G. H. and Sauer, J.},
  title={Physical and numerical modeling of unsteady cavitation dynamics},
  booktitle={4th International Conference on Multiphase Flow (ICMF 2001)}, address={New Orleans}, year={2001},
  note={Not in index; reference as printed in Pardo-Vigil et al. 2026 and Liu et al. 2026}}
@inproceedings{Zwart2004,
  author={Zwart, P. J. and Gerber, A. G. and Belamri, T.},
  title={A two-phase flow model for predicting cavitation dynamics},
  booktitle={5th International Conference on Multiphase Flow (ICMF 2004)}, address={Yokohama, Japan}, year={2004},
  note={Not in index; reference as printed in Liu et al. 2026}}
@article{LiuJ2026,
  author={Liu, Jianhao and Wang, Lianzhou and Liu, Xinyu},
  title={Implementation and validation of a cavitation model with bubble inertia second-order term and non-condensable gas effects},
  journal={International Journal of Multiphase Flow}, volume={195}, pages={105524}, year={2026},
  doi={10.1016/j.ijmultiphaseflow.2025.105524}}
@article{Brandao2020,
  author={Brandao, Filipe L. and Bhatt, Mrugank and Mahesh, Krishnan},
  title={Numerical study of cavitation regimes in flow over a circular cylinder},
  journal={Journal of Fluid Mechanics}, volume={885}, pages={A19}, year={2020},
  doi={10.1017/jfm.2019.971}}
@article{PardoVigil2026,
  author={Pardo-Vigil, A. and Pandal, A. and Gonz{\'a}lez P{\'e}rez, J.},
  title={Nuclei activation and bubble population dynamics in cavitation: A comprehensive two-equation model},
  journal={International Journal of Multiphase Flow}, volume={202}, pages={105807}, year={2026},
  doi={10.1016/j.ijmultiphaseflow.2026.105807}}
@article{Hsiao2005,
  author={Hsiao, Chao-Tsung and Chahine, Georges L.},
  title={Scaling of Tip Vortex Cavitation Inception Noise With a Bubble Dynamics Model Accounting for Nuclei Size Distribution},
  journal={Journal of Fluids Engineering}, volume={127}, number={1}, pages={55--65}, year={2005},
  doi={10.1115/1.1852476}}
@article{Maeda2018,
  author={Maeda, Kazuki and Colonius, Tim},
  title={Eulerian--Lagrangian method for simulation of cloud cavitation},
  journal={Journal of Computational Physics}, volume={371}, pages={994--1017}, year={2018},
  doi={10.1016/j.jcp.2018.05.029}}
@article{Coulombel2026,
  author={Coulombel, Pierre and Denner, Fabian},
  title={Cavitation onset in transient pressure fields},
  journal={International Journal of Multiphase Flow}, volume={194}, pages={105489}, year={2026},
  doi={10.1016/j.ijmultiphaseflow.2025.105489}}
@article{Gatica2025,
  author={Gatica, T. and van 't Wout, E. and Haqshenas, R.},
  title={Classifying acoustic cavitation with machine learning trained on multiple physical models},
  journal={Physics of Fluids}, volume={37}, pages={037116}, year={2025},
  doi={10.1063/5.0255579}}
@article{Shen2025,
  author={Shen, Xiaozhuo and Wu, Pengfei and Lin, Weijun},
  title={Numerical simulation of cavitation threshold in water and viscoelastic medium based on bubble cluster dynamics},
  journal={Ultrasonics Sonochemistry}, volume={119}, pages={107414}, year={2025},
  doi={10.1016/j.ultsonch.2025.107414}}
@article{Kuksin2010,
  author={Kuksin, A. Yu. and Norman, G. E. and Pisarev, V. V. and Stegailov, V. V. and Yanilkin, A. V.},
  title={Theory and molecular dynamics modeling of spall fracture in liquids},
  journal={Physical Review B}, volume={82}, pages={174101}, year={2010},
  doi={10.1103/PhysRevB.82.174101}}
@article{Stan2016,
  author={Stan, Claudiu A. and Willmott, Philip R. and Stone, Howard A. and others},
  title={Negative Pressures and Spallation in Water Drops Subjected to Nanosecond Shock Waves},
  journal={The Journal of Physical Chemistry Letters}, volume={7}, pages={2055--2062}, year={2016},
  doi={10.1021/acs.jpclett.6b00687}}
@article{Haller2002,
  author={Haller, K. K. and Ventikos, Y. and Poulikakos, D. and Monkewitz, P.},
  title={Computational study of high-speed liquid droplet impact},
  journal={Journal of Applied Physics}, volume={92}, number={5}, pages={2821--2828}, year={2002},
  doi={10.1063/1.1495533}}
@article{Sembian2016,
  author={Sembian, S. and Liverts, M. and Tillmark, N. and Apazidis, N.},
  title={Plane shock wave interaction with a cylindrical water column},
  journal={Physics of Fluids}, volume={28}, number={5}, pages={056102}, year={2016},
  doi={10.1063/1.4948274}}
@article{Niu2016,
  author={Niu, Yang-Yao and Wang, Hong-Wei},
  title={Simulations of the shock waves and cavitation bubbles during a three-dimensional high-speed droplet impingement based on a two-fluid model},
  journal={Computers \& Fluids}, volume={134--135}, pages={196--214}, year={2016},
  doi={10.1016/j.compfluid.2016.05.018}}
@article{Kondo2016,
  author={Kondo, Tomoki and Ando, Keita},
  title={One-way-coupling simulation of cavitation accompanied by high-speed droplet impact},
  journal={Physics of Fluids}, volume={28}, number={3}, pages={033303}, year={2016},
  doi={10.1063/1.4942894}}
@article{Xiang2017,
  author={Xiang, Gaoming and Wang, Bing},
  title={Numerical study of a planar shock interacting with a cylindrical water column embedded with an air cavity},
  journal={Journal of Fluid Mechanics}, volume={825}, pages={825--852}, year={2017},
  doi={10.1017/jfm.2017.403}}
@article{Wu2018,
  author={Wu, Wangxia and Xiang, Gaoming and Wang, Bing},
  title={On high-speed impingement of cylindrical droplets upon solid wall considering cavitation effects},
  journal={Journal of Fluid Mechanics}, volume={857}, pages={851--877}, year={2018},
  doi={10.1017/jfm.2018.753}}
@article{Kyriazis2018,
  author={Kyriazis, Nikolaos and Koukouvinis, Phoevos and Gavaises, Manolis},
  title={Modelling cavitation during drop impact on solid surfaces},
  journal={Advances in Colloid and Interface Science}, volume={260}, pages={46--64}, year={2018},
  doi={10.1016/j.cis.2018.08.004}}
@article{Oguri2018,
  author={Oguri, Ryota and Ando, Keita},
  title={Cavitation bubble nucleation induced by shock-bubble interaction in a gelatin gel},
  journal={Physics of Fluids}, volume={30}, number={5}, pages={051904}, year={2018},
  doi={10.1063/1.5026713}}
@article{Wu2019,
  author={Wu, Wangxia and Wang, Bing and Xiang, Gaoming},
  title={Impingement of high-speed cylindrical droplets embedded with an air/vapour cavity on a rigid wall: numerical analysis},
  journal={Journal of Fluid Mechanics}, volume={864}, pages={1058--1087}, year={2019},
  doi={10.1017/jfm.2019.55}}
@article{Marzbali2020,
  author={Marzbali, Mason and Dolatabadi, Ali},
  title={High-speed droplet impingement on dry and wetted substrates},
  journal={Physics of Fluids}, volume={32}, number={11}, pages={112101}, year={2020},
  doi={10.1063/5.0020977}}
@article{BiasioriPoulanges2021,
  author={Biasiori-Poulanges, Luc and El-Rabii, Hazem},
  title={Shock-induced cavitation and wavefront analysis inside a water droplet},
  journal={Physics of Fluids}, volume={33}, number={9}, pages={097104}, year={2021},
  doi={10.1063/5.0063827}}
@article{Wu2021,
  author={Wu, Wangxia and Liu, Qingquan and Wang, Bing},
  title={Curved surface effect on high-speed droplet impingement},
  journal={Journal of Fluid Mechanics}, volume={909}, pages={A7}, year={2021},
  doi={10.1017/jfm.2020.926}}
@article{Wu2022,
  author={Wu, Wangxia and Wang, Bing and Liu, Qingquan},
  title={Tandem cavity collapse in a high-speed droplet impinging on a 180$^\circ$ constrained wall},
  journal={Journal of Fluid Mechanics}, volume={932}, pages={A52}, year={2022},
  doi={10.1017/jfm.2021.1044}}
@article{BiasioriPoulanges2023,
  author={Biasiori-Poulanges, L. and Schmidmayer, K.},
  title={A phenomenological analysis of droplet shock-induced cavitation using a multiphase modeling approach},
  journal={Physics of Fluids}, volume={35}, pages={013312}, year={2023},
  doi={10.1063/5.0127105}}
@article{Schmidmayer2023,
  author={Schmidmayer, K. and Biasiori-Poulanges, L.},
  title={Geometry effects on the droplet shock-induced cavitation},
  journal={Physics of Fluids}, volume={35}, pages={063315}, year={2023},
  doi={10.1063/5.0151404}}
@article{Forehand2023,
  author={Forehand, R. W. and Nguyen, K. C. and Anderson, C. J. and Shannon, R. and Grace, S. M. and Kinzel, M. P.},
  title={A numerical assessment of shock--droplet interaction modeling including cavitation},
  journal={Physics of Fluids}, volume={35}, pages={023315}, year={2023},
  doi={10.1063/5.0136536}}
@article{Xu2023,
  author={Xu, S. and Fan, W. and Wu, W. and Wen, H. and Wang, B.},
  title={Analysis of wave converging phenomena inside the shocked two-dimensional cylindrical water column},
  journal={Journal of Fluid Mechanics}, volume={964}, pages={A12}, year={2023},
  doi={10.1017/jfm.2023.239}}
@article{Rossello2023,
  author={Rossell{\'o}, Juan Manuel and Reese, Hendrik and Raman, K. Ashoke and Ohl, Claus-Dieter},
  title={Bubble nucleation and jetting inside a millimetric droplet},
  journal={Journal of Fluid Mechanics}, volume={968}, pages={A19}, year={2023},
  doi={10.1017/jfm.2023.542}}
@article{Reese2024,
  author={Reese, Hendrik and Ohl, Claus-Dieter and Rossell{\'o}, Juan Manuel},
  title={Cavitation and jetting from shock wave refocusing near convex liquid surfaces},
  journal={International Journal of Multiphase Flow}, volume={175}, pages={104822}, year={2024},
  doi={10.1016/j.ijmultiphaseflow.2024.104822}}
@article{Sobral2024,
  author={Sobral, T. and Kokkalis, J. and Romann, K. and Nedi{\'c}, J. and Higgins, A. J.},
  title={Cavitation Onset in an Impulsively Accelerated Liquid Column},
  journal={Physics of Fluids}, year={2024}, doi={10.1063/5.0243186},
  note={Index copy is arXiv:2412.10332v1; DOI from the Crossref check in work/literature_notes.md}}
@article{Zhang2025,
  author={Zhang, Meng and Deng, Yueming and He, Houxin and Zhang, Zhuo and Wu, Chengkui and Lei, Xinyao and Wang, Haoyang and Lyu, Jie-Yao and Zhou, Shuai and Dong, Fangmian},
  title={Transient dynamics of shock-induced cavitation bubbles inside the spherical droplet},
  journal={Physics of Fluids}, volume={37}, pages={083378}, year={2025},
  doi={10.1063/5.0278637}}
@article{Ezzatneshan2025,
  author={Ezzatneshan, Eslam and Mohammadiha, Alireza and Akbari, Alireza},
  title={Shock Wave Impact on Tandem Droplets: Analyzing Cavitation and Pressure Wave Dynamics},
  journal={Journal of Aerospace Engineering}, volume={38}, number={6}, pages={04025085}, year={2025},
  doi={10.1061/JAEEEZ.ASENG-6320}}
@article{Vozhakov2025,
  author={Vozhakov, I. S. and Misyura, S. Y. and Morozov, V. S. and Piskunov, M. V. and Piskunova, A. E. and Orlova, E. G. and Mullyadzhanov, R. I.},
  title={High-speed droplet impact on solid surfaces: review on the prospects of modeling fluid flow},
  journal={Experiments in Fluids}, volume={66}, pages={65}, year={2025},
  doi={10.1007/s00348-025-03996-0}}
@article{Damianos2026,
  author={Damianos, Sotirios and Papoutsakis, Andreas and Karathanassis, Ioannis K. and Gavaises, Manolis},
  title={Effect of gas nuclei on the primary stage of shock--droplet interaction},
  journal={International Journal of Multiphase Flow}, volume={194}, pages={105478}, year={2026},
  doi={10.1016/j.ijmultiphaseflow.2025.105478}}
@article{LiuY2026,
  author={Liu, Yuhang and Xiao, Feng and Li, Fei and Xue, Yunfei and Tian, Baoxin and Li, Peibo and Wang, Hongbo},
  title={Simulation of high-speed droplet impact on surfaces considering compressibility and cavitation effects},
  journal={Physics of Fluids}, volume={38}, pages={107429}, year={2026},
  doi={10.1063/5.0354886}}
@article{Zhao2026,
  author={Zhao, Haojun and Wang, Wei and Xu, Sheng and Wang, Bing},
  title={Numerical analysis of the interaction between planar shock waves and cylindrical droplets containing a solid particle rod},
  journal={Physical Review Fluids}, volume={11}, pages={044301}, year={2026},
  doi={10.1103/gb42-zcpj}}
@article{ViqueiraMoreira2026,
  author={Viqueira-Moreira, M. and Dworzanczyk, A. R. and Langhorn, J. D. and Libeau, M. A. and Middlebrooks, J. B. and Parziale, N. J. and Brehm, C.},
  title={Shock structures and post-impact jetting in hypervelocity droplet impingement},
  journal={Shock Waves}, volume={36}, pages={31}, year={2026},
  doi={10.1007/s00193-026-01292-2}}
@article{Agrez2026,
  author={Agre{\v z}, Vid and Gonzalez-Avila, Silvestre Roberto and Horvat, Darja and Xie, Run-Ze and Zeng, Qingyun and Petkov{\v s}ek, Rok and Ohl, Claus-Dieter},
  title={Direct observation of shockwaves, cavitation, and jetting inside liquid droplets during high-speed impact},
  journal={Ultrasonics Sonochemistry}, volume={134}, pages={108121}, year={2026},
  doi={10.1016/j.ultsonch.2026.108121}}
@misc{Hao2026a,
  author={Hao, Hao and Charalambides, Maria N. and Hardalupas, Yannis and Sergis, Antonis and Taylor, Alex M. K. P.},
  title={An Analytical-Numerical Coupled Model of Liquid Droplet Impact on Solid Material Surfaces},
  year={2026}, eprint={2603.04119}, archivePrefix={arXiv}}
@misc{Hao2026b,
  author={Hao, Hao and Sergis, Antonis and Charalambides, Maria N. and Taylor, Alex M. K. P. and Hardalupas, Yannis},
  title={Influence of Droplet Morphology on Fluid Dynamics and Impact Erosion of Wind Turbine Blades},
  year={2026}, eprint={2610.23178}, archivePrefix={arXiv}}
```
