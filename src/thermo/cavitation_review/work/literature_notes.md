# Literature notes (extracted 2026-11-26)

These notes condense four literature passes made by subagents. Three read the user's Zotero PDFs; the fourth ran a web search with DOIs checked against Crossref.
- Extracted texts are in `data/literature_text/{lit_exp,lit_fund,lit_cfd}/`.
- Page numbers refer to the journal pages.
- [D] marks a number the extractor derived and checked; [I] marks its inference.
- Everything else is quoted from the paper.

## Experiments (lit_exp)

### Field, Dear & Ögren 1989 (JAP 65:533)
- The liquid is **12 wt% gelatine gel**, cast hot and stored for days, not water. Discs are 10, 23 and 32 mm across and 3 mm thick, held between glass plates.
- Projectile speed is 110±10 m/s. Imaging: Hadland Imacon camera, 1 µs between frames.
- Cavitation is reported only in Fig. 5 (10 mm drop, frame j, at F ≈ d/3 below the top).
- The 23 and 32 mm sequences stop before the waves focus.
- No tension, rise time or degassing is reported.

### Field et al. 2012 (Wear 290–291:154)
- Confirms the 12% gelatine.
- The Fig. 6 caption also labels the roughening at the interface next to the slider as cavitation.
- Cavitation is transient (a few µs or less) and is missed without µs framing.
- Gives water-hammer formulas only.

### Agrež et al. 2026 (Ultrason. Sonochem. 134:108121)
- Water type is not stated. Levitated ellipsoidal drops, 1.40–3.16 mm, impacted at 80–180 m/s.
- Imaging: HPV-X2 at 10 Mfps; shadowgraph 16 µm/px with 2.5 ns pulses.
- Bubbles appear 1.2–1.5 µs after impact.
- Threshold 140–150 m/s, stated inconsistently between cavitation and jetting.
- Their OpenFOAM VOF run has no cavitation model, Δx = 2 µm; the S2 wave reaches about −60 bar at 165 m/s.

### Sembian et al. 2016 (PoF 28:056102)
- Column 22 mm × 5 mm between windows. The bottom window is superhydrophobic-coated outside the column; water is syringe-injected; water type is not stated.
- Transmitted shock at Ma 2.4: 19.6 bar at sensor 2 and 7.89 bar at sensor 3.
  - Sensors sit 5 mm and 18 mm into the column and are 13 mm apart; diaphragm 5.54 mm, response time 1 µs.
  - Sembian's computed values are 19.1 and 11.4 bar.
- Simulated focal minima are −4.24 bar (Ma 1.75) and −23.29 bar (Ma 2.4).
  - Star-CCM+ VOF, Tait EOS, 1st-order implicit time, 440 cells/D.
  - The sensors cannot read negative pressure.
- Plexiglas windows nucleate bubbles at the wall; glass windows do not.
- Imaging: single-shot shadowgraph with a 4–6 ns laser pulse.

### Rosselló et al. 2023 (JFM 968:A19)
- Deionised, unfiltered water in a free-falling drop, R = 1.42 mm, hit by a laser-plasma shock.
- Onset is about −4.5 MPa, obtained by matching a simulated cumulative-minimum isobar to the cluster shape (OpenFOAM, Δx = 10 µm, no phase change).

### Coulombel & Denner 2026 (IJMF 194:105489)
- Single bubble modelled with Keller–Miksis under a sin² tension pulse of duration τ.
- Onset is defined as R > R_Ue, a transient Blake radius.
- The minimum onset tension over all nucleus sizes scales as τ^−β with ½ ≲ β ≲ ⅔: about 0.1 MPa at 1 µs and 10 MPa at 1 ns, for water.
- No experimental validation.

### Pan et al. 2017 (PNAS 114:8470)
- Criterion: Ca = (p_r − p_v)/(ρah) < 1.
- Assumes an incompressible column with ∂v/∂t ≫ convection, and zero tensile strength.
- Validated on distilled water, silicone oil and ethanol in tubes; time scale is ms.

## Fundamentals (lit_fund)

### CNT
- Barrier E_b = 16πσ³/[3(Psat−P)²]; nucleation probability Σ = 1 − exp(−ΓVτ).
- Herbert eqs. 12–13: Σ(P) = 1 − exp{−ln2·exp[ξ(P/Pcav − 1)]}, with measured ξ = 43–48 against a CNT prediction of about 95.

### Measured and computed thresholds
- **Homogeneous:**
  - Azouzi 2013 (quartz inclusions): about −120 MPa; Tolman δ = −0.047 nm; rates 2.5e11–3e14 m⁻³s⁻¹.
  - Menzl 2016 (MD, curvature-corrected CNT): −126 MPa; r* ≈ 1.1 nm; growth is viscous at the nanometre scale.
  - Magaletti 2021: −127.6 MPa at 25 °C; Vτ hardly matters.
- **Clean water:** about −25 MPa (acoustic, centrifuge, shock).
- **Gas content:**
  - Galloway: −0.1 MPa air-saturated, −20 MPa degassed.
  - Most acoustic experiments fall between +0.1 and −1 MPa because of nuclei (Caupin p.1008).
- **Tap water:** same centre of the probability curve, broader foot (Herbert).
- **Static pressure** of 0.5–5.6 MPa does not change Pcav or ξ.

### Statistical nuclei models (Herbert App. B)
- **Type II (deterministic, Blake-like):** dn/dP = αn0(P2−P)^(α−1)/(P2−P1)^α. Excluded for clean water because the probability curve does not depend on λ³.
- **Type I (barrier-lowering):** n0 = 1.4e7 mm⁻³ at 0.1 °C and 9.1e4 mm⁻³ at 80 °C; effective σ 14.7–11.1 mN/m.

### Blake threshold (Franc & Michel eq. 2.4)
- p_c = p_v − 4S/(3R_c).
- From 1 atm [D]: R0 = 2.5 nm gives −22 MPa; 1 µm gives −0.04 MPa.
- Seeded tunnels have about 1 activatable nucleus per cm³.
- Franc & Michel and Caupin give no R⁻⁴ law; for that, see Brennen and Khoo 2020.

### Relief time (Stan 2016)
- t90 = 0.353 ρ^½ K^−⅓ |p|^−⅙ n^−⅓.
- Reproduced [D] assuming: step load, inertial growth from R = 0, 10% relief through the bulk modulus.
- Fitted n_c = 1e-10 to 1e-9 mol/L, i.e. 6e16–6e17 m⁻³.
- Measured spall: −146, −137, −152 MPa at about 2 ns decompression.

### Histotripsy (Maxwell, Vlaisavljevich)
- The intrinsic threshold is independent of gas content.
- Fitted nuclei are 2–3 nm; their Laplace pressure makes the threshold sharp.
- The lower shock-scattering thresholds come from amplification by pre-existing bubbles [I].

### De Andrade 2021
- The "1.73 m³" V0 in the paper should be 1.73 mm³ [D].
- The "30–40 fs" quoted for Stan's experiment is the X-ray pulse length, not the decompression time.

## CFD practice (lit_cfd, 13 papers)

**None tests whether the focal negative pressure converges.** Their mesh studies use positive peaks, shock position, wall pressure or cloud size instead.

| Paper | Model | Resolution and validation | Key finding |
|---|---|---|---|
| BP&El-Rabii 2021 | No cavitation model; compares Pmin with −134 and −2.3 MPa | — | Ray theory gives a singular caustic flux. Onset Ms 1.7 (−2.3 MPa) or 5.0 (−134 MPa) for a sphere |
| BP&Schmidmayer 2023 | Gas fraction α_g = 1e−6; finite pressure relaxation μ | 800 cells/D; grid study on cloud radius only | μ = 3.5 calibrated on Sembian's cloud position (0.5 for Field's gel). The admissible μ range depends on the mesh. Mc ∈ [1.9, 2.0]. App. B gives the α_g sensitivity |
| Schmidmayer&BP 2023 | Same model; column vs. sphere | 400 cells/D | Pure water (no nuclei) does not cavitate. Onset M [1.8, 2.0] for the column, [2.0, 2.2] for the sphere |
| Damianos 2026 | Gas fraction 1e−6 to 1e−2; simultaneous p and T relaxation | Mesh study on a positive sensor peak | Only GVF ≈ 1e−3 with μ = 0.2–2 reproduces Sembian's 60% sensor attenuation. Nuclei-free models give sensor 3 ≈ 14 bar |
| Forehand 2023 | STAR-CCM+, Rayleigh–Plesset / Schnerr–Sauer; seeds 5e4 m⁻³, 0.7 µm | Mesh study on a positive peak | — |
| Kondo & Ando 2016 | One-way Gilmore bubbles in the Euler field | 200 cells/D | Field gel: −33 MPa; nucleation inside the −20 MPa contour |
| Wu 2018 | Threshold −100 to −115 MPa | 500–1500 cells/D; mesh study on the axial shock profile only | Focus at D/3 |
| Kyriazis 2018 | Barotropic model | — | Cannot sustain tension |
| Liu 2026a | Proxy p < p_sat | 3D | Onset 90–99 m/s for 0.9 mm drops |
| Liu 2026b | 2nd-order Rayleigh–Plesset with Blake R_c | n0 = 1.6e13, R0 = 1 µm, NCG 0.4 mol/m³ | — |
| Zhang 2025 | Barotropic model | — | — |
| Niu & Wang 2016 | Six-equation model, α_g = 1e−6 | — | — |
| Vozhakov 2025 | Review | — | Calls for onset thresholds |

## Web search: further literature (DOIs checked against Crossref)

**Status:** all items below were added to the "Cavitation Onset" Zotero collection on 2026-11-26 and were **read on 2026-11-26** (pass 5, next section). Corrections: Huneault & Higgins 2019 is a silicone-oil plate-impact study, not a review; the Zotero copy of Sobral 2024 is arXiv:2412.10332v1; the Marchiano PRL authors are Marchiano, Thomas & Coulouvrat.

**Spall of water and liquids**
- Bogach & Utkin 2000, 10.1007/BF02466877. Water strength falls from 46 to 22 MPa as the compression amplitude rises from 150 to 1050 MPa, with a weak strain-rate effect (abstract).
- Sosikov 2008, 10.1134/S1063776108050087. Near 0 °C, strongly rate dependent.
- Kuksin 2010, 10.1103/PhysRevB.82.174101. MD-calibrated nucleation-and-growth model giving P_s(ε̇).
- Grady 1988, 10.1016/0022-5096(88)90015-4. Energy-based P_s(ε̇).
- Kedrinskii 2005 (book). Rarefaction cavitation with a nuclei spectrum.
- Huneault & Higgins 2019, 10.1063/1.5093028. Review of liquid spall data.

**Nuclei**
- Brennen, ch. 1–2.
- Khoo 2020, 10.1007/s00348-019-2843-x. Measured nuclei spectra.
- Mancia 2021, 10.1016/j.ultrasmedbio.2020.12.007. Nucleus size distribution at the intrinsic threshold.
- Mørch 2015, 10.1098/rsfs.2015.0006.
- Holland & Apfel 1989, 10.1109/58.19152.

**Focusing**
- Sturtevant & Kulkarny 1976, 10.1017/S0022112076001559.
- Marchiano et al. 2003, JASA 10.1121/1.1610459 and PRL 10.1103/PhysRevLett.91.184301. Amplitude at a caustic vs. rise time.
- Field, Lesser & Dear 1985, 10.1098/rspa.1985.0096.
- Reese 2024, 10.1016/j.ijmultiphaseflow.2024.104822.

**Models**
- Maeda & Colonius 2018, 10.1016/j.jcp.2018.05.029. Subgrid bubbles that converge under refinement.
- Hsiao & Chahine 2005, 10.1115/1.1852476. Discrete nuclei.
- Pardo-Vigil 2026, 10.1016/j.ijmultiphaseflow.2026.105807. Transported nuclei activation.
- Cai 2016, 10.1021/acs.jpclett.5b02798. Temporal and spatial scales are equivalent (MD).

**Validation candidates**
- Sobral 2024, 10.1063/5.0243186 (arXiv version in Zotero). Impulsively accelerated column; 1D.
- Kiyama 2016, 10.1017/jfm.2015.690. Test-tube water hammer.
- Also in Zotero: "Classifying acoustic cavitation with machine learning trained on multiple physical models" and "Limiting negative pressure of water".

## Pass 5 (2026-11-26): spall, accelerated columns, focusing, nuclei, nuclei models

Five subagents, 25 PDFs. The full notes, with every number and its page, are in `data/literature_text/pass5_notes/{spall,column,focus,nuclei,models}.md`; extracted texts in `data/literature_text/{lit_spall,lit_focus,lit_nuclei}/`. Key quotes were spot-checked against the texts by the main session. Conventions as above ([D] derived and checked by the extractor, [I] inference).

### Spall of water (planar plate impact, VISAR)
- **Bogach & Utkin 2000 (JAMTP 41:752).**
  - Setup: Al striker 0.2–0.4 mm at 200–600 m/s → PMMA 2 mm → water h_w = 2/4/8 mm → 7 µm Al foil → air; distilled water at 20 °C (test 3: tap water); VISAR ±2 m/s, ≈5 ns (p. 753).
  - Reduction: P_s = ½ρ0c0ΔW, with ΔW = W0 − W_m; ε̇ = Ẇ/(2c0) on the unloading part; no nonlinear correction (p. 753).
  - Table 1 (p. 753):
    - tests 2, 3 (tap), 5, 6, 7: P_s = 42.0, 41.0, 46.0, 44.0, 39.0 MPa at ε̇ = 9, 5, 5, 14, 10 ×10⁴ s⁻¹;
    - test 8 (W0 = 1403 m/s): 22.5 MPa;
    - test 4: > 38 MPa (lower bound).
  - The P0 column is acoustic (ρ0c0W0/2); the true Hugoniot pressures are ≈ 171–608 MPa and ≈ 2.07 GPa for test 8 [D]. Use W0, not P0, to set up a run.
  - Tap water = distilled; ε̇ has "little effect" (abstract). The spall-pulse front is "very steep" (p. 754).
  - Viscous heterogeneous model gives P_s ∝ √ε̇, which the data contradict (p. 755).
  - CNT form P_s ≈ A/√ln(B/ε̇), eq. 5 (p. 756). The printed A = 110 MPa, B = 10¹⁶ s⁻¹ gives 22 MPa; the drawn curve needs B ≈ 10⁸ s⁻¹ [D].
  - The amplitude drop (46 → 22.5 MPa at ≈ 2 GPa) is not explained by the mean temperature rise (≈ 10 K); they propose hot spots from collapsing pores (pp. 756–757).
- **Sosikov, Utkin & Fortov 2008 (JETP 106:905).**
  - Same technique at 0.7 °C, 8 mm samples.
  - P_s rises from 20 to 50 MPa for ε̇ = 1.8–5.2×10⁴ s⁻¹ (abstract). Steady CNT forms cannot fit this (p. 908).
  - Spall-pulse rise ≈ 30 ns (p. 907).
  - Table 1 (p. 905) compiles water strengths:
    - Briggs centrifuge: 27.7 MPa at 10 °C;
    - shock: 40 MPa at 25 °C;
    - acoustic: 21 MPa at 30 °C;
    - inclusions: 140 MPa.
  - NASG cannot represent α < 0 below 4 °C [I].
- **Huneault & Higgins 2019 (JAP 125:245903; arXiv pages).**
  - Silicone (PDMS) oils of 0.05–29 Pa s, degassed; gas gun; PDV.
  - Full shot list, Table III (p. 7).
  - Mean P_s 22.6–22.8 MPa, independent of ε̇ (0.6–4.5×10⁴ s⁻¹), shock pressure (≤ 0.77 GPa) and viscosity over 2.8 decades (p. 6).
  - Water compilation, Table IV (p. 10): bullet-piston 0.9–1.8 MPa vs plate impact 22.5–46 MPa.
- **Kuksin et al. 2010 (PRB 82:174101).**
  - Lennard-Jones MD (scaled to hexane), no water fit.
  - CNT with flat γ underestimates J by orders of magnitude; the fit needs Tolman δ and J0 ×3·10⁵ (p. 174101-4).
  - Rayleigh–Plesset reproduces the MD void growth; the viscous law has the "wrong asymptotics" (p. 174101-6).
  - Nucleation-and-growth (NAG) model: V_cav = ∫v(t−τ)J[P(τ)]V dτ; spall when V̇_cav/V0 = ε̇.
    - Neglecting growth overestimates P_s by ≈ 20 %.
    - The dominant voids are born at ≈ 0.8 t_sp (p. 174101-7).
  - Analytic law P_sp ∝ b/√ln(B/ε̇) (p. 174101-8). "an order of magnitude change in strain rate changes spall strength just by several percent".
- **Grady 1988 (JMPS 36:353).**
  - Energy-limited spall: P_s = (6ρ²c³γε̇)^{1/3} (eq. 34), or (2ηρc²ε̇)^{1/2} in the viscous limit (eq. 37).
  - This gives 2.4–5.1 MPa at 10⁴–10⁵ s⁻¹ for water [D], 8–17× below plate impact. Plate-impact water spall is therefore nucleation-limited, not energy-limited.
  - Water data in Table 4 (p. 375): 1–1.7 MPa (bullet-piston).
- **Kedrinskii 2005 (book; Ch. 6 pp. 223–267, §7.2).**
  - Nuclei in distilled water: R ≈ 1.5 µm; spectrum eq. 6.1 with N ≈ 10⁵–10⁶ cm⁻³ (pp. 227–228); gas volume fraction k0 ≈ 10⁻¹² (distilled) to 10⁻⁸ (fresh tap) (p. 307).
  - Visibility time t_v = R_v/√(2|p|/3ρ) is inertial and independent of R0 [D]; a Blake-type cut-off at 4.3 µm (p. 233).
  - The tension rise time controls the attainable tension (Fig. 6.8, p. 235): underwater explosion −17 MPa for a 0.1 µs front, −3 MPa for 1 µs.
  - Accelerated tube (§6.1.5, pp. 236–238):
    - ramp law p ≈ −ρ0(a²R0³/3k0)^{2/5}t*^{−2/5};
    - with k0 = (4π/3)NR0³ it depends on N only [D];
    - e-fold relaxation t_cav ≈ 14.3(k0R0²/a²)^{1/4} ≈ 0.06 µs [D].
  - Thresholds vs pulse duration in distilled water, Table 6.2 (p. 266): 6.5 → 1.8 MPa for 2.9 → 6 µs. An incubation-time fit is given (eq. 6.11).

### Accelerated columns and centrifuge
- **Sobral et al. 2024 (PoF 36; arXiv:2412.10332, arXiv pages).**
  - Apparatus: vertical polycarbonate tube, 38.1 mm ID, 310 mm long; Al piston driven by N2; closed gas pocket on top; water height h = 100–200 mm (p. 3).
  - Water: distilled, degassed in situ at ≈ 1 kPa; gas content and temperature not measured (p. 3).
  - Wave speed: the tube is compliant (Korteweg β = 11), so c = 430 m/s predicted (eq. 13, p. 6) and 436 m/s measured (p. 9). ρcv reproduces the measured peaks [D].
  - Load: rise ≈ 0.7 ms; peak 1–6 MPa; acceleration up to 9×10⁴ m/s² at turnaround (pp. 3, 7–8).
  - Onset: 0.4–1 ms after turnaround, mid-column, after a second downward rarefaction (pp. 7–10). The wall sensor at 213 mm reads ≈ −0.04 MPa (smoothed, Fig. 6b [I]); the sensor at 125 mm never goes negative.
  - "likely heterogeneous nucleation" (p. 12).
  - Ca < 1 fails because loading time ≈ 2h/c (Fig. 11, p. 11).
  - Their spring–mass model with a 0 or −1 bar threshold reproduces the phase map (Figs. 12–13).
  - Missing for a reproduction: piston mass and valve area (data "available upon request", p. 14).
- **Kiyama et al. 2016 (JFM 787:224).**
  - Test-tube impact; gas-saturated 10 cSt silicone oil; 30 repeats per condition.
  - Cavitation probability 0 / 43 / 100 / 30 / 60 % for L = 15–30 / 45 / 60 / 75 / 90 mm; degassed at 60 mm: 6.7 % (Table 1, p. 229).
  - The probability is non-monotonic in K. About 80 % of the events are near the bottom (p. 229).
  - Linear tension ≈ ρcU0 ≈ 1.6 MPa [D].
- **Briggs 1950 (JAP 21:721).**
  - Centrifuge Z-tube; boiled distilled water in Pyrex.
  - −27.7 MPa maximum at 10 °C; ≈ −27 MPa at 20 °C; −0.2 MPa/K from 25 to 50 °C; collapse below 5 °C (p. 721, Fig. 1).

### Focusing
- **Marchiano, Coulouvrat & Grenon 2003 (JASA 114:1758).**
  - For a fold caustic hit by a shock, the linear solution is singular: "power −1/6 on the geometrical caustic", logarithmic on the lit side. "As the exact mathematical solution is singular, the numerical one does not converge with grid refinement" (p. 1763, Fig. 5).
  - The nonlinear Tricomi equation converges.
  - Guiraud similitude μ^{1/5}p_max = 1.76 (eqs. 18–22, Fig. 11, p. 1765). In dimensional form p_max/p_ref = 1.76[ρc²z_ref/(βp_ref R_cau)]^{1/5}, independent of rise time [D].
- **Marchiano, Thomas & Coulouvrat 2003 (PRL 91:184301).**
  - Water-tank fold caustic at 1 MHz; the linear Airy field is reproduced.
  - The nonlinear waveforms (μ = 0.28) match the nonlinear Tricomi solution with no free parameter.
- **Sturtevant & Kulkarny 1976 (JFM 73:651).**
  - Weak shocks in air at reflector foci. "for thin shocks nonlinearity limits wave amplitudes before linear diffraction effects do" (p. 655).
  - Peak gain ≈ 4.8 / 3.1 / 2.5 at M_s = 1.1 / 1.2 / 1.3 (Figs. 9–10 [I]).
- **Field, Lesser & Dear 1985 (Proc. R. Soc. A 401:225; scanned).**
  - 12 % gelatine wedges.
  - Cavitation only behind the tension wave reflected at the free edge (Fig. 12, p. 237) and from crossing relief waves (p. 243). No tension values.
- **Reese, Ohl & Rosselló 2024 (IJMF 175:104822).**
  - 2.84 mm drop, laser shock; the rarefaction refocuses near the far surface (pp. 1–3).
  - OpenFOAM with 10 µm cells in the drop; no nucleation model; threshold ≈ −4.5 MPa reused from Rosselló 2023 (p. 3).
  - No mesh study at the focus; colour bar saturated at ±10 MPa.
- **Exponents.**
  - Linear gain vs front width w: fold ∝ w^{−1/6} (JASA p. 1763).
  - Cusp ∝ w^{−1/4} and line focus ∝ w^{−1/2}: catastrophe-theory values [I], not in these papers.
  - Our disk exponent of 0.36 lies between cusp and line focus.

### Nuclei and thresholds
- **Brennen 2013, ch. 1–2.**
  - CNT eqs. 1.4–1.10 (pp. 8–11).
  - Free-stream nuclei follow N(R) ∝ R⁻⁴ for R > 5 µm; N ≈ 10⁸–10¹³ m⁻⁴ for 1 µm–1 mm (Fig. 1.8, p. 17).
  - Blake threshold p_c = p_v − 4S/(3R_c) (eqs. 2.45–2.47, pp. 40–41), quasi-static (p. 42).
  - Inertial growth Ṙ → [2(p_v − p∞)/3ρ]^{1/2} (eq. 2.33, p. 38).
  - Acceleration time t_A (eq. 2.35). Thermal limit t_c1 = Δp/(ρΣ²) (eq. 2.61): ≫ 1 s for MPa tension at 20 °C [D].
- **Holland & Apfel 1989 (IEEE UFFC 36:204).**
  - The threshold tends to Blake for R0 → 0 or f → 0 (p. 204).
  - Laplace start-up delay Δt_σ ≈ [2σ/(P_A − P_B)][2(P_A − P_B)/3ρ]^{−1/2} (eq. 7, p. 205): ≈ 6 ns at 1 MPa overdrive, 0.18 µs at 0.1 MPa [D].
- **Mancia et al. 2021 (UMB 47:1024).**
  - 88 single-bubble shots at 24 MPa (water deionised, 2 µm filtered, 4 % gas).
  - Inferred nucleus R0 = 2.33–4.99 nm; log-normal; lower bound 2.32 nm from Blake (eqs. 5–6, pp. 1028–1029).
  - 40 % gas gives the same threshold and R0 3.6 nm (p. 1029).
  - This is the distribution of the activated nucleus, not of the water's n(R) [I].
- **Khoo et al. 2020 (Exp. Fluids 61:34; manuscript pages).**
  - Cavitation susceptibility meter (CSM) in tunnels; cumulative count vs critical tension is a power law (p. 4).
  - ∂C/∂d ∝ dⁿ with n ≈ −6.2 on average (range −3.4 to −12.9), measured at 0.5–5 µm (p. 18). Across techniques the index is "about −4" (Fig. 23).
  - Counts vary ±1 decade over two years and are history dependent (pp. 8–15).
- **Mørch 2015 (Interface Focus 5:20150006).**
  - Nuclei are skin- or crevice-stabilised gas voids; "tensile strength … depends … on the pressure–time history" (abstract).
  - Prior compression raises the strength (drop tower: 1–3 → 5–8 bar; ≈ 23 bar after a 1.7 ms compression). The strength reverts once tension sets in (pp. 11–12).
  - Arora: a 240 bar shock suppressed the nuclei of smooth particles (p. 4).
- **Cai et al. 2016 (JPCL 7:806; manuscript pages).**
  - MD: P = 1 − exp[−(N/ε̇)∫J dε] (eq. 4); strength depends only on ζ = ε̇/N (eq. 5). This supports the Vτ formulation.
  - Strength drops by ≈ 40 % over ≈ 20 decades of ζ (Cu, Fig. 4).
- **Derived by the extractor (to be verified in step 3).**
  - A spectrum n(R) ∝ R^{−β} with |T| ∝ 1/R gives n_act ∝ |T|^{β−1}: m ≈ 3 for β = 4, m ≈ 5.2 for Khoo's mean.
  - CNT has a local exponent 2ΔG*/kT ≈ 80–90.
  - Convergence of ∫n_act(p_min)dA in 2D requires a·m < 2, with the peak ∝ N^a.

### Nuclei-population CFD models
- **Pardo-Vigil et al. 2026 (IJMF 202:105807).**
  - Transported bubble number density n (eq. 9) and a history variable n0 (eq. 53).
  - Power-law spectrum N(R) = a/R^b (eq. 33). Blake activation radius R0,min(p) (eq. 41); equilibrium active count n_eq(p) (eq. 42).
  - Activation source ρ dn_eq/dp Dp/Dt (eq. 50). Limiters prevent deactivation and double activation (eqs. 51–55, pp. 8–9), so n0 = n_eq(min p along the path) [I].
  - Growth: Rayleigh velocity in a Schnerr–Sauer source (eq. 17); rate ∝ n^{1/3} [D].
  - Deplete water (n = 2.3×10⁵ m⁻³) sustains ≈ −28 kPa without vapour (p. 29).
  - Mesh study (GCI) of the drag only (pp. 15–17). Wall nucleation is divided by the wall-cell thickness (eq. 65), hence mesh dependent.
- **Maeda & Colonius 2018 (JCP 371:994).**
  - Euler–Lagrange point bubbles with a Gaussian kernel of width h.
  - Convergence requires {R_b, Δ} ≤ h < L_b, the inter-bubble spacing (eq. 32, p. 1000).
  - The far-field pressure must exclude the bubble's own scattered field (eq. 31, App. C).
  - No activation model.
- **Hsiao & Chahine 2005 (JFE 127:55).**
  - One-way Lagrangian nuclei; Blake-type activation (eq. 13); spectrum β = 2.5–4 (p. 59).
  - Inception is an acoustic event rate, so it depends on sampled volume and time (Fig. 9, p. 60; Table 2, p. 63).
- **Gatica et al. 2025 (PoF 37:037116).**
  - Single-bubble RP, KM and Gilmore models with four stable/transient criteria. They disagree often; the ML ensemble reaches 82 % accuracy (Table III).
  - Low relevance; Blake R_crit (eq. 10) is the common criterion.

### What this changes for the plan (main session)
1. **Spall gives the clean-water µs strength of shocked water: 39–46 MPa at 20 °C**, rate-insensitive, the same for tap and distilled water. It is higher than our λ = 1 value (−29.6 MPa at 20 °C). These are acoustic-formula values; the true tension at the spall plane must come from a simulation of the shot [I]. This is the first quantitative test of the CNT branch at shock time scales.
2. **Sobral and Kiyama test the gas-nuclei branch**, not CNT. Sobral needs an effective wave speed of 430 m/s (compliant tube) and the piston history. Kiyama gives probabilities, hence ΔN = −ln(1 − P) directly.
3. **The focus literature confirms the diagnosis of §6**: a linear or near-linear focus of a sharp front has no converged peak (Marchiano JASA p. 1763); a physical width (nonlinear spreading, w ≈ βΔpL/ρc²) bounds it.
4. **Relief**:
   - The spall-pulse rise (≈ 30 ns at 20–50 MPa) bounds the local relief time. With the inertial relief law this needs ≳ 10⁶–10⁷ activated nuclei per cm³ [D, spall agent], far more than the gas-nuclei inventory (10⁵–10⁶ cm⁻³, Kedrinskii). This is consistent with nucleation supplying the sites.
   - Three relief-time prefactors are in circulation: Stan's 0.353 (10 % relief), 0.760 (constant Ṙ until α = |p|/K) and 1.066 (Ṙ decaying with the relieved tension). Step 3 must settle this.

## Pass 6 (2026-11-26): cavitation line (MD), transient onset thesis, MD ultrasound, cluster thresholds
Full notes: `data/literature_text/pass5_notes/pass6.md`; texts in `data/literature_text/lit_pass6/`.
- **P. Lamas et al. 2023 (JCP 158:124504).** TIP4P/2005 cavitation line by brute force and seeding.
  - Tolman δ = 0.1 nm, temperature independent (p. 124504-6). The capillarity CNT underestimates J by 6 orders (p. -7).
  - Cavitation pressure: −41/−44 MPa at 450 K, −7.6/−8.5 MPa at 550 K for J = 10¹⁰/10¹⁵ m⁻³s⁻¹ (p. -8), and −126 MPa at 296.4 K (Menzl).
  - Low-temperature experiments of all techniques (Berthelot, centrifuge, acoustic, shock-wave fibre-optic hydrophone of Wurster 1995 at ≈ −27 MPa) form "a cloud located at around −25 MPa" that the authors attribute to heterogeneous nucleation (p. -8, Fig. 8).
  - [D, extractor] At our J* = 1/(2.4e-18 m³s), capillarity CNT with real σ gives −173 MPa at 293 K, and the Tolman recipe gives −121 MPa.
  - Our λ = 1 (−29.6 MPa) corresponds to σ_eff = 0.307σ. This is De Andrade's Ψ(293 K) = 0.4869 − 6.14e-4·293 = 0.307 (checked by the main session), i.e. the fitted intrinsic population, not the homogeneous limit.
  - On this baseline Bogach's 39–46 MPa needs λ = 1.20–1.34 [D]; a smaller Vτ cannot do it (9–12 decades) [D].
- **Coulombel 2025 (MASc thesis, Polytechnique Montréal).**
  - Onset: R > R_Ue(t), the transient unstable equilibrium radius (eqs. 2.52, 4.9).
  - Blake is an upper bound for a sudden drop (p. 63) and a lower bound for a pulse (pp. 67–68). For τ/t_i ≥ 100 onset equals Blake (Fig. 5.1).
  - Two bubbles: a larger neighbour delays the smaller one, raising the critical tension by up to ≈ 30 % for a pulse (pp. 66, 75–76).
  - No experiments. Sobral is cited only in the introduction (p. 19), with no data; likewise in Coulombel & Denner 2026.
- **Lin et al. 2025 (Ultrason. Sonochem. 120:107445).** nm-box MD; no threshold; Vτ about 15 decades from ours. Not usable.
- **Shen et al. 2025 (Ultrason. Sonochem. 119:107414).** Gassy continuous-wave ultrasonic thresholds of 0.03–2 MPa. Out of scope.
- **Gdańsk 2006 presentation.** No attachment; not read.
