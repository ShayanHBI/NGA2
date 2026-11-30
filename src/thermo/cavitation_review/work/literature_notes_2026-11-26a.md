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

**Status:** all items below were added to the "Cavitation Onset" Zotero collection on 2026-11-26 and have **not been read yet**.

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
