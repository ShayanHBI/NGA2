# Liquid-column / tube cavitation onset: Sobral 2024, Kiyama 2016, Briggs 1950

Conventions: [D] = number I derived and checked (python, inputs stated); [I] = my inference or a value read off a figure; everything else is quoted from the paper. Page refs are to the copy read.

### Sobral, Kokkalis, Romann, Nedić, Higgins 2024 (Phys. Fluids 36, doi 10.1063/5.0243186)

**Version read:** the Zotero PDF (~/Zotero/storage/KNM2QBTF/) is the **arXiv preprint arXiv:2412.10332v1** (13 Dec 2024, "Dated: 16 December 2024"), 15 pages. All page numbers below are arXiv pages, not Phys. Fluids pages. The figure and equation numbers probably match the published version, but I have not checked that [I].

**Apparatus (p. 3, Fig. 1)**
- Vertical polycarbonate tube, H = 310 mm, ID 38.1 mm (1.5 in), wall 3.18 mm (1/8 in), aluminium end flanges. Aluminium piston 31.3 mm long with two lubricated rubber X-ring seals (p. 3). Piston mass not given in the text; a solid Al cylinder would be ≈ 0.096 kg [D, upper bound, ignores grooves].
- How the load is applied: a 500 mL N2 reservoir at p_r,0 (up to 20 bar; Fig. 12 uses 500–1400 kPa) discharges through a fast solenoid valve (Granzow E2B19-000) under the piston. The piston drives the water column upward and compresses a closed gas pocket above it, initially at p_t,0 = 1–100 kPa (p. 3). The volume below the piston is held at ≈ 1 kPa before firing.
- "Turnaround": the gas pocket reaches its maximum pressure and the column stops abruptly, "analogous to a water-hammer flow". Cavitation, when it happens, comes shortly after. One run lasts 15–30 ms (pp. 3, 7).
- Ranges (p. 3): peak velocity 7–16 m/s, acceleration 4 000–90 000 m/s², peak transient pressure 1–6 MPa. During compression a ≤ 7 000 m/s² and there is no cavitation. The peak a, up to 90 000 m/s², occurs at turnaround (p. 7). Water height h = 100–200 mm (p. 13); 129 experiments (p. 10).
- Rise time: "most of the increase in pressure in the gas volume occurs within one millisecond before turnaround … The pressure in the liquid column decreases as fast as it increased, less than one millisecond after turnaround" (p. 8). Read off Fig. 6b [I]: the gas pressure goes from ≈ 0.4 to 3.6 MPa between ≈ 14.9 and 15.6 ms (≈ 0.7 ms rise). The water pulse at 213 mm has FWHM ≈ 0.9 ms. The rate is ≈ 5 GPa/s, which is the ms regime, not ns–µs.
- Wave speed: Korteweg fluid–structure coupling β = 2κr/(Ez) = 11 (E = 2.4 GPa, z = 3.175 mm, r = 19.05 mm, κ = 2.2 GPa), so c = a_f/√(1+β) = 430 m/s with a_f = 1488 m/s (Eq. 13, p. 6). Measured between the two wall sensors: c = 436 m/s, "within 2%" (p. 9). Checked: β = 11.0, c = 429.5 m/s [D].
- Acoustic transit 2h/c at c = 430 m/s: 0.47 / 0.70 / 0.81 / 0.93 ms for h = 100 / 150 / 175 / 200 mm [D]. The authors state "∆t ≈ t_wave" (p. 11), so the loading is neither rigid-column nor impulsive.
- Water-hammer check: ρ c v = 1000·430·10.5 = 4.5 MPa against the measured p_t,max = 4.0 MPa (Fig. 4 case), and 3.58 MPa against 3.5 MPa (Fig. 6 case, v = 8.33 m/s) [D]. With a_f = 1488 m/s instead the estimate would be 15.6 MPa [D]. **Tube compliance sets the amplitude.**

**Liquid preparation (p. 3)**
- Distilled water, "degassed in situ by lowering the pressure to around 1 kPa for 2–5 minutes … repeated multiple times until no bubbles are visible". Dissolved-gas content is not measured. Temperature is not reported (room temperature [I]).
- The gas in the test section is not named (air from the vacuum line [I]). Reservoir and drive gas: N2. Water is the only liquid tested; it stands in as a surrogate for liquid metal in an MTF concept (p. 2).

**Diagnostics**
- Photron SA5 at 50 000 fps (20 µs per frame), 128×776 px, quoted as "4 mm/pixel" (p. 3); 0.4 mm/px would be more plausible for 310 mm over 776 px [I]. KLT piston tracking, with v and a from central differences. Accelerations agree with PDV to within 10 % on average (p. 4, Fig. 2).
- Pressure:
  - gas pocket: PCB-113B23 sampled at 1 MHz (PicoScope 4824), 3.45 kPa/mV (p. 3);
  - liquid: in a modified tube only, two wall-flush sensors at 125 mm (PCB-113A26, 68.8 kPa/mV) and 213 mm (PCB-113B23, 3.43 kPa/mV) above the tube bottom. These need h ≥ 200 mm and were used "only for a small subset" (p. 4).
  - Data smoothed with a moving average (Fig. 6 caption). Sensor bandwidth is not stated.
- Definition of onset: "Cavitation is identified visually by the initial appearance and sudden growth of cavitation bubbles" (p. 7). The amount is measured as the bubble-cluster height L_max at maximum extent (p. 7).

**Results**
- Timeline (Fig. 4, h = 150 mm, p_t,max = 4.0 MPa, v_p,max = 10.5 m/s):
  - turnaround at 22 ms;
  - onset 0.4–1 ms after turnaround across experiments;
  - intense growth for ≈ 0.1 ms up to L_max;
  - collapse phase 0.01–5 ms (3.34 ms here);
  - after cluster collapse, a "secondary, weaker, onset" (pp. 7–8).
- Location: "generally not at either end of the liquid column … little to no cavitation seen near the piston or the free surface" (p. 8). The cavitation is a dense cluster in the bulk that fills the cross-section (Fig. 4, Fig. 15).
- Pressure (Fig. 6, h = 200 mm, p_t,max = 3.5 MPa, v_p,max = 8.33 m/s):
  - turnaround at 15.5 ms;
  - the sensor at 125 mm peaks ≈ 1 MPa below the top (≈ 2.5 vs 3.5 MPa) (p. 8);
  - onset < 1 ms after turnaround at 200–260 mm height. The 213 mm sensor "shows a drop in pressure below zero" (p. 8). Read off Fig. 6b [I]: minimum ≈ −40 kPa (smoothed), lasting ≈ 0.25 ms (≈ 16.45–16.7 ms);
  - the 125 mm sensor never goes below zero, and no cavitation is seen there (pp. 8–9);
  - during the cluster lifetime (16.7–20 ms) the water at 213 mm stays at ≈ 0–0.4 MPa, a relieved state [I, Fig. 6b];
  - the collapse pulse at ≈ 20 ms reads ≈ 0.6 MPa on both sensors [I, Fig. 6b].
- Measured tension is therefore ≈ 0.04 MPa (moving-average filtered, so the true peak could be larger [I]). That is 2–3 orders of magnitude below the CNT/clean-water tension.
- Nucleation type: "Our experimental results indicate that the cavitation we observe is likely heterogeneous nucleation, and therefore the magnitude of the negative pressure needed for cavitation is expected to be relatively low" (p. 12). The paper does not separate wall nuclei from bulk nuclei.
- Mechanism (Sec. V A, p. 10, Fig. 10):
  - compressing the gas pocket sends a train of compression waves down the column;
  - the finite-mass piston reflects them as compression while it still moves upward relative to the water (v_p−∆v_p > v_w−∆v_w), and as rarefaction once its relative velocity reverses ("free surface" behaviour);
  - the train reflects again at the top: with a small, high-pressure gas gap it "rings up" off the flange as a rigid wall; with low gas pressure the free surface inverts it;
  - tension appears "immediately after this second rarefaction wave that is traveling downward" (p. 10).
- Cavitation number (Eqs. 1–3; Ca = (p_1−p_v)/(ρ a h) of Pan 2017/Fatjo 2016):
  - the authors take p_1 = gas pressure at turnaround and a = maximum |a| (p. 11);
  - Fig. 11 (p. 11): cavitating and non-cavitating runs fall on both sides of Ca = 1, with a/g ≈ 500–4 200 and (p_1−p_v)/(ρgh) ≈ 900–4 000 [I, read off];
  - "this approach cannot predict the onset of cavitation for our experiments" because rigid-column theory needs ∆t ≫ t_wave, but here ∆t ≈ t_wave (p. 11);
  - this contrasts with Pan 2017, where Ca < 1 works in tube-arrest and drop-tube tests (refs 8, 21; p. 2).
- Phase maps (Fig. 12, p. 12; p_t,0 axis presumably kPa [I]):
  - at p_r,0 = 690 kPa, cavitation needs p_t,0 ≲ 7–13 kPa for h = 100–200 mm [I, read off model boundary];
  - at p_r,0 = 1400 kPa, the limit is p_t,0 ≲ 10–30 kPa;
  - the threshold "is highly sensitive to the initial test section pressure p_t,0" (p. 12); a lower p_t,0 gives a more abrupt turnaround.
- Fig. 13 (p. 13): the boundary in the (v_p,max, p_t,max) plane runs at ≈ 3–3.5 MPa for v_p,max ≈ 8–13 m/s [I]. Higher p_t,max means more cavitation; higher v_p,max at fixed p_t,max means less, because high v goes with small h and so less column momentum.
- Bubble cluster: merges into a few large bubbles and collapses at one point. The collapse pressure wave reflects and seeds secondary cavitation (p. 14).

**Their model (Sec. II B, pp. 4–6)**
- 1D spring–mass column: n Lagrangian masses m_e = m_w/n, spring stiffness k_s = m_e c²/L_0² with c = 430 m/s (Eq. 12). This is linear-elastic, with no EOS nonlinearity [I].
- Equations of motion: piston Eq. 16 (pressure p_p below, first spring above, gravity); interior Eq. 17; top element Eq. 18 with an isentropic gas pocket (pV^γ = const).
- Valve: choked/unchoked orifice flow (Eqs. 4–5) with effective area A_v taken from calibration; the numerical A_v is not given. Reservoir Eq. 6; under-piston energy equation Eqs. 7–8. Friction is neglected and gas processes are isentropic. Solved with MATLAB RK.
- Convergence: n = 10 for phase maps, n = 50 for single cases (App. A, Fig. 14, pp. 14–15).
- Cavitation criterion: spring pressure below a threshold, with 0 bar and −1 bar both tried. Both boundaries "fall close to what is seen experimentally". The model slightly over-predicts at high p_r,0 and h, attributed to unmodelled friction and heat losses (pp. 12–13).
- No Rayleigh–Plesset, nuclei or Blake model; bubble growth and collapse are not modelled. RP coupling is listed as future work (refs Denner & Schenke 2023; Bryngelson et al. 2019) (p. 14). They report the model is comparable to an MOC treatment (p. 10).
- Fig. 8/9 model case (h = 175 mm, p_t,max = 7.1 MPa, v_p,max = 10.3 m/s): turnaround ≈ 18.3 ms, tension onset ≈ 0.7 ms later at ≈ 200–250 mm height (p. 10, Fig. 8b). For comparison, 2h/c = 0.81 ms [D].

**Regime:** quasi-acoustic ms regime. Tension lasts ≈ 0.1–0.3 ms at ≈ 0.01–0.1 MPa and appears where reflected rarefactions overlap, not as a ns–µs shock spall [I]. Onset is in the bulk, mid-column. A heterogeneous origin is claimed but the nuclei type is not identified.

### Kiyama, Tagawa, Ando, Kameda 2016 (J. Fluid Mech. 787:224–236)

- Apparatus (pp. 226–227, Fig. 2):
  - a partially filled borosilicate test tube (ID d = 14.2 mm, wall 1.2 mm, rounded bottom ≈ 9 mm high, mass 26.9 g; glass longitudinal c ≈ 6000 m/s) free-falls from H onto a rigid plate on a lab jack;
  - impact speed U_0 = V_0 + V_0′ (fall plus rebound), ≈ 1.56–1.79 m/s for H = 73 mm (Table 1, p. 229);
  - collision duration ∆t_0 = 0.5 ms (from video) gives a = U_0/∆t_0 (p. 227);
  - liquid column L = 15–90 mm in the main runs (5–120 mm in the preliminary set). The tube length L_tube is ≈ 163 mm [D from L/L_tube = 0.55 at L = 90 mm, Fig. 4b].
- Liquid: gas-saturated 10 cSt silicone oil, c_l = 990 m/s, ρ = 930 kg/m³, P_v = 666 Pa at room temperature. One condition was degassed (p. 226). This is not water.
- Diagnostics: two Photron SA-X cameras at 90 000 fps, exposure 8.32 µs, 0.08 and 0.16 mm/px. Cavitation is declared when a bubble larger than 1 px (0.16 mm) is seen. Each condition is repeated 30 times (p. 227). No pressure transducers.
- Cavitation number K = (P_atm − P_v)/(ρ L (a − g)) (Daily et al. 2014) (p. 227). "K < 1 results in approximately 60 % of visually detected cavitation bubbles in gas-saturated silicone oil" (p. 227). Check: L = 60 mm gives K = 0.526, matching Table 1's 0.53 [D].
- Table 1 (p. 229), cavitation probability (30 repeats, gas-saturated unless noted):

  | L | K | probability |
  |---|---|---|
  | 15–30 mm | 2.11–1.02 | 0 % |
  | 45 mm | 0.68 | 43.3 % |
  | 60 mm | 0.53 | 100 % |
  | 60 mm, degassed | 0.53 | 6.7 % |
  | 75 mm | 0.44 | 30.0 % |
  | 90 mm | 0.39 | 60.0 % |

  Probability is **non-monotonic in K**. Degassing cuts it from 100 % to 6.7 % (p. 229).
- Location: "bubbles prefer to appear in the neighbourhood of the bottom of the tube, where the largest tension is expected"; ≈ 80 % near the bottom, ≈ 20 % mid-column (p. 229). The appearance is "a random event (Mørch 2015)" because nuclei are uncontrolled (p. 229).
- Model (Sec. 3, pp. 230–232, Fig. 5): linear 1D MOC with a rigid wall (β ≈ 0.1) and free surface. Impedances I_g = 4.0e2, I_l = 9.3e5, I_s = 1.2e7 Pa s/m. Wave states:
  - state 1: p = ρcU_0 (gauge);
  - after the free-surface reflection: p = 0, u = 2U_0;
  - after the rigid-bottom reflection: state 3, p = −ρcU_0 for a time 2L/c (Fig. 5a).
- Tension numbers: ρcU_0 = 930·990·1.72 = 1.58 MPa [D], so the impulsive linear estimate of the minimum absolute pressure is ≈ −1.5 MPa [D]. The text says "pressure perturbations of tens of megapascals" (p. 230), which looks overstated against my 1.6 MPa [I]. Because ∆t_0 = 0.5 ms > 2L/c = 0.09–0.18 ms (L = 45–90 mm) [D], the real amplitude is probably below ρcU_0 [I]. Note the inconsistency: K assumes a rigid column, while the MOC assumes impulsive loading.
- Cavitation assumed instantaneous at t = 2L/c at the bottom; the pressure relaxes "towards the vapour pressure (or one atmosphere if air dissolved in the liquid turns into cavitation bubbles)" (p. 232).
- Empirical post-cavitation fit U = U_0 + CΩ/(Sτ) (Eq. 3.1) with C = 1.2, where Ω is maximum bubble volume and τ is growth time (pp. 232, 234). This connects bubble volume to wave attenuation and is the "growth-limited relief" idea in empirical form.
- Interface vibration at f = c/4L: 2.8 kHz predicted, 3.1 kHz measured at L = 90 mm, independent of wall thickness 2.0–3.2 mm. The peak is absent in cavitation-type runs, meaning the liquid has relaxed to bubble pressure (pp. 231–234, Figs. 6–7).
- Regime: impact-driven acoustic tension lasting ≈ 0.1–0.2 ms at an amplitude of order MPa [D/I]. The nuclei are free gas and dissolved gas (degassing matters), predominantly near the rounded bottom wall.

### Briggs 1950 (J. Appl. Phys. 21:721–722)

- Method: Berthelot-type centrifuge (Z-tube). A Pyrex capillary, 0.6–0.8 mm ID and open at both ends, has its legs bent back 140° about 1 cm from each end. It spins horizontally about its centre in a chamber at 3–4 cm Hg. Maximum tension is at the centre: p = ½ρω²r², with r = L/2 and L the distance between menisci (p. 721). Rupture is detected optically by a refraction change, or electrically for electrolytes (p. 721).
- Water: distilled, boiled vigorously in a container immersed in distilled water; "cannot be said to be air-free". Residual air is assumed to be in true solution at the lower test temperatures (p. 722). Scrupulous cleanliness is needed (p. 722). Results apply to "boiled water in a Pyrex glass capillary 0.6–0.8 mm internal diameter"; wall (adhesion) and bulk (cohesion) rupture cannot be distinguished (p. 722).
- Results (Fig. 1, p. 721; curve values read off a 300-dpi render, ±3 bar [I]):

  | T (°C) | 0.5 | 2 | 4 | 5 | 10 | 15 | 20 | 25 | 30 | 35 | 40 | 45 | 50 |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | −p_lim (bar) | ≈ 20 | ≈ 100–150 | ≈ 200 | ≈ 260 | 277 | ≈ 275 | ≈ 270 | ≈ 263 | ≈ 253 | ≈ 243 | ≈ 232 | ≈ 223 | ≈ 216 |

  - Quoted: maximum "277 bars around 10 °C"; temperature coefficient from 25 to 50 °C "about −2 bar/°C". My check from the read-off values: (216−263)/25 = −1.9 bar/°C [D].
  - Quoted: between 5 and 0 °C the limit drops "to less than 10 percent of the maximum value"; 25→50 °C is a ≈ 20 % change (p. 722).
  - Arrowed points are no-rupture lower bounds. Stated accuracy: 3 % (1 % on ω, 0.5 % on L); the temperatures at high tension are uncertain because of windage heating (p. 722).
- Time scale: quasi-static. The rotor speed is ramped by a motor-generator, so the duration is of order seconds or longer [I; no ramp rate is given in the letter].
- For our model: −27 MPa at ≈ 20 °C [I, Fig. 1] is close to the "λ = 1, ≈ −30 MPa" clean-water CNT value. It is a quasi-static, small-volume (≈ mm³ at the centre [I]) and long-time limit, so it is the upper bound of tension that technical water can reach. The 0–5 °C anomaly is attributed to Briggs' own data. A 1952 J. Appl. Phys. 23:931 note, "Possible explanation of Briggs' limiting negative pressure data", is listed on the download cover; I have not read it.

## Relevance to the model

**(a) A 1D/quasi-1D validation case from Sobral 2024**
- Geometry: 1D column of water with h = 200 mm, a piston at x = 0, and a gas pocket above. Use the Fig. 6/7 case (p_t,max = 3.5 MPa, v_p,max = 8.33 m/s), because it is the only one with in-liquid pressure records. Probes at x = 125 and 213 mm above the tube bottom (subtract the piston rest position; the tube bottom sits below the piston face [I]).
- Wave speed: the effective column speed must be the Korteweg speed c ≈ 430 m/s, not 1488 m/s. Otherwise ρcv and all transit times are off by ×3.5 [D].
  - Option 1: a fictitious stiffened-gas/NASG "water" with ρ ≈ 1000 kg/m³ and c ≈ 430 m/s at 0.1 MPa. Example: SG with γ = 1.1 needs p∞ = ρc²/γ − p ≈ 1.68e8 Pa [I, from c² = γ(p+p∞)/ρ]. This keeps p_v and nucleation physics unchanged.
  - Option 2: add a wall-compliance source term.
- Loading, three choices in order of fidelity:
  1. Prescribe the piston velocity history from the video or PDV (Fig. 2; v_max ≈ 8–10 m/s, deceleration through turnaround ≈ 1 ms) and put an isentropic gas pocket (γ = 1.4, initial height from H, h and the piston rest position; p_t,0 a few kPa) at the top.
  2. Let the piston float as a mass (≈ 0.1 kg [D est.]) with the measured p_t(t) at the top. This needs under-piston p_p(t), which was not measured.
  3. Reproduce their full spring–mass ODE (Eqs. 4–18). That needs A_v and the piston mass, which are not in the paper; the data are "available from the corresponding author upon reasonable request" (p. 14).
- What to compare (expected values):
  - p(t) at 213 mm: peak ≈ 3.5 MPa;
  - p(t) at 125 mm: peak ≈ 2.5 MPa;
  - minimum ≈ −0.04 MPa (smoothed) at 213 mm ≈ 0.9–1.1 ms after the peak; the 125 mm probe never goes below 0;
  - onset at 200–260 mm height, < 1 ms after turnaround;
  - after onset, p ≈ 0–0.4 MPa for ≈ 3 ms (cluster life), then the collapse pulse ≈ 0.6 MPa at ≈ 20 ms;
  - the cavitate / no-cavitate boundary in the (v_p,max, p_t,max) plane at ≈ 3–3.5 MPa (Fig. 13b), across h = 100–200 mm (Fig. 12).
- What it tests:
  - wave dynamics that put tension mid-column after a second rarefaction, rather than at the walls or free surface. This tests the flow solver, the piston/gas-pocket boundary conditions and the resolution criterion; with c = 430 m/s, the 0.25 ms tension window is ≈ 0.1 m of wave length [D-ish: 430·0.25e-3 = 0.11 m];
  - a heterogeneous, near-p_v onset threshold (|p| ≲ 0.1 MPa), not CNT. In the current model that would need λ of order 10⁻³ ([I]: −30 MPa × λ ≈ −0.04 MPa). It discriminates the Blake/free-nucleus branch rather than intrinsic CNT;
  - relief after onset: the pressure is held near 0 and the measured value does not dip further.
- Ca alone fails for this case (Fig. 11), so it is a genuine test beyond Pan 2017's Ca < 1.

**(b) Activation statistics: which nuclei act**
- Sobral: the tension is ≈ 0.04–0.1 MPa, which is 300–750× below the CNT value at 20 °C. Intrinsic (CNT) nucleation is irrelevant [D: J_CNT is effectively zero at p ≈ −0.1 MPa].
- The Blake threshold p_c = p_v − 4σ/(3R_c) (σ = 0.072 N/m, p_v = 2.34 kPa) needs nuclei with R_c ≳ 0.94 µm for −0.1 MPa, ≳ 2.3 µm for −0.04 MPa, and ≈ 41 µm to reach p_c = 0 [D]. Micron-sized free gas nuclei or wall crevices survive a few minutes of 1 kPa degassing [I].
- Onset is in the bulk, across the cross-section, at the tension maximum and not at the walls (p. 8). That suggests free nuclei, or wall crevices along the polycarbonate wall at that height; the two cannot be separated [I].
- Kiyama:
  - degassing cuts probability from 100 % to 6.7 % at fixed loading, so dissolved and free gas nuclei dominate;
  - 80 % of events are near the rounded glass bottom, where tension appears first and is largest (wall or near-wall nuclei, or simply the earliest and longest tension) [I];
  - the probabilities give direct ΔN = −ln(1−P): 0.57 (L = 45), ≥ 3 (L = 60, P = 100 %), 0.069 (degassed), 0.36 (L = 75), 0.92 (L = 90) [D]. This is a ready dataset for the V_cell·Δn_act(p_min) term, if the tension amplitude and duration are computed per case;
  - P is non-monotonic in K at fixed U_0. In the linear-acoustic picture the tension amplitude ≈ −ρcU_0 is roughly fixed (U_0 ≈ 1.6–1.8 m/s) and only its duration 2L/c and the stressed volume S·L grow with L. Non-monotonic P then points to scatter in the nuclei population (30 samples, uncontrolled gas) rather than a sharp threshold [I].
- Briggs: −27.7 MPa maximum (≈ −27 MPa at 20 °C) [I, Fig. 1] with boiled, not air-free water in Pyrex over seconds is the clean-water / λ ≈ 1 end. Even this "best" water is likely limited by heterogeneous sites, since CNT for water predicts ≈ −120 MPa or more [I, general knowledge, not from Briggs].

**(c) Growth-limited relief**
- Sobral, observed: ≈ 0.1 ms of "short and intense" growth to L_max (p. 7). After onset the 213 mm sensor stays at ≈ 0–0.4 MPa and never dips further (Fig. 6b), so relief is fast compared with the ≈ 0.25 ms tension window [I].
- Inertial (Rayleigh) growth: Ṙ = √(2Δp/(3ρ)) = 8.2 m/s at Δp = 0.1 MPa, 5.2 m/s at 0.04 MPa [D]. In 0.1 ms that is R ≈ 0.5–0.8 mm, consistent with the mm-scale bubbles in Fig. 4 [I].
- Unloading Δp = 0.1 MPa needs a void fraction of only Δp/(ρc²) = 5.4e-4 with c = 430 m/s, or 4.5e-5 with c = 1488 m/s [D]. With an assumed nucleus density n ≈ 10⁸ m⁻³ (one per 2 mm cube [I]), bubbles reach that void fraction at R ≈ 0.1 mm, i.e. after ≈ 12 µs at 8 m/s [D given n]. Relief is therefore growth-limited on a ≈ 10 µs scale, much shorter than the tension window. In a 1D simulation, instantaneous relaxation after activation would be nearly indistinguishable in p(t) at the probes; L_max and collapse timing would not [I].
- Kiyama's U = U_0 + CΩ/(Sτ) with C = 1.2 (Eq. 3.1, Fig. 8) is an empirical statement of the same coupling: the bubble volume created per unit time sets how much of the rarefaction is absorbed. It can serve as a 1D check that the relief rate gives the right velocity jump of the free surface (≤ 2U_0, i.e. increment ≤ 1, as observed).
- Neither paper measures the bubble-growth rate directly enough to calibrate a rate constant. Sobral's 0.1 ms to L_max and Kiyama's τ (growth time used in the Ω/(Sτ) scaling) are the only time-scale anchors [I].

## Bibitems

```latex
\bibitem[Sobral et al.(2024)]{Sobral2024}
T.~Sobral, J.~Kokkalis, K.~Romann, J.~Nedi\'c, and A.~J.~Higgins,
``Cavitation onset in an impulsively accelerated liquid column,''
Phys.\ Fluids \textbf{36} (2024). doi:10.1063/5.0243186.
Preprint arXiv:2412.10332 (page numbers in these notes refer to the arXiv version).

\bibitem[Kiyama et al.(2016)]{Kiyama2016}
A.~Kiyama, Y.~Tagawa, K.~Ando, and M.~Kameda,
``Effects of a water hammer and cavitation on jet formation in a test tube,''
J.\ Fluid Mech.\ \textbf{787}, 224--236 (2016). doi:10.1017/jfm.2015.690.

\bibitem[Briggs(1950)]{Briggs1950}
L.~J.~Briggs,
``Limiting negative pressure of water,''
J.\ Appl.\ Phys.\ \textbf{21}, 721--722 (1950). doi:10.1063/1.1699741.
```
(The Sobral Phys. Fluids article number and page are not in the arXiv copy and were not checked, so they are omitted.)
