# Focusing of weak fronts: caustic amplitude, rise time, nonlinear limitation

Legend: [D] derived and checked (algebra checked symbolically with sympy, or arithmetic); [I] my inference; everything else is quoted or read directly from the paper (page / eq. / fig. given).

### Sturtevant & Kulkarny 1976 (J. Fluid Mech. 73:651)
- Setup: GALCIT 17 in. shock tube, weak shocks in atmospheric air, M_s = 1.005–1.5 (Table 1, p.656). Plane shocks reflected from concave end-wall reflectors (Table 2, p.656): parabolic cylinders (perfect line focus) with f = 6.03 / 12.06 / 24.13 cm and convergence apertures 160° / 91° / 48°; a paraboloid (point focus); an asymmetric reflector giving a caustic (R = 8.26 cm); a reflector giving an arête (cusped caustic). Spark shadowgraphs (<1 µs), piezo transducers 2.5 mm dia., 1 µs rise time (p.657).
- Linear background (p.653): "the wave amplitude is inversely proportional to the square root of the ray-tube area. So, when the rays cross, infinite amplitude is predicted." For a perfect line focus a shock becomes "a logarithmically singular compression-expansion front beyond focus (Friedlander 1958)" (p.654).
- The prior view they argue against (p.655): "the shock amplitude evidently is limited by linear diffraction effects at distances of the order of the shock thickness from the focus [...] Since in most applications the shock waves are very thin [...] this conclusion would suggest that very large amplifications occur."
- Central result (p.655): "for thin shocks nonlinearity limits wave amplitudes before linear diffraction effects do, even when looped and folded fronts are observed beyond focus." Abstract (p.651): "The overtaking of the diffraction shocks by the diffracted expansion waves limits the amplitude of the converging wave near focus [...] In all cases, maximum pressures are limited to rather low values."
- Weak vs strong (pp.658–659, Table 3 p.659): weak shocks come out of focus crossed and folded (the geometrical-acoustics topology) but are still nonlinear at the focus. Strong shocks come out uncrossed, as Whitham shock dynamics predicts. Transition M_s for perfect line focus: 1.2 (160°), 1.03–1.1 (91°), 1.01–1.02 (48°); point focus (160°): 1.03–1.1; arête: 1.3–1.5. "a rapid convergence suppresses nonlinear effects, whereas a slow convergence allows nonlinear effects to develop"; with distances scaled by f, the nonlinear focusing depends "only on the aperture of the convergence and the shock strength" (p.663).
- Measured amplification (perfect line focus, reflector 1, f = 6.0 cm; pressure normalized by the converging shock jump at the reflector). From Fig. 9 (p.661), M_s = 1.1: peak about 4.8 at x/f ≈ −0.1, just before the geometric focus. Away from focus the shock jump follows "surprisingly close to the (f/|x|)^{1/2} dependence predicted by geometrical acoustics" (p.663). From Fig. 10, peak maximum pressure vs strength: about 4.8 (M_s 1.1), 3.1 (1.2), 2.5 (1.3). These are approximate values read off the figure. So the gain falls as amplitude rises.
- Where the peak is (p.662): "the first crossing of the trajectories of three-wave intersections is the point of maximum amplitude; the amplitude is severely attenuated at later instants by the two overtaking diffracted expansions." Diffracted expansions from the reflector corners overtake the stem shock earlier for stronger shocks (p.663).
- Arête / caustic (pp.666–671): the same mechanism; "along the axis the shock jump becomes greatly magnified, but is immediately followed by a sharp expansion which by nonlinearity overtakes the shock and controls its amplitude" (pp.667–668).
- Gives no closed-form scaling law or rise-time dependence; the limiting mechanism is described qualitatively. [I] Here the amplitude cap comes from the finite aperture (edge-diffracted expansions) combined with shock nonlinearity, so it depends on the reflector geometry.

### Marchiano, Thomas & Coulouvrat 2003 (Phys. Rev. Lett. 91:184301)
- NB: the authors are Marchiano, Thomas and Coulouvrat (not Grenon; Grenon is a co-author of the JASA paper).
- Model: nonlinear Tricomi equation (eq. 1, p.184301-1) for the fold caustic, ∂²p/∂z² − z∂²p/∂τ² + (μ/2)∂²p²/∂τ² = 0. Far-field matching to geometrical acoustics is eq. 2, with amplitude ∝ z^{−1/4} on the incoming ray. "μ = 2N/D^{2/3}" (the symbols are garbled in the text; see JASA eq. 2) "measures nonlinear versus diffraction effects".
- Linear Airy theory: "would indeed predict for a superboom this U shape, but with two narrow peaks of infinite amplitude, whereas test flights show an amplitude limited to only 2 to 3 times the unfocused boom. Sound absorption in air is insufficient to explain such 'low' amplitudes [...] nonlinear effects have long been considered as the main limiting mechanism" (p.184301-1).
- Experiment (Table I, Fig. 1, p.184301-2): a water tank with a 256-element piezo array (5×7 mm elements) synthesizes a fold caustic 1 m away by inverse filtering. Caustic radius of curvature 10 m; 1 MHz, λ = 1.5 mm. Incoming amplitude up to 5×10^5 Pa per element, rise time about 10^-8 s, D = λ/R = 1.5×10^-4, N < 7.8×10^-4. Membrane hydrophone 0.2 mm, 1–40 MHz, scanned over an 8 cm line normal to the caustic.
- Linear regime (1/40 amplitude, Fig. 3): the Airy function is reproduced. About 6 % error on the first lobe; the main-lobe amplitude and the first zero match. "the zero of the z axis defined as the geometrical position of the caustic does not correspond to the maximum amplitude" (p.184301-3).
- Nonlinear regime (p.184301-3/4): the shock-formation distance is about 30 cm at 1 MHz and 5×10^5 Pa, so the incoming wave is a sawtooth. "the compression phases are strong but very narrow, while the expansion ones are much wider." Measured incoming shock amplitude 8.21×10^5 Pa, μ = 0.28, rise time 20 ns (hydrophone-limited) vs 500 ns for the linear sinusoid. Compared with the measured waveforms, the linear simulation shows "severe disagreements for the phase, the amplitude, and the rise time", while the nonlinear Tricomi solution shows "remarkable agreement" with no adjustable parameter (Fig. 5).
- Nonlinearity "limit[s] the field amplitude, distort[s] the sonic line" (abstract). The cusp caustic is "where nonlinear effects are expected to be even stronger" (p.184301-4), but gives no cusp law.

### Marchiano, Coulouvrat & Grenon 2003 (J. Acoust. Soc. Am. 114:1758)
- Scales (p.1759): T_ac is the signal duration. Diffraction boundary-layer thickness δ = (2/(c0² T_ac² R_cau))^{−1/3}. p_ac is the incoming amplitude at distance δ from the caustic. R_cau = 1/(1/R_sec + 1/R_ray) is the ray curvature radius relative to the caustic.
- Nonlinear Tricomi eq. (1), with nonlinearity/diffraction parameter eq. (2): μ = 2β M_ac [R_cau/(2c0 T_ac)]^{2/3}, where β = 1 + B/2A and M_ac = p_ac/(ρ0c0²). Hyperbolic (illuminated) where z − μp > 0; the sonic line is z − μp = 0 (p.1761).
- Linear singularity, the key statement (p.1763): with μ = 0 and an incoming shock, the solution "is singular (logarithmic singularity on the illuminated side, power −1/6 on the geometrical caustic). This singularity is impossible to reproduce numerically because of the filtering induced by discretization, but we observe a regular increase of the maximal pressure amplitude with the number of discretization points. As the exact mathematical solution is singular, the numerical one does not converge with grid refinement (Fig. 5)." With μ = 0.1, "numerical convergence for a sufficiently fine grid (1024 discretization points in time or more)". The number of points in z hardly matters.
  - [D] At the fold, a step smoothed over a rise time τ_r gives a linear peak ∝ τ_r^{−1/6} ∝ w^{−1/6} (front width w = c τ_r). Off the caustic on the lit side the peak grows only like ln(1/τ_r).
- Amplification factor (peak over the N-wave amplitude at the matching boundary z̄ = 1): about 2.5 at μ = 0.05 and 1.5 at μ = 0.5 (p.1764). Peak location (p.1764): "the point of maximum amplitude is generally in the elliptic domain, very close to, but not exactly on, the sonic line", i.e. on the shadow side. At z = 0 the amplitude "has strongly decreased". Eurosup case: peak about 300 Pa at z_max ≈ 0.25δ vs about 150 Pa at the geometric caustic (p.1770).
- Guiraud similitude (eqs. 18–22, p.1765). Rescaling φ = μφ̃, z = μ^{4/5} z̃, τ = μ^{6/5} τ̃ removes μ for a step incoming wave, giving p_max = μ^{−1/5} C_p (eq. 20), z(p_max) = μ^{4/5} C_z (eq. 21), τ(p_max) = μ^{6/5} C_τ (eq. 22). Numerically (Fig. 11), μ^{1/5} p_max = 1.76 within 2 % for μ > 0.02 (rectangular-window input, at the wavefront cusp). At the true peak point the pressure law holds, but the position exponents come out 0.63 (not 0.8) for z and 0.99 (not 1.2) for τ because the signal has finite duration (p.1766).
- Dimensional form of eq. 20 [D]. Insert δ, μ and p_ac = p_ref (z_ref/δ)^{1/4} (geometrical acoustics, eq. 6). Every power of T_ac and c0 cancels:
  **p_max / p_ref = 1.76 [ρ0c0² z_ref / (β p_ref R_cau)]^{1/5}**,
  where p_ref is the geometrical-acoustics amplitude of the incoming shock at normal distance z_ref from the caustic. The converged nonlinear fold peak is therefore independent of rise time and scales as (Mach number × R_cau/z_ref)^{−1/5}.
- Numerical method: pseudo-time iteration of the unsteady Tricomi equation with fractional steps. The linear diffraction step is solved in frequency (FFT in τ, 2nd-order FD in z). The Burgers step for the potential is solved exactly via the "max of potential" rule (eq. 17), so there is no numerical viscosity (pp.1761–1763).

### Field, Lesser & Dear 1985 (Proc. R. Soc. Lond. A 401:225) — scanned, read from the page images
- Topic: compressible early-time impact of liquid wedges and drops. Edge pressure exceeds water-hammer ρ0CU_i and reaches about 3ρ0CU_i at shock detachment (abstract, p.225; Lesser 1981 eq. (1), p.230). Example: β = 4° with U_i > 168 m/s gives an edge pressure of 2.7 × water hammer = 0.73 GPa (p.232, Figs. 6–7 p.233).
- Liquid: a 12 % (by mass) gelatine–water mix, cast at 330 K into a 200 × 200 × 3 mm mould and cut into 2-D wedges (pp.234–236). Gel widths 7.5–11 mm (plate captions). Earlier spherical-drop work (up to 6 mm) found flow properties "not significantly different to that of pure water" above a few m/s (p.235).
- Drive and imaging (p.236, Fig. 10 p.235): first, a steel or phosphor-bronze plate driven by a 25 mm gas gun at up to about 100 m/s; then a 2-D rectangular-bore gas gun at up to about 300 m/s. Imacon framing image-converter camera with schlieren optics (mirrors in the later setup). The framing rate and inter-frame time are not given in the text or captions. Camus (1971) used a Beckman & Whitley 189 rotating-mirror camera and single-shot schlieren (p.234).
- Critical angle (p.237, Table 2 p.240): at M_i = 0.1 (150 m/s), β_c = 5.7° (linear) and 3.7° (nonlinear). Measured β_c = 5 ± 1° (steel) and 10 ± 1° (PMMA, M_i = 0.2). Jet speeds: about 1300 m/s (Fig. 12), about 2500 m/s (Fig. 13), about 1000 m/s (Fig. 14), 1100 ± 100 m/s (Fig. 18).
- Cavitation observations:
  - Fig. 12 (plate 2; β ≈ 3°, M_i = 0.1, gel 7.5 mm): "The dark region labelled t, behind the reflected shock s, is due to cavitation." In the text (p.237): "the reflected shock wave, s, now a wave of tension, causes cavitation in the liquid." The tension wave comes from the shock envelope reflecting at the free edge of the wedge. The cavitation appears in the last frame, after the shock reaches the edge.
  - Fig. 9 (Camus 1971; 2-D drop about 2 mm, 70 m/s): "The textured appearance at the interface above b is due to the formation of cavitation bubbles", i.e. near the target, between the high-pressure lobes. "Cavities can also develop when the primary shock reflects at the upper liquid–air interface" (p.234).
  - §5(c) and Fig. 20 (pp.243–244): relief (expansion) waves from the two free edges "sweep in from the free edge and cross [...] bringing the liquid into a negative-pressure or tensile-stress state causing cavitation". In a linear model, "the magnitude of each pressure-relief wave will be of the same order as the initial compression wave".
- No tension values, nucleation thresholds or caustic analysis are given; the cavitation explanation is qualitative. [I] Field 1985 is not the Field 1989 drop-impact case (165 MPa) that we simulate. It supports only the qualitative picture of crossing or reflected relief waves causing cavitation.

### Reese, Ohl & Rosselló 2024 (Int. J. Multiphase Flow 175:104822)
- Experiment (p.2): a free-falling water drop of diameter 2.84 ± 0.03 mm. Nd:YAG pulse (Q2-1064, 4 ns, 1064 nm, 2.4 ± 0.1 mJ) focused at r = 853 µm below the drop centre, with r varied in Fig. 5. Shimadzu XPV-X2 camera at 5 Mfps (0.2 µs between frames) with a Canon MP-E 65 mm macro lens. Lens distortion is corrected with Snell's law and ray tracing. The water type is not stated; the setup is as in Rosselló et al. 2023.
- Phenomenology (pp.1–3, Figs. 2–3): the laser-bubble shock reflects at the near drop surface as a rarefaction, which travels up through the drop. "On its passage, it nucleates numerous cavitation bubbles", then "focuses along a caustic near the upper drop surface", reaching "its maximum amplitude near the conjugate position of the laser bubble". The first tension phase produces an umbrella-shaped cloud. The second, after further reflections, produces a cloud along the symmetry axis close to the far surface, which coalesces into a prolate cavity (modelled with w = 40 µm, l = 400 µm, stand-off a = 60 µm, R_c = 520 µm, eq. 1 p.3). The prolate cavity then drives a jet.
- Timing: Fig. 3 shows 16 frames at 0.2 µs, i.e. about 3.2 µs after the laser. [I] The axial cloud appears in the last frames, about 2–3 µs, consistent with roughly one diameter transit (2.84 mm / 1.5 mm/µs ≈ 1.9 µs) plus reflections.
- Numerics (p.2): OpenFOAM-v2006 solver MultiphaseCavBubbleFoam (Reese 2023). Three compressible viscous fluids, phase-fraction interface, adiabatic (no heat transfer), axisymmetric. Drop modelled as an ellipsoid (1400 µm radial, 1440 µm axial semi-axes) in a 3 mm × 6 mm gas cylinder. Mesh 40 µm, refined to 10 µm inside the drop. Laser bubble seed: Tait EOS, liquid density, initial pressure 1.69 GPa, R0 = 25.7 µm (chosen to match R_max ≈ 700 µm). The shock stage has no phase-change or nucleation model. Cavitation is inferred by comparing simulated tension regions with observed bubble clouds: "The spatio-temporal tension regions [...] show an excellent agreement with the regions of cavitation observed" (p.4). The Fig. 3 colour bar is saturated at ±10 MPa, so focal tension values are not reported.
- Threshold (p.3): the prolate bubble is "initiated at an over-pressure of 4.5 MPa. This pressure [...] corresponds to the cavitation threshold pressure found in our previous work (Rosselló et al., 2023)". [I] This is the magnitude of the nucleation tension found earlier (about −4.5 MPa), reused here as the bubble's initial overpressure.
- Jet stage: separate simulation with 2.5 µm mesh near the bubble. Jet speed 60 m/s (experiment) vs 46 m/s (simulation), averaged to 16 µs. Fit v = A·r − B with A = 0.088 m/s/µm and B = −8.9 m/s. No jets below r ≈ 400 µm (the paper prints "400 µs", a typo) (p.4, Fig. 5).
- No mesh study at the focus is reported. They give no focal tension value, front width or caustic scaling. [I] With a 10 µm mesh, a mm-scale drop and a laser shock tens of µm wide, their focal tension is probably under-resolved, but the paper does not test this.
- Pointers for follow-up: Rosselló et al. 2023 JFM 968:A19 (threshold, EOS); Biasiori-Poulanges & El-Rabii 2021 PoF 33:097104 (shock-induced cavitation and wavefront analysis inside a droplet); Tang et al. 2023 NJP and 2024 PoF 36:016147 (laser shock inside a water column).

## Relevance

**(a) Caustic-amplitude laws and the mesh dependence of our focal tension**

- Direct precedent. Marchiano et al. 2003 JASA p.1763/Fig. 5 shows exactly our symptom in a reduced model: the linear (μ = 0) peak at a fold caustic for an incoming discontinuity "does not converge with grid refinement", because the exact solution is singular. Only with the nonlinear term does the peak converge (≥1024 time points). The cure in the literature is physical: the model must contain the mechanism that sets the front width. Raising the resolution of a model without that mechanism does not converge.
- Linear exponents vs front width w = cτ_r:
  - Fold: given in these papers. Peak ∝ w^{−1/6} on the caustic (from the "power −1/6" singularity, JASA p.1763); ln(1/w) on the lit side.
  - Cusp/arête: not given in these five papers. [I] From catastrophe theory (Berry 1976, cited by both Marchiano papers), the cusp singularity index is 1/4, so the peak goes as w^{−1/4}.
  - Perfect 2-D line focus: [I] about w^{−1/2}.
  - Perfect 3-D point focus: [I] about w^{−1}.
  - Our w^{−0.36} for the pressure-release disk falls between cusp (0.25) and line focus (0.5). [I] Reflection of a plane front from a circular free surface gives a nephroid-type caustic with a cusp on the axis. 0.36 is probably the cusp law plus a pre-asymptotic contribution from the large aperture (near-paraxial focus) at finite w/R. Check: refit the Fourier–Bessel gain at smaller w/R and see whether the local slope tends to 0.25.
- What physically limits the peak:
  - Compression shocks (Sturtevant; Marchiano): nonlinearity limits the peak before linear diffraction at the shock thickness does. Sturtevant p.655: "for thin shocks nonlinearity limits wave amplitudes before linear diffraction effects do". Peak gains observed: about 5 (air, M_s = 1.1, f = 6 cm, 160° aperture), falling with strength; 2.5 → 1.5 for μ = 0.05 → 0.5 (fold).
  - Viscosity is irrelevant at our scales. [D] The Burgers (Taylor) thickness of a 10 MPa front in water is about 2δ_s/(βu) ≈ 0.4 µm, using sound diffusivity δ_s ≈ 4.3e-6 m²/s (a standard value, not from these papers), β = 3.5 and u = Δp/(ρc) ≈ 6.8 m/s. This is two orders below the 50 µm nonlinear width.
  - An expansion front never shocks. Its width is set by nonlinear spreading, w ≈ βΔpL/(ρc²) (our estimate). [I] A weak expansion therefore arrives at the focus with a finite physical width w_phys ≈ 50 µm. A finite, converged ideal focal tension exists: the linear gain evaluated at w_phys, plus the self-consistent correction below. It converges only once the numerical width of the front is below w_phys, i.e. Δx ≲ w_phys/10 ≈ 5 µm for a front resolved over about 10 cells.
  - [D] Size of the error from numerical smearing: p(w_num)/p(w_phys) = (w_num/w_phys)^{−0.36}. That gives 0.78 for w_num = 2w_phys and 0.86 for 1.5w_phys.
  - Strong release (Field-type, about 165 MPa): w ≈ 1 mm, so already resolved; consistent with the observed convergence.
  - In real water, nucleation (Reese: bubble clouds in the wake of the tension wave, a threshold of about 4.5 MPa magnitude) truncates the tension before any ideal focal value is reached.
- Guiraud's similitude for an expansion [I]. The scaling argument (eqs. 18–22) uses only the structure of the equation, so for an incoming step of either sign |p|_max = C p_ac |μ|^{−1/5}. However, C_p = 1.76 was computed for a compression step. A rarefaction step (p → −p, equivalent to μ → −μ) is a different canonical problem, and its constant is not in these papers. It would need one run of the Tricomi solver or our own.
- Formula for a converged focal amplitude:
  - Fold, shock input [D]: p_max/p_ref = 1.76 [ρc² z_ref/(β p_ref R_cau)]^{1/5}. It is independent of rise time.
  - Self-consistent-width heuristic. [D] It reproduces Guiraud's exponents exactly (checked with sympy). Take the linear gain G(w) = (z_ref/δ)^{1/4} with δ = (w²R)^{1/3}. Take the ray path inside the focal layer as L_f = (Rδ)^{1/2}. Impose w = M_ref G(w) L_f, where M_ref = βp_ref/(ρc²). This gives w* = M^{6/5} R^{7/10} z_ref^{3/10} and G(w*) = (M R/z_ref)^{−1/5}.
  - [I] General version for our geometry. Write the linear gain as G(w) = A(w/R)^{−a}, with a = 0.36 from our Fourier–Bessel fit. Write the focal-zone path length as L_f = C_L R^{1−b} w^b. Impose w* = β|p_f|L_f/(ρc²) with p_f = G(w*)p_in. Then
    w*/R = (A C_L M_in)^{1/(1+a−b)} and p_f/p_in = A (A C_L M_in)^{−a/(1+a−b)}, with M_in = β p_in/(ρc²).
    Fold check: a = 1/6, b = 1/3 gives the exponent −1/5. For a cusp (axial extent ∝ w^{1/2}, so b = 1/2) with a = 1/4, the exponent is −1/3. With our a = 0.36, the exponent is between −0.26 (b = 0) and −0.42 (b = 1/2).
    Use the physical focal width max(w_phys, w*), where w_phys is the width accumulated before focusing, when evaluating G. Compare the cusp exponent with Coulouvrat 2000 (Wave Motion 32:233, the KZ model of a nonlinear cusp caustic) before relying on it.

**(b) Validation cases**

- Sturtevant & Kulkarny 1976 is the best single-phase quantitative benchmark for a focusing solver. Air, perfect line focus, parabolic-cylinder reflector, f = 6.03 cm, 160° aperture (and 91°, 48°). Measured quantities: peak pressure amplification along the axis vs x/f (Fig. 9: about 4.8 at x/f ≈ −0.1 for M_s = 1.1) and vs M_s (Fig. 10: about 4.8 / 3.1 / 2.5 for 1.1 / 1.2 / 1.3); the crossed-to-uncrossed transition M_s vs aperture (Table 3); triple-point trajectories (Figs. 11–12). It is a 2-D compression-shock case, so it validates the nonlinear limit and the Mach-reflexion topology, not expansion focusing.
- Marchiano et al. 2003 PRL is a quantitative fold caustic in water (1 MHz). It gives measured Airy linear field (Fig. 3) and nonlinear waveforms at five distances (Fig. 5) for μ = 0.28 and an incoming shock of 8.21×10^5 Pa. The scale (λ = 1.5 mm, R = 10 m) makes it expensive for a full Euler solver but ideal for checking scaling. JASA Figs. 5, 11 and 12 give a code-verification target: μ^{1/5}p_max = 1.76 for a step at a fold.
- Reese et al. 2024 is the closest physical analog to our problem: a rarefaction reflected from a convex water surface refocuses on a caustic and nucleates cavitation. It is only qualitative. The measured quantity is the spatio-temporal location of bubble clouds (umbrella cloud, then axial prolate cloud near the far pole) at 5 Mfps in a 2.84 mm drop. It gives no tension measurement, uses a threshold of about 4.5 MPa magnitude taken from Rosselló 2023, and has no mesh study at the focus. Good for a location/timing check of nucleation.
- Field, Lesser & Dear 1985 gives only qualitative cavitation locations in gelatine wedges (behind the tension wave reflected from the free edge, Fig. 12) and in a 2 mm 2-D drop (near the target, Fig. 9). There is no frame timing and no tension.

## Bibitems

```latex
\bibitem[Sturtevant \& Kulkarny(1976)]{Sturtevant1976}
B.~Sturtevant and V.~A. Kulkarny.
\newblock The focusing of weak shock waves.
\newblock \emph{J. Fluid Mech.}, 73(4):651--671, 1976.
\newblock \doi{10.1017/S0022112076001559}.

\bibitem[Marchiano et~al.(2003a)]{Marchiano2003PRL}
R.~Marchiano, J.-L. Thomas, and F.~Coulouvrat.
\newblock Experimental simulation of supersonic superboom in a water tank: nonlinear focusing of weak shock waves at a fold caustic.
\newblock \emph{Phys. Rev. Lett.}, 91(18):184301, 2003.
\newblock \doi{10.1103/PhysRevLett.91.184301}.

\bibitem[Marchiano et~al.(2003b)]{Marchiano2003JASA}
R.~Marchiano, F.~Coulouvrat, and R.~Grenon.
\newblock Numerical simulation of shock wave focusing at fold caustics, with application to sonic boom.
\newblock \emph{J. Acoust. Soc. Am.}, 114(4):1758--1771, 2003.
\newblock \doi{10.1121/1.1610459}.

\bibitem[Field et~al.(1985)]{Field1985}
J.~E. Field, M.~B. Lesser, and J.~P. Dear.
\newblock Studies of two-dimensional liquid-wedge impact and their relevance to liquid-drop impact problems.
\newblock \emph{Proc. R. Soc. Lond. A}, 401(1821):225--249, 1985.
\newblock \doi{10.1098/rspa.1985.0096}.

\bibitem[Reese et~al.(2024)]{Reese2024}
H.~Reese, C.-D. Ohl, and J.~M. Rossell\'o.
\newblock Cavitation and jetting from shock wave refocusing near convex liquid surfaces.
\newblock \emph{Int. J. Multiphase Flow}, 175:104822, 2024.
\newblock \doi{10.1016/j.ijmultiphaseflow.2024.104822}.
```
