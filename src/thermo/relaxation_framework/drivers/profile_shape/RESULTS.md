# Shape of the modeled layer (session 30, 2026-12-24). No code or tex changed.
Labels: derived / verified / prediction / hypothesis. x = 2 d_g/ell, ell the exact conduction length, G(x) the mean of the profile over 0..x, d_eff = ell G(x).

## 1. Profile alone (prof.py) [verified]
Flux error of each profile against the exact similarity layers (planar and axisymmetric stagnation point, flat plate; Pr 0.6, 0.7, 1, 3):
- exponential (now in the code): up to +29 %, worst near x = 1.5; +3.4 % already at x = 0.1.
- error function (slope 1, zero curvature at the plane): up to +6 %.
- Leveque, theta(x) = int_0^x exp(-C s^3) ds with C = Gamma(4/3)^3: within 2 % everywhere, no fitted constant.
  G(x) = P(1/3, C x^3) - Gamma(2/3) P(2/3, C x^3)/(3 C^(2/3) x), P the regularized lower incomplete gamma function. For large x, G = 1 - 0.566/x.
Why [derived]: the gas is at rest at the plane, so convection vanishes there and the profile has zero curvature; the exponential one has curvature -1/ell^2.
G <= min(x/2, 1) holds for all three (concave, slope 1, limit 1), so d_eff <= min(d_g, ell) and the bounds of Section 9.2 are kept.
Fortran has erf but no incomplete gamma: a short series is needed for the Leveque form.

## 2. On a coarse mesh (coarse2.py) [verified in 1D]
Steady axisymmetric stagnation layer, exact velocity, plane at 16 positions in the cell, convected value from the solver's own WENO. Self-check with every term exact: 1.2e-6.
Mean flux error [%] at dx/ell = 0.72 (Re 1000, 25 cells/D), 1.8 (Re 1000, 10), 5.3 (Re 1e4, 10):
- resolved      +2.3   -1.5  -33.6
- exponential   +5.1  +15.8  +15.2
- Leveque       +2.5   +4.2   +1.4
With central values instead of the WENO: resolved -1.9/-16.5/-48.7, exponential +0.6/-3.8/-9.8, Leveque -1.8/-12.0/-18.8. So the verdict on the total depends on the convection scheme; with the WENO of the vapor the Leveque form is the better one everywhere. The energy in the interface band uses the donor-cell value (coarse.py, "upwind"): +9.0/0.0/-33.5, +12.3/+17.6/+15.4, +9.3/+5.8/+1.6.

## 3. Against the drop runs
- Modeled over resolved: 1D (exponential, WENO) 1.18 at Re 1000 and 1.73 at Re 1e4; runs 1.20 and 1.86. The 1D test describes the effect of the layer.
- It does not describe the level: at Re 1000 with 10 cells it gives -1.5 % (resolved), the run is 26 % below the 25-cell run. About 25 % is lost by something the 1D test leaves out.
- Prediction for the Leveque form: Sh about 14.2 at Re 1000 (now 16.1; 25 cells 18.2) and about 43 at Re 1e4 (now 52.3; Ranz-Marshall 52.6). The present agreement at Re 1e4 is then partly a cancellation: a layer flux too high against a loss elsewhere.

## 4. The missing loss: the velocity of the gas in interfacial cells [hypothesis]
The faces of interfacial cells carry the mixture momentum, so the gas there moves with the liquid. Test: gas of the interfacial cell at rest, momentum layer starting at its outer face:
resolved -21.6/-46.6/-79.6, exponential -20.4/-43.9/-77.3. That is far more loss than in the runs, and the layer model would then have almost no effect, which contradicts the runs. So complete rest is refuted; a partly slowed gas is possible.
Next check, no new run needed: tangential gas velocity in the interfacial cells and the first gas cells of the stored fields, 10 against 25 cells/D.
Other candidates: the product of cell means in the tangential convection (+2 to +10 % in 1D, wrong sign), the layer oblique to the mesh, the fitted ell itself.
