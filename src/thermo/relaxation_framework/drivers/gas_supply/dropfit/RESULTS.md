# Does the NGA2 outer-flow fit overestimate a and u_s on the stored drops? (session 31, 2026-12-24)
Read-only analysis of checkpoints; no code, tex or run changed. `python dropfit.py` (140 s, writes cache/), then `python conduct.py` (30 s). Spec: SPEC.md. All tables: results.txt.
Seven stream runs (Re 100, 1000, 10^4; 10 and 25 cells/D), checkpoints 1.5e-4 to 3.5e-4 s. Bins: angle from the front.

## 1. The copy of the fit is the solver's [verified]
Mean 2dg/ell of Re10000_cpd10_mod against the monitor: with the solver's own curvature 3.6283 / 3.6282 and 3.1435 / 3.1435 (the two times with a stored curvature); with the curvature of the sphere, used below, 0.5 to 2.4 % low. A second, separately written fit agrees to 4e-14. No fallback, no unconverged fit.

## 2. Known flow round an ideal sphere [verified]
Outer potential flow with a laminar layer, planes tangent to a sphere, sampled on the 10-cell mesh. Fit over exact, bins 0-30 / 30-60 / 60-80:
| fit | a, Re 1000 | 1/ell, Re 100 | 1/ell, Re 1000 | 1/ell, Re 10^4 |
|---|---|---|---|---|
| NGA2: erf, 0 to 2.5 dx, cell frame | 1.46 / 1.51 / 1.73 | 1.18 / 1.18 / 1.03 | 1.21 / 1.23 / 1.29 | 1.21 / 1.24 / 1.20 |
| laminar, 1.5 to 3.5 dx, liquid frame | 1.02 / 1.05 / 1.15 | 1.01 / 1.01 / 0.97 | 1.01 / 1.02 / 1.07 | 1.01 / 1.03 / 1.10 |
| same, with the decay of the potential flow | 0.94 / 0.97 / 1.08 | 0.97 / 0.97 / 0.94 | 0.97 / 0.98 / 1.04 | 0.97 / 0.99 / 1.06 |
The overestimate of the plane test is there on a sphere as well; the decay of the outer flow with height does not cancel it. With the faces of the interfacial cells slowed to 0.25 the NGA2 fit gives 1/ell 2 to 4 points higher on the front.
At 25 cells: NGA2 1/ell 1.20 / 1.22 / 1.17 at Re 1000 and 1.11 / 1.01 / 0.74 at Re 100. At Re 100, 60-80 deg, every fit is poor (a 0.24 to 0.39 of the exact one).

## 3. Stored drops
The true outer flow is not known here, so only the fits are compared.
1/ell of the NGA2 fit over the laminar fit with decay, bins 0-30 / 30-60 / 60-90 / 90-120 / 120-180:
- Re 100, 10 cells: 1.23 / 1.21 / 1.07 / 0.94 / 0.87; 25 cells: 1.08 / 1.03 / 0.81 / 0.62 / 0.63
- Re 1000, 10 cells: 1.28 / 1.26 / 1.10 / 0.93 / 1.26; 25 cells: 1.22 / 1.16 / 0.96 / 0.82 / 1.06
- Re 10^4, 10 cells: 1.30 / 1.28 / 1.10 / 0.93 / 1.26
On the front this is what the ideal sphere predicts (1.24 at 10 cells). So the layer in the code is too thin there by about 20 % [supported].
Mesh dependence, 1/ell at 10 over 25 cells, first three bins: Re 100 NGA2 1.18 / 1.25 / 1.36, laminar with decay 1.03 / 1.07 / 1.03; Re 1000 1.07 / 1.17 / 1.28 against 1.02 / 1.08 / 1.12.
Raw gas speed, no fit, 45 to 75 deg, Re 1000, over 1.5 U sin(theta): at 0.10 / 0.14 / 0.18 / 0.26 D from the surface 0.39 / 0.57 / 0.74 / 0.81 with 10 cells and 0.78 / 0.82 / 0.79 / 0.76 with 25. The gas is slowed up to about 1.8 dx, so samples from 1.5 dx are still slightly slowed at 10 cells.

## 4. What it does to the exchange (conduct.py) [verified on frozen fields]
Change of the gas conductance (sum of Sigma/d_g,eff over the drop) against today, %, no feedback on the gas temperature:
| | better fit, exponential profile | NGA2 fit, Leveque profile | better fit, Leveque profile |
|---|---|---|---|
| Re 100, 10 cells (run used the resolved layer) | -1 | -7 | -8 |
| Re 1000, 10 cells | -3 | -15 | -17 |
| Re 1000, 25 cells | 0 | -7 | -8 |
| Re 10^4, 10 cells | -7 | -14 | -22 |
The error of ell matters much less than its size suggests: in many cells d_g is smaller than ell and the conductance is set by d_g. The profile is the larger effect.

## 5. Consequences
- The fit is biased on the drops, but this is not an important error of the present Sh at Re 100 and 1000 (at most 3 % of the conductance, less in Sh). At Re 10^4 it is 7 %. Correcting it LOWERS Sh, further away from the 25-cell run.
- It matters for the modeled face fluxes: there us and a set the flux directly, not through ell.
- For the derivation of the missing flow use the laminar fit, samples 1.5 to 3.5 dx, liquid frame, with the decay of the potential flow.

## 6. Limits
The drops are deformed (aspect 1.0 to 1.27) while the curvature used is that of a sphere. The potential decay is justified on the front only, not behind 90 deg. The synthetic layer uses the thickness formulas of the model itself.
