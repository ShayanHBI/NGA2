# Modeled convected fluxes next to the interface: 2D test (session 31, 2026-12-24). No solver code or main-document text changed.
Theory: design/modeled_face_flux.pdf. Spec: SPEC.md. Runs: `python modflux.py` (under 1 min, writes nscache/ on the first run), `diagsplit.py`, `fitdiag.py` (10 s; needs nscache/). Set-up, windows and r as in ../oblique/RESULTS.md. Error = flux over the exact one, mean over 4 to 8 plane positions; tables give the largest over 8 mesh angles, in %. All numbers verified in 2D.

## 1. Verdict
Criterion set beforehand: below 12 % at all angles, slowed gas, everything from the NGA2 fit. **FAIL: 31 %** (gas at rest) and 28 % (gas at 0.25 of its speed). With the true outer flow the method passes: 10.3 %.

| case | front 0.66 / 1.8 / 5.3 | side 0.66 / 1.8 / 5.3 | plate 0.66 / 1.8 / 5.3 |
|---|---|---|---|
| today: slowed gas 0.25, WENO | 31 / 45 / 30 | 29 / 33 / 29 | 15 / 17 / 23 |
| exact velocity, WENO | 5 / 5 / 9 | 5 / 34 / 25 | 19 / 77 / 58 |
| exact velocity, modeled value | 9 / 13 / 11 | 10 / 8 / 6 | 8 / 7 / 8 |
| both modeled, solver stream function, true us, a | 5 / 10 / 10 | 5 / 6 / 5 | 7 / 7 / 8 |
| both modeled, solver stream function, NGA2 fit | 18 / 18 / 24 | 18 / 22 / 29 | 18 / 16 / 18 |
| both modeled, missing flow from erf, true us, a | 10 / 9 / 9 | 10 / 6 / 4 | 18 / 5 / 9 |
| both modeled, missing flow from erf, NGA2 fit | 16 / 14 / 23 | 17 / 19 / 28 | 24 / 14 / 18 |
(modeled rows: gas at 0.25 of its speed)
- Continuity in every cell is kept to 1e-14. The modeled value without the flux correction does not help (up to 43 %): both parts are needed.
- With the solver's stream function and the true outer flow the result does not depend on how slow the gas is: next to the interface the solver's flow is replaced by the model flow. Everything then rests on us, a and ell.
- Range of the return flow: 2 to 4 cells is fine; (2.5, 5) and (2, 6) change entries by at most 0.4 points, (1.5, 3) by at most 2.3.
- Bounds: the scalar stays positive; its maximum is 1.12 to 1.13 (excess over 1 already 0.04 with WENO).
- The modeled value alone leaves up to 13 % (exact value: 5 %).

## 2. Why the fit fails (fitdiag.py)
The NGA2 fit (heat_rate_tools.f90 `lr_fit`) divides the sampled velocity by erf(eta/2dx), i.e. it assumes a slow layer two cells wide. Applied to the EXACT velocity it gives, mean errors:
| fit, on the exact velocity | spreading rate a (S) | us, front / side (over 2.5 a dx) | us, plate (over U) |
|---|---|---|---|
| erf, samples 0 to 2.5 dx, cell frame (NGA2) | +41 % | +0.09 / +0.35 | +0.16 |
| laminar profile (eq. lu of gas_supply), 0 to 2.5 dx | -7 % | -0.01 / -0.03 | 0.00 |
| laminar profile, 1.5 to 3.5 dx | -6 % | 0.00 / 0.00 | 0.00 |
On the slowed gas (0.25) a is still +33 to +40 % with erf and -8 to -9 % with the last row.
Consequence for the PRESENT modeled layer: a and us too high make ell 10 to 20 % too small here, so the conductance too high. Whether the drops show it is not checked [hypothesis]. Decision 5 of the main document (width 2dx) named this as an open assumption.

Largest flux error with a better fit (gas at 0.25, 6 angles):
| fit | solver stream function | missing flow from erf |
|---|---|---|
| NGA2 | 29 | 28 |
| laminar, 0 to 2.5 dx, cell frame / liquid frame | 20 / 17 | 24 / 23 |
| laminar, 1.5 to 3.5 dx, cell frame / liquid frame | 12.3 / 12.5 | 22.1 / 21.7 |
- With the last fit the front and side are at most 8 % with the stream function and 12.4 % with erf. The plate at r = 0.66 fails (22 %) with erf because erf misjudges the missing flow there, as with the true us, a (18 %).
- These fits were tried after seeing the results, on the same cases. They need cases not used here.

## 3. Consequences
- No solver prototype yet.
- The flux method is sound; two inputs are not good enough: (1) the outer-flow fit; (2) the missing flow, which in 3D cannot come from a stream function and which erf describes poorly at Re 100.
- Next: outer flow with the laminar profile from 1.5 to 3.5 dx; missing flow from the solver's own velocities near the interface instead of a fixed erf.

## 4. Limits
2D, laminar, steady, plane interface at rest, no evaporation outflow, no curvature. Slowness imposed (0 or 0.25 of the exact flux on the faces of the interfacial cells). Navier-Stokes 1st-order upwind in 6 of 432 cases; scalar solves all converged. Single plane positions reach 49 % (NGA2 fit) and 30 % (true inputs). At S the plate branch of ell is off (flat interface).
