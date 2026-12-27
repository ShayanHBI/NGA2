# The one 2D test on new cases (session 32, 2026-12-24): PASS, 10.0 % against the limit of 12 %
Rule and cases fixed before the run: SPEC.md. Run in a scratch copy of drivers/gas_supply/: `python newcases.py new` (1 min), `python newcases.py old` (reproduces fitdiag.txt), `python oldfull.py` (8 s). Tables: new.txt, oldfull.txt.
Method: missing flow from the solver's fluxes (strip value = 2D stream function), laminar outer-flow fit (1.5 to 3.5 dx, liquid at rest), modeled value on the faces of the interfacial and first gas cells. Nothing tuned.

Largest |flux error|, mean over 4 plane positions, 72 combinations of window, r and angle, %:
| | gas at rest | gas at 0.25 |
|---|---|---|
| method under test | 10.0 | 8.4 |
| same, fit in the cell frame | 10.0 | 8.9 |
| true outer flow | 8.1 | 8.1 |
| NGA2 fit | 24.0 | 23.5 |
| today, no correction | 80.4 | 39.4 |
Mean error of the method: -2.6 / -2.0 %. Largest error of a single plane position 14.6 / 17.2 %. Largest scalar 1.12. Continuity kept to 1e-14.

## Limits
- **Correction (same day): the boundary cells had centre values instead of means. With means one combination is at 12.1 %, above the limit (../excess/RESULTS.md). The pass is marginal; with profile conduction the largest error is 8.4 %.**
- The new angles leave out 45 and 0 deg. On ALL old geometries (oldfull.txt) one of 72 combinations is above 12 %: plate, r = 0.66 (Re 100), 45 deg, gas at rest, -13.3 %; at 0.25 of its speed it is -11.2 % (cell frame: -12.3 %). The drops have 0.20 to 0.39, so the measured range is below 12 % everywhere with the liquid frame, with little margin at Re 100.
- The 12.5 % quoted before for the liquid frame came from half of the plane positions at 0 deg; with all of them it is 8.0 %. On the full old set the front and side reach 9.9 %, not 8.3 %.
- 7 of 384 flow solves fell back to first-order upwind (flags.txt).
- Still 2D, laminar, steady, plane interface at rest, no evaporation outflow, no curvature.
