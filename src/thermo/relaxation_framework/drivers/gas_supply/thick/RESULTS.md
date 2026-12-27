# Thick-layer explanation of the Re 100 failure: REFUTED (2026-12-25)
Rule fixed before the run: SPEC.md. `python thick.py PS 8` (1 min; flow cache: set THICK_CACHE to a scratch folder). Tables: results.txt, results_b0.4.txt, results_b0.65.txt (gas at 0.4 and 0.65 of its speed, added afterwards).
Plate, gas at 0.25, mean flux error in % (largest over angles):
| r = dx/ell | 0.2 | 0.35 | 0.5 | 0.66 | 1.0 | 1.8 |
|---|---|---|---|---|---|---|
| solver, step off | +2.2 (3.8) | -4.3 (6.5) | -7.7 (10.2) | -11.1 (15.0) | -13.1 (16.9) | -5.7 (13.6) |
| step as in solver_copy | +1.5 (4.1) | -2.0 (5.7) | -3.5 (8.1) | -5.6 (10.6) | -5.5 (10.8) | -3.2 (5.6) |
| step, true outer flow | +2.5 | +0.8 | -0.3 | -2.0 | -2.7 | -2.0 |
| effect of the face value alone (exact flux) | +1.2 | +2.7 | +2.5 | +1.8 | +0.9 | +1.4 |
- Criterion (b) fails: at r <= 0.66 the step is closer to the exact flux than the solver (at 0.4 of the speed too). Stagnation flow: step within 5 %, solver -7 to -22 %.
- Criterion (a) holds in form only: the face-value error grows a little, but it is at most 2.7 % and RAISES the flux; the drop loses 8.6 %.
- Exception: gas at 0.65 of its speed. There the solver alone is better on the plate at r = 0.66 and 0.5 to equal (-0.6 against -4.3 %; -2.5 against -2.3 %). On the drop at Re 100 only 0-30 deg has that speed (0.65; 30-90 deg 0.38 to 0.32).
- About 3 of the 5.6 points at r = 0.66 come from the outer-flow fit, not from the layer profile.
**What it means:** in 2D the step raises the flux at Re 100 (plate +5, stagnation +22 points); on the drop it lowers it by about 2 %. So the failure comes from something the 2D test leaves out: curvature, the separated rear, 3D, evaporation outflow, unsteady flow.
**Next candidate: curvature [hypothesis].** The solver's ell is the flat-layer formula (lr_inv_ell), so it tends to an infinite layer without flow, where a sphere still has Sh = 2. Area mean of D/ell on the drop (vapor, last dumped step): 5.56 at Re 100 against Sh 6.64 of the 25-cell run (-1.1), 16.63 at Re 1000 against 17.50 (-0.9). Nearly the same missing constant: 16 % at Re 100, 5 % at Re 1000. Not a proof: Sh is not set by ell alone (d_g is mostly smaller than ell), and ell is poor behind the separation.
