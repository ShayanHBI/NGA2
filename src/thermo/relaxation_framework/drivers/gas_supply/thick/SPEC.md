# Is the supply step wrong where the gas layer is thicker than a cell? (written before the run, 2026-12-25)
Reason: Re 100 drop, 10 cells/D, Sh -8.6 %; dx/ell there 0.97 / 0.86 / 0.64 / 0.47 (0-30 / 30-60 / 60-90 / 90-120 deg).
Hypothesis: the Leveque face values are wrong for a thick layer (small r = dx/ell); the solver's own flux is then better.
Test: 2D plate and planar stagnation flow, exact reference, r = 0.2 0.35 0.5 0.66 1.0 1.8, angles 10 22 37 52 67 80, 4 positions, gas speed 0.25 on the faces of the interfacial cells (drop at Re 100: 0.24 to 0.65).
Rows change one part at a time: solver (step off); step as in solver_copy (bounded value, laminar fit, two-point conduction); same with the true outer flow; same with exact face values; exact flux with modeled values; exact flux with exact values (only conduction and plane left); exact flux with WENO; step with profile conduction.
REFUTED if (a) the error from the face value (row "modeled values" minus row "exact values", same flux) does not grow in size from r = 1.0 to 0.35 on the plate, or (b) the solver row is not closer to zero than the step at r <= 0.66 on the plate. SUPPORTED only if both hold. No tuning.
