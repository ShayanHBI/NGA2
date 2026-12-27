# Curved layer profile: face values, plane distance and conduction (written before the run, 2026-12-25; no tuning)
**Idea.** Around a sphere without flow the exact scalar is linear not in eta but in zeta = eta/(1+eta/R), R = 2/kappa. The Leveque profile is therefore used in zeta:
Theta(eta) = int_0^zeta exp(-C (z/ell)^3) dz, dTheta/deta = exp(-C (zeta/ell)^3)/(1+eta/R)^2. kappa = 0 gives the present flat form; ell -> infinity gives the exact still sphere, Sh = 2. No new constant.
Used in: d_eff = mean of Theta over the gas slab 0..2 d_g; the two-value thickness and the face ratio; the conductance of the faces of interfacial and first gas cells = flux of Theta through the face over the difference of the cell means. ell from the fit, unchanged.
**Accept if all hold** (gas speed "measured", mean over 8 positions):
1. still sphere at dx/R = 0.2, 0.1, 0.05: Sh within 1 point of the present two-point form (the flat profile conduction shifted the still drop by +6 %);
2. flux over 0-180 deg within 5 % of the reference at Re 100, 400 and 1600 (present step: -8.0, -6.8, -8.0 %);
3. scalar between 0 and 1 (tolerance 1e-3), and at most 2 of 8 positions not converged per pair.
Reported: windows 0-60, 60-90, 0-90, 90-180; curved values alone with two-point conduction; flat profile conduction.
Known when this was written: the results of the present step and of the flat profile conduction (-3.6, -3.0, -4.2 % over 0-180 deg).
