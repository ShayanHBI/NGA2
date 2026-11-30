# Results log (paper benchmarks; append as results come in)

## B0a KCT p_cav(T) (solver class, Vtau=8.65e-17 m3 s = De Andrade V0*tN) — scripts/0d/pcav0d.f90, pcav0d.txt
- lambda=1: -28.65 MPa at 20 C (De Andrade fit reproduction, not validation: Vlaisavljevich/Davitt-EPL/Briggs are fit data).
- Vtau sensitivity: 2.1-2.3 % per decade (lambda=1, 20 C).
- Independent T test (Herbert 2006, ultrapure degassed): lambda fitted at 20 C = 0.888 (-24.0) / 0.900 (-24.5). Prediction with 0.90: 0.1 C -28.5 vs -26.4 (+8 %), 40 C -20.9 vs ~-21.5 (-3 %), 80 C -14.7 vs -16.5/-17 (-11..-13 %). Herbert's T slope is shallower than the fit's.
- A-priori lambda at 20 C from Maxwell 2013: distilled degassed 0.958-0.987; tap unfiltered 0.937-0.946; gelatin 5 % 0.949-0.980; gelatin 15 % 0.946-1.017 -> Field 12 % gel: lambda 0.95-1.02 (central ~0.97).
- Inverse lambda spall (Bogach 39-46 MPa): 1.23-1.37 -> KCT with lab lambda ~0.95 gives ~27 MPa, 30-40 % low.

## B0b TNP intrinsic, constant strain-rate ramp (scripts/0d/ramp0d.f90, ramp0d.txt; solver nag_rate, inertial common wall velocity, 20 C)
- lambda 0.95 / 1.0 peak tension [MPa]: 1e3: 25.7/27.4(approx); 1e4: ~30/31.5; 1e5: 37/38.7; 1e6: 48/58; 1e7: ~110/150; 3e7: 172/~165; 1e9: 228/~220.
- Bogach (5e4-1.4e5): TNP 34-38 (0.95) / 36-39 (1.0) vs 39-46: 5-20 % low. KCT 26.6/28.7.
- Stan (~1e7-3e7 s^-1, -137..-152 +-35 MPa): TNP 120-172 consistent; KCT fails x5.
- Note: intrinsic sites (n0~4e15 at 20 C) exhausted near 3e6 s^-1 -> homogeneous branch.
- Physics point: acoustic p_cav = first-bubble detection in ~mm3 x 50 ns; spall = relief by a cloud. KCT equates them (K3).

## B2 Kedrinskii (runs/ked; dx 20 um; final TNP exe for T=6 us runs, old (pre-switch, post-clipping-fix) for 2.9/4 us -> equivalence reruns M2s_*)
- TNP N_g=1e7 (1.3-1.7 um, b=0), phi=1e-4 thresholds: 3.15 / 2.04 / 1.50 MPa at T=2.9/4/6 us vs measured 6.5/3.4/1.8 (0.48/0.60/0.83); phi=1e-3: nan(>13)/9.14/6.62. Measured inside the 1e-4..1e-3 band. Duration factor 2.9->6: 2.1 (meas 3.6).
- pT (no cavitation) max tension = 0.90 (P=1 MPa) - 0.98 (6.5 MPa) of P_m -> KCT inverse |p_cav| = 6.35/3.3/1.7 MPa for the three durations -> lambda_eff = 0.37/0.24/0.16 (lambda=0.96*(s/26.4)^(2/3)): KCT cannot represent the duration dependence; a-priori intrinsic lambda 0.96 -> no cavitation below ~27 MPa (4-15x too high).
- Pending: N_g=1e6, 1e8 (queue F), M2s equivalence (queue E).

## B1 spall test 2 (runs/spall), lambda 0.96, Vtau 8.65e-17
- KCT: Ps 26.1 (meas 42.0, -38 %), PLmin -27.3, spall pulse A/dW 0.53.
- TNP no-switch: Ps 40.6, PLmin -48.2, A/dW 1.36, ring 50 m/s. TNP with switch: Ps 40.6, PLmin -48.1, A/dW 0.72, ring 15. Measured A/dW ~1, no ringing.

## B4 Field (runs/field), 2D planar, CFL dt
- pT focal minimum: L2 -101.1 (9.58 us), L3 -111.5 (9.55 us), L4 pending. First crossing -25 MPa: 6.24 / 5.32 us, 0.6-0.7 mm inside the lateral surface. Area PLMIN<-26 at 8.72 / 9.72 us: L2 11.4 / 14.7, L3 11.8 / 15.0 mm2. Max PLMIN tension at frame i: L2 59.3, L3 63.2 MPa.
- KCT lambda 0.97 (-26.0 MPa at 300 K), L2: tension capped at 26.1 MPa (focus never forms); vapour (>1e-3) 0.76 mm2 at 7.72, 2.44 at 8.72 (frame i), 2.91 at 9.72 (frame j); 0.5-2.3 mm under the upper/lateral surface.
- TNP lambda 0.97 intrinsic only, L2 (with fast-relief switch): max tension 32.6 MPa; void/vapour >1e-3: 1.84 / 6.75 / 7.71 mm2 at 7.72 / 8.72 / 9.72; n up to 5e12 m^-3, R32 up to 57 um; 0.5-2.9 mm deep; no focal peak.
- Photographs (Field 1989 Fig. 5 i, j; halftone): cavitation reported only at the focus F (frame j). -> a-priori histotripsy gel value fails for BOTH models (too early, band). Inverse (L3): no cavitation before frame i needs |pcav| > 63 MPa; cavitation at F by frame j needs |pcav| < 111 MPa. Hypothesis: shock precompression (~190 MPa water hammer) strengthens the gel's nuclei (Morch 2015 history effect), as spall water (39-46) is stronger than acoustic water (24-29).
- Failed runs kept: TNP_L2_clipU_failed (U clipping), TNP_L2_ringing_failed (unresolved oscillator).
- Kedrinskii switch check (N_g=1e7): with switch (M2s) Pth(1e-4)=3.23/2.11 (2.9/4 us) vs 3.15/2.04 without; Pth(1e-3) at 4 us 11.5 vs 9.14. FINAL N=1e7 table (switch): 3.23/>13, 2.11/11.5, 1.50/6.62 (6 us runs used the switch exe).
- Switch dt-sensitivity (T=4 us, P=6.5 MPa): phi 4.65e-4 (dx 20 um) -> 5.15e-4 (dx 10 um, dt halved) -> no-switch 6.01e-4 = dt->0 limit. ~11 % per halving where the switch acts; thresholds at phi=1e-4 change <=3 %.
- KCT L3: first p<-25 at 5.32 us (x=4.55,y=3.85); tension capped 26.1; vapour>1e-3: 0.13/0.55/1.41/1.97 mm2 at 6.72/7.72/8.72/9.72 us; at frame i 93 % within 1 mm of the surface (L2: 41 %), max depth 1.27 mm (L2 2.28). -> KCT vapour region NOT converged L2->L3; moves toward the surface (under the ~1 mm refraction ring of the photographs). Wait for L4.
- Property check repo vs scratch (KCT spall t2, lambda 0.96): Ps 26.1 / PLmin -27.3 identical, but W(t) differs by up to 10 m/s from 28 ns (first shock arrival at the water-air interface), 1077 vs 1088 steps -> the scratch tree (prototype overlay) differs from the current repo working tree in interface/energy handling, not only in TNP. Any repo port must be a reviewed diff (bin/m2_src vs repo), not a file copy.
- CORRECTION of the repo-vs-scratch check: the same scratch exe run twice (repeat_KCT_t2_lam0.96) diverges identically (from 28.4 ns, max |dW| 6.9 m/s, Ps 26.2 vs 26.1): run-to-run nondeterminism of split-remix (/dev/urandom seed), not a code difference. The scratch-vs-repo diff (bin/m2_src/tnp_scratch_vs_repo.diff, 7 files +932/-31) is TNP-only and inactive by default.
- Kedrinskii N scans (final exe): N=1e6: none/8.88/6.20 (phi 1e-4), none at 1e-3; N=1e8: 0.87/0.84/0.53 (1e-4), 6.20/4.27/2.93 (1e-3). Data between 1e7 and 1e8.

## Field L4 model runs (2026-11-28 17:00) and corrected cavity measure
- MEASURE CORRECTION: the earlier "area with vapour>1e-3" and "fraction within 1 mm" used a VF>0.5 mask, which drops cells that are mostly vapour (more of them on finer grids) -> artefact. Use the vapour volume per unit depth inside the hole-filled drop mask (binary_fill_holes(VF>0.5)), gas volume x vapour mole fraction + dispersed void; depth = distance to the drop surface (scratchpad diag/vapint.py, vapdepth.py; fig_field.py now uses the same mask).
- KCT vapour volume [mm2]: frame i 0.223/0.237/0.247 (L2/L3/L4), frame j 0.428/0.455/0.464; 7.72 us 0.056/0.063/0.068. Mean depth frame i 0.97/0.99/1.04 mm, frame j 1.16/1.17/1.21; 89-91 % within 1.5 mm. -> CONVERGED. Morphology (per-cell fraction) not: finer grids give more isolated high-fraction cells.
- KCT_L4: tension cap 26.2 MPa; first p<-25 MPa at 5.09 us (= pT_L4).
- TNP void volume [mm2]: frame i 0.169/0.184 (L2/L3), frame j 0.331/0.361; mean depth frame i 1.16/1.20 mm.
- TNP_L4 aborted at 6.12 us ("Nonfinite state or negative phasic mass"), wall 2.3 h, 5 ranks; void volume <0.01 mm2 then. Last output 6.0 us: collapsing populations near the surface with U -300..-530 m/s at void ~1e-5 next to U=0 cells. Max |U| at 5.75 us 116/196/534 (L2/L3/L4) but cells |U|>1: 262/1131/4379 (x4 per level = same area) -> singular empty-cavity inertial collapse sampled finer; likely cause of the abort (failing cell not recorded). Not rerun (RNG nondeterminism: a rerun could pass by chance; smaller CFL = second change, ~5 h).
