# Hot gas: plane model that is not linear in T_g - T_l (session 36, 2026-12-25)
Replaces the block cr_block built from \Upsilon_l, \Upsilon_g, \Upsilon_C. In a copy of the relaxation class since 2026-12-25 (class_copy/), not in the repository. `python -B hotv.py` (3 s; imports drivers/vapor_faces/vfc_gas/film.py).
**Plane [derived].** Unknowns T_I, m (mass flux). Liquid leaves at its own state (d_C), vapor leaves the plane at T_I.
- Q_l = U_l (T_l - T_I); Q_g = U_g z/(e^z-1) (T_g - T_I), z = m c_pv/U_g (steady gas film with Stefan flow; m -> 0 gives U_g).
- Heat balance: Q_l + Q_g = m L_I, L_I = h_v(T_I) - h_l(T_l). Linear in T_I for given m.
- Force at the plane: A_I = T_I [s_v(T_I,p_v) - s_l] - L_I; p_v^e = p_v exp(A_I/(R_v T_I)); kinetics at T_I; diffusion as cr_dif. One scalar equation in m, solved by bracketing.
**Second law, exact [derived; verified to 2e-11 at 200000 states].**
Q_l (1/T_g - 1/T_l) + m F_C/T_g = Q_l (1/T_I - 1/T_l) + m A_I/T_I + { Q_g (1/T_I - 1/T_g) + m c_pv [T_I/T_g - 1 - ln(T_I/T_g)] }. The braces are the production k T'^2/T^2 of the gas film, >= 0 for either sign of m. No first-order step is used.
**Rates for the coupled step.** Fluxes J = (Q_l, m), forces X = (1/T_g - 1/T_l, F_C/T_g), sigma = J.X > 0. With P0 the present block built with U_l, U_g z/(e^z-1) and m/A_I (all >= 0):
P = P0 + J J^T/sigma - (P0 X)(P0 X)^T/(X^T P0 X). P X = J exactly, symmetric, positive semi-definite for sigma > 0; P = P0 if P0 X = J already.
r_T = P11/(T_l T_g), r_TC = P12/T_g, r_CT = P12/(T_l T_g), r_C = P22/T_g (per area).
Needs a branch for sigma -> 0 (use P0).
**Test:** T_l 280 to 450 K, T_g 280 to 2000 K, Y_v 1e-6 to 1, p 0.5 to 50 bar, distances 1e-7 to 1e-3 m; 178881 evaporating, 21119 condensing. sigma > 0 at all; P X = J to 1e-10; smallest scaled determinant -1.6e-14 (round-off); P12 >= 0 at all.
Mass flux [kg/m2/s], p 1 bar, Y_v 0.01, distances 0.1 mm:
| T_l / T_g | present block | film.py, nonlinear, no Stefan flow in the heat | this plane |
|---|---|---|---|
| 300 / 340 | 0.0051 | 0.0053 | 0.0053 |
| 330 / 400 | 0.0255 | 0.0290 | 0.0288 |
| 350 / 600 | 0.0414 | 0.0698 | 0.0671 |
| 350 / 900 | 0.0252 | 0.0945 | 0.0857 |
| 350 / 1800 | -0.0004 (wrong sign) | 0.1829 | 0.1392 |
**Rejected:** secant conductances U_g*, U_C* in the present block: U_C* < 0 at 350/1800.
**Code change (relax_igmix_max_ent_finite_class.f90):** get_UpsilonC -> the plane above, returns the block; vfc_coefs uses it only through f = r_CT/r_C, lam = r_TC/r_C = T_l f, invrC = 1/r_C, Ah = r_T - r_TC r_CT/r_C (>= 0, the Schur complement). Also face_rec_cap_C (wl = AUl/(AUl+AUg)) and the RES_FILM residual use the conductances directly. Properties c_pv, R_v from the gas object. Constant c_pv is assumed, as in igmix.
**Not checked:** the block inside a full implicit step from hot gas; blowing in the modeled layer lengths ell, ell_v.

## In the relaxation class (frozen block, now in failed_block/class_copy/, 2026-12-25; see FAIL below)
`relax_igmix_max_ent_finite_class.f90` = repository class + `get_plane` + block input (`block, Ah, f, invrC`) in face_C_input + optional `FCplane` in face_rec_cap_C. `plane_nonlinear` is only the caller's switch. Differences: changes_vs_repo.diff. Full tables: summary_c.txt.
- **get_plane against hotv.py:** 5 table states 3.3e-13; 1000 random states max 8e-12 on fluxes and rates. One state differs in Ah, where Ah is 1e-16 of r_T (round-off; the class value is the nonnegative one).
- **Flag off:** bit-identical to the repository class (20000 random states, test_class_C). test_class_C has FAIL rows in BOTH builds (worst 5.6e-9), not looked into.
- **Closed cell, 48 cases x 5 dt, T_g to 2000 K:** no failure, no entropy decrease, mass and energy to 1e-15, for both blocks. Gas heated above its start maximum: present block 18 steps (up to 142 K), new plane none.
- **One step against 64 steps (frozen rates):** agree only for small dt. Median / largest relative difference in dm: 1e-9 s 0.4 % / 90 %; 1e-8 s 4 % / 200 %; 1e-6 s 48 % / factor 98 (dx 1e-5, 20 bar, 350/1800 K, Y_v 0.5). The present block has the same limit (factor 8.7). A time-step accuracy limit of the frozen-rate step, not of the plane; check it in the impact case at its own dt.
- Guard for sigma -> 0: P0 when |F_C|/(R_v T_g) + |T_l - T_g|/T_g <= 1e-7.
- Kinetics use sqrt(T_I); cr_kin in the document has sqrt(T_g). T_I is searched in 100 to 5000 K.
- **Not tested here:** face rates or Hrec > 0 with the block, N_sub > 1, Pjump /= 0, complete evaporation or condensation.

## Frozen block with face rates: FAIL (2026-12-25)
Mass, energy, input path: pass. Entropy production negative in 23 of 6912 steps (item 1, down to -6.9e-4 of |S|), 11 of 3456 (sub-step set, all at N_sub 1), 46 of 2304 (complete evaporation, down to -3.5e-2); the present model has none. T_l down to 273.7 K (present 296.5) and 146 K (present 287). With 16 to 256 sub-steps 5 to 29 failures the present model does not have. Renewing the block each sub-step does not cure it. **The rate matrix (P, BFGS) is dropped**; the plane and its entropy identity stay. Next: SPEC_endstate.md. The failed version is in failed_block/.

## Plane at the end state: PASS (2026-12-25), class_copy/, results/
Against SPEC_endstate.md, T_g to 1800 K, face rates, sub-steps 1 to 256:
1. plane=.false. identical to the repository class at -O2 (20000 states). NOT identical with the solver flags (-O3 -ffast-math): 4188 of 20000 lines differ, largest scaled 5.2e-4, no change of ierr or outcome; the failed version gives the same numbers there, so it is the changed compilation, not the plane. Expect small differences in a solver run with the switch off.
2. dt -> 0: dm/dt 7e-9, Q_l 1.7e-7 relative (dt 1e-12). 3. Near equilibrium the difference from the present model falls as dT^2.
4. No failure that the present model does not have. 18 failures shared by both: al 0.999, T_l 300 K, 20 bar, condensation (results/fail_5_1.txt); OPEN, in the present model too.
5. Mass 3e-13, energy 7e-15. 6. Entropy production positive in every step (present model: 2 sub-steps at -1.2e-5 of |S|).
7. T_l one step against the lowest along 64 sub-steps: worst 0.02 K below (present 57 K). Against the END value of 64 sub-steps, a stricter reading that the spec did not ask for, one step is up to 12 K (item 1) and 41 K (complete evaporation) low.
8. dm one step against 64: median and largest absolute difference below the present model in all groups; largest 0.77 against 8.4 kg/m3. In the condensation group the relative median is slightly larger (3.21e-3 against 3.15e-3).
Cost: 18 to 22 residual evaluations per face step (present 15 to 17). get_plane at the start state is needed only for A_I at zero flux (face_rec_cap_C); call plane_A directly there instead of solving.
Not tested: many cells together, the modeled layer, blowing in ell and ell_v.
