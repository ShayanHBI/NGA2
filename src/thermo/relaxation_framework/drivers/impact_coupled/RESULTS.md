# Coupled finite-rate step in amrcomp_impact, in place of split-remix (session 36, 2026-12-25)
Scratch copy; files here: changes.diff, the three changed sources, inputs, monitors. 2D, 25.6 cells/D, Ms 5.128, Schmidt 0.65, dt 1.5e-3, 700 steps to t = 1.05 (shock past the drop at about 0.92, estimate). Present (linear) plane.
A = local (split-remix, as today), B = coupled resolved, C = coupled modeled.
| over all steps / at the end | A | B | C |
|---|---|---|---|
| T_g max | 1.574 | 1.954 | 1.936 |
| T_l max | 0.2545 | 0.2125 | 0.2738 |
| T_g min | 0.2048 | 0.1948 | 0.1948 |
| Y_v max | 0.0196 | 0.479 | 0.482 |
| vapor mass at the end | 5.08e-5 | 1.71e-5 | 8.17e-5 |
| wall time (loaded machine) | 207 s | 438 s | 475 s |
- All three finish. No failed cells in B and C (A does not count them). Largest step residuals B / C: energy 6.6e-6 / 3.6e-5 relative, mass 2e-17, vapor 3e-14. Total mass and energy drift equal in A, B, C (open boundary and sponge included).
- Nucleation never fired in the flow (p_l min -6e-3, threshold -43.5); it was checked on a single cell only (nuc.f90).
- This shows that it runs, not that it is accurate: no reference for the vapor mass, one mesh, the boundary layer is far from resolved at Re 3e5 (expected).
- B and C ran as five restart segments; restarts are not bit-exact. Local mode was not compared with an unmodified build.
- Keys added to the case: `Heat step`, `Heat rate`, `Schmidt number`, `Accommodation coefficient`, `Coupled sub-steps`.

## Hot-gas plane in the impact case (key `Interface plane : linear | nonlinear`, default linear)
D = resolved + nonlinear, E = modeled + nonlinear; same set-up as B, C. Sources here are the merged versions (changes_plane.diff against B/C, changes_total.diff against the repository).
| at t = 1.05 | B linear | D nonlinear | C linear | E nonlinear |
|---|---|---|---|---|
| vapor mass | 1.71e-5 | 2.17e-5 (+27 %) | 8.17e-5 | 8.66e-5 (+6 %) |
| T_g max, all steps | 1.954 | 1.963 | 1.936 | 1.938 |
| T_l max, all steps | 0.2125 | 0.2290 | 0.2738 | 0.3372 |
- D and E finish, no failed cells. Largest relative energy residual 8.8e-6 / 1.6e-5. Cost per step as with the linear plane (0.25 s at equal load).
- `linear` reproduces B and C: identical without -ffast-math; with it, relative differences up to 5e-12 after 20 steps.
- **Time-step error of the coupled step at the case's dt** (t 0.21 to 0.42, modeled): evaporated mass with 8 sub-steps against 1: +0.63 % linear, +0.10 % nonlinear.
- **T_l peak at step 137 traced (E), CLOSED:** transport brings a sliver of liquid (volume fraction 1.8e-10) into a cell of hot gas (T_g 1.88); the face step heats it towards the temperature of the plane. The state before the step is consistent, energy balances, and the single-cell driver reproduces the step to all digits. One step gives 0.338, 1e4 sub-steps 0.399, an independent wet-bulb estimate 0.406: the peak is real and one step is below it. The heat involved is negligible, and the cell is back at 0.209 one step later. In B the sliver has 16 times more mass and less gas conductance (0.216). C and D not traced; the same cause is likely [hypothesis]. Files: trace/.
- Merged class: nucleation check and items 4 to 6 of test_e repeated, results identical to class_copy.
- Not tested: entropy of the cells (no monitor), nucleation or a vanishing phase in the flow (never happened), sub-steps in resolved mode, other meshes, 3D.
