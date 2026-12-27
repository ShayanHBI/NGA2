# Option C on a mesh oblique to the interface (session 31, 2026-12-24). No code or tex changed.
Labels: verified = computed here in 2D; hypothesis = not tested. Spec: SPEC.md. Runs: `python oblique.py` (80 s), `diag.py` (40 s), `diag2.py` (5 s).

## 1. Question and set-up
Does the mass-neutral exchange with the pure gas neighbour (option C of design/gas_supply.pdf) repair the gas supply when the mesh is oblique to the interface? Criterion set beforehand: flux error below 10 % at all angles, otherwise stop C.
2D, exact similarity solutions as reference (planar stagnation flow, flat plate), Pr 0.65, 8 angles from 0 to 85 deg, 4 to 8 plane positions, cell size over layer thickness r = 0.66, 1.8, 5.3 (Re 100, 1000, 10^4 at 10 cells/D). Gas on the faces of the interfacial cells at 0 or 0.25 of its exact speed, coarse Navier-Stokes in the pure gas. Results in three windows, distances in cells: front (|s| < 2.5, stagnation flow), side (2.5 < s < 7.5, stagnation flow), plate (4 to 9 from the leading edge).

## 2. Largest flux error over the angles, %, Leveque profile, WENO [verified]
| | front 0.66 / 1.8 / 5.3 | side 0.66 / 1.8 / 5.3 | plate 0.66 / 1.8 / 5.3 |
|---|---|---|---|
| exact velocity, no exchange | 5 / 5 / 9 | 5 / 34 / 25 | 19 / 77 / 58 |
| speed 0.25, no exchange | 31 / 45 / 30 | 29 / 33 / 29 | 15 / 17 / 23 |
| speed 0.25, C, true us and a | 29 / 35 / 26 | 20 / 27 / 17 | 35 / 71 / 41 |
| speed 0.25, C, fit of NGA2 | 28 / 33 / 35 | 20 / 39 / 24 | 29 / 70 / 41 |
| speed 0.25, C, exact missing supply | 30 / 35 / 26 | 21 / 28 / 18 | 34 / 69 / 41 |
| speed 0, C, true us and a | 38 / 50 / 61 | 30 / 49 / 69 | 29 / 46 / 77 |
All angles and the exponential profile: results.txt. **C fails**, with either profile.
- Aligned with the mesh C works as in 1D (front, speed 0.25: -2 to +1 %). At 45 deg on the front it removes only 1 to 10 points of a 30 to 45 % loss.
- The supply model is not the limit: the exact missing supply gives the same errors.
- Reason, front, speed 0: the gas of the first pure layer is itself short of fresh gas (its mean scalar is 0.74 and 0.77 of the exact one at 45 deg, r = 0.66 and 1.8), and C returns the spent gas to it (then 0.63 and 0.67). diag.txt.
- On the side and the plate C has errors of both signs (-27 to +71 % at speed 0.25): eq. (6) then contains the tangential velocity, the risk named in the design note.
- Using only the normal part of the velocity in eq. (6) is better on the front and side (at most 27 % and 23 % at speed 0.25), still a failure.

## 3. Second finding: the exact velocity fails too [verified]
With the exact velocity the flux is up to 34 % (side) and 77 % (plate) too HIGH on oblique meshes, and up to 14 % on aligned ones. So a perfect version of A or B, with today's convection scheme, does not meet the criterion either.
Cause (diag.py, exact velocity, everything else unchanged): with the exact convected flux on all faces the error is at most 2.6 % at every angle, r and window. The Leveque layer model and the two-point conduction are therefore accurate on oblique meshes; the whole error is the convected face value (WENO, or the donor value of the energy in the band, which is worse: up to 119 %).
Where (diag2.py, separate solver): exact convected flux only on the faces of the interfacial cells, WENO elsewhere: at most 12 % (plate, r = 1.8, 60 deg; side 10.5 %; front 6 %). With the faces of the first pure layer as well: at most 5.3 %.

## 4. Consequences
- C is stopped. A alone is not worth a new flow solver: it repairs the velocity and leaves the convected value.
- The missing supply (flux too low) and the convected value (too high) have opposite signs. At speed 0.25 the plate at r = 1.8 is only -17 to +3 % off. The fair agreement of the drop runs may partly be this cancellation [hypothesis]; repairing the velocity alone could then make Sh too high.
- Candidate: on the faces of the interfacial cells take velocity AND convected value from the layer model, i.e. the flux q_f = integral over the wetted face of u_mod.e * theta(eta), with the Leveque profile that already gives d_eff. This is option B plus the profile.

## 5. Limits
- 2D, laminar, steady, plane interface at rest. No drop, no evaporation outflow, no curvature.
- The tests of section 3 use the exact velocity everywhere. The slow gas of the first pure layer (0.4 to 0.8 of the speed here at 45 deg, 0.64 to 0.87 in NGA2) is not repaired by the candidate; not tested.
- Navier-Stokes did not converge with WENO in 6 of 432 cases; 1st-order upwind used there (moves an averaged entry by at most 7 points). 10 of 22032 scalar solves not converged. In diag2.py 3 of 432 solves hit the iteration limit. The WENO balance can have several steady solutions: about 5 points of ambiguity per plane position.
- Fine-mesh check, exact velocity, resolved flux: at 30 deg the error stays at -1.2 % at r = 0.05 (two-point conduction on cut cells).
