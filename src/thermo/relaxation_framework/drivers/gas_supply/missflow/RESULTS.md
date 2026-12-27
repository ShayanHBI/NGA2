# Missing flow from the solver's own fluxes: strip potential (session 32, 2026-12-24). No solver code or main-document text changed.
Theory: design/missing_flow.pdf. Run in a scratch copy of drivers/gas_supply/: `python missflow.py` (34 s; writes modflux/nscache, dropfit/cache). All tables: results.txt.
Method: edge value = flux of the solver's face-flux field through the strip that hangs from the edge along the normal down to the liquid. One unit normal per mesh node. No global solve, no fit, no erf.
SPEC.md section 1 has the sign of the strip formula reversed (N x dX/dal is right), and its dry-edge step is not needed (proof in the note).

| check | result |
|---|---|
| plane in 3D, 15 normals: face fluxes recovered from the edge values | 1e-14 (edge integral split); m=8 Gauss points without splitting: up to 5 % on single faces of a slowed, perturbed field |
| corrected flux against the exact one, eta <= 2 dx | 6e-14; m=4: 0.8 % rms, m=8: 0.25 % rms |
| net flux of the cells | unchanged to 3e-16 |
| sphere R = 5 dx, radial normals, same error | 0.3 % rms (m=4), 0.02 % (m=16) |
| spurious part in the ramp (solver already exact) | plane <= 0.8 % rms, sphere 0.5 %; 18 % if every node normal is tilted at random by 5 deg: normals must be smooth |
| 2D, 216 geometries, two slowdowns: ray value against the stream function | 1.4e-15 |
| reach of the strips for h2 = 4 dx | 5 cells: ghost layers needed |

Stored drops at 10 cells/D (12 to 33 cells per angle bin, five times): against the strip value the erf estimate is 26 to 29 % too high at 4 dx (15-45 deg), and 15 to 24 % too low at 1 dx (45-75 deg). At 15-45 deg the missing flow is constant from 2 to 4 dx, so h1 = 2 dx is right there. At 45-75 deg it falls by 8 to 17 % beyond 2 dx.
Limit: the drops use stored velocities, not the transport fluxes (4 % rms on the faces of the interfacial cells).
Consequence: the rows "solver stream function" of ../modflux are the results of this method. The test on new cases was run afterwards: PASS, 10.0 % (../newcases/RESULTS.md).
