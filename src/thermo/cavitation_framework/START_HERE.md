# Cavitation in NGA2: rate-dependent pressure threshold. START HERE
Updated 2026-12-28. History: HISTORY.md. The plan this replaces: doc/old_handoff/START_HERE_2026-12-27_evening.md (its literature map and folder map are still valid; its old folders are now under archive/).

## Goal (user, 2026-12-27)
One clean, paper-style document on a cavitation pressure threshold (nothing transported), implemented in NGA2 and validated against experiments.

## State
- Document: cavitation.pdf (26 pages). Edit doc/parts/*.tex, then `doc/scripts/build.sh <scratch dir>`. Figures: doc/scripts/figs.py, run from doc/.
- Model: p_l < p_cav(T,E) = p_sat - max(s_cav(T), s_r(T,E)). s_cav = De Andrade 2021; s_r solves 8 pi u^3 J = E b^3. E is ONE INPUT PER CASE; planar spall: E = 2 x strain rate (derived).
- Code: in the NGA2 working tree since 2026-12-28, uncommitted. Patch as applied: doc/code/repo_change.diff. It takes the void class out, adds `cav_rate` and the law to relax_igmix_sg_class.f90 (the only solver file changed), the key `Cavitation tension rate`, and whole-cell relaxation in the spall input. The liquid density and K in s_r are taken at p_sat - s_cav, so p_cav depends on T and E only and every caller gets it.
- doc/code/prototype_2026-12-27.diff: older prototype with the rejected local rate; kept for Appendix A only.
- E=0 gives the earlier test 2 result (27.9 against 27.8 MPa at 2 um). An independent Python evaluation of the law (doc/rate/law_tests.py) gives the solver's p_cav.

## Results (spall strength in MPa, final build)
| Bogach test | 2 | 3 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| measured | 42.0 +- 1.5 | 41.0 +- 1.5 | 46 +- 4 | 44.0 +- 1.5 | 39.0 +- 1.5 |
| p_cav(T), 1 um | 28.9 | 28.5 | 22.8 | 31.0 | 31.0 |
| p_cav(T,E), 2 um | 42.9 | 39.9 | 31.0 | 47.3 | 45.4 |
| p_cav(T,E), 1 um | 42.7 | 40.0 | 33.7 | 46.1 | 44.3 |
| p_cav(T,E), 0.5 um | 42.6 | 39.9 | 35.7 (not converged) | 45.8 | 43.8 |

Repeated runs differ by up to 0.4 MPa. Runs: doc/runs (t<test>_T = p_cav(T), t<test>_TE = p_cav(T,E); full_domain, prototype and local_rate hold the domain check, the first prototype and the rejected rate). Rerun: doc/scripts/run_spall.sh with SHORT=1.2e-3,0.4e-3 (short domain, same strengths within 0.1 MPa, about 4 times cheaper).

## Rejected: local tension rate
E = div u + |grad p|/(rho c) works in linear acoustics and fails in NGA2 (tests 2, 3, 5: 30.2, 31.2, 26.5 MPa): it is zero at a pressure minimum, so an undershoot behind the front nucleates at s_cav. General defect of any memoryless rate. Appendix A of the document. Do not retry without a transported history, which the goal excludes.

## Weak points to keep in mind
- The per-case rate was adopted after the local rate had failed in the solver; it was already an option before the runs, and its value follows from the pulse.
- n0 (Herbert) was chosen when the spall strengths were known. Stated in the text.
- The five tests support the level of the threshold, not its rate dependence.
- Test 5 is not converged; from the other tests it would end near 40-41 MPa, still below the measured 42-50. A 0.25 um run was stopped (time step 4 ps after onset, more than an hour left).
- Against the model: test 4 (> 38 MPa, law 36.6), test 8 (22.5, law 35.7), Sosikov at 0.7 C (20-50, law 40-44). All in section 7.
- The novelty sentence of the introduction rests on the notes and two web searches, not on a full search.
- The physics and solver reviews (sections 2, 3) were adapted from archive/onset/parts; their citations were page-checked in November and December, not again now.

## Done on 2026-12-28 (both approved steps)
- Patch applied to the repo, NOT committed. examples/spall builds; test 2 at 2 um gives Ps = 42.7 MPa and p_cav(T0) = -41.10 MPa (expected 42.9 +- 0.4 and -41.10).
- old/, onset/, paper/, relief/, work/ are now in archive/. Nothing was deleted (archive/paper and archive/work hold about 18 GB each).
- After the move figs.py and build.sh run without the old folders: 26 pages, no errors, cavitation.tex unchanged.
- The files the patch replaced or deleted are in archive/relief/code (relax_igmix_nasg_void_class.f90, simulation.f90, input).

## Next step
None approved. Committing the repo change is up to the user.

## Rules
No commits. No repo edits without a go. Never edit an `input` for a test. No constant tuned by running the target simulation. No background runs without asking.
