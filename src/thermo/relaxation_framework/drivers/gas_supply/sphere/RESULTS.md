# Sphere test: result (2026-12-25). CLOSED
- **Verdict on curvature: none (void/undecided).** Loss of the step over 0-90 deg 5.67 points (limit 5), over 0-60 deg 3.4; the rule is void anyway: the plane area misses its 1 % check (worst 3.3 %, mean -2.3 % at dx/R 0.2) and 4 of 8 positions of the step at Re 1600 are not converged (converged ones only: loss 5.60). Up to about 2 points of the loss may be the lost plane area [estimate].
- **The test contains the failure of the drop:** step, dx/R 0.2, Re 100, whole sphere -8.0 % (drop -8.6 %); the same for gas speeds 0.25, 0.4, 0.65 (-7.8 to -7.9 %).
- ell is not the cause: with the exact ell the loss is 5.62. With exact face values it is 0.95.
- Unlike the drop, the step does not lower the flux here over the whole sphere (solver alone -8.8 %).
- Flat control within 0.41 point of ../thick; H = 14 changes E by -0.35.
- **Fix: curved layer profile**, SPEC_curved.md, curved/results.txt: +1.6 / +0.2 / -2.1 % at Re 100 / 400 / 1600. Two of its limits missed as written (still sphere moves 2.9 points against two-point, onto the exact value; scalar up to 1.014, in the outer gas at Re >= 400, nearly as large without the step).
Files: coarse/ (results.txt, results.csv), ref/ (reference flow; its npz solutions are not stored, `python ref.py solve` remakes them), curved/.
