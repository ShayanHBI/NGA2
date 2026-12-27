# The one 2D test of the modeled face fluxes on new cases (written before the run, 2026-12-24)
Method, nothing changed: modflux.py case B3 (missing flow from the solver's stream function = strip value of missing_flow.pdf; modeled value on set I+1; h1=2, h2=4), us, a, ell from the laminar fit of fitdiag.py, samples 1.5 to 3.5 dx, liquid at rest ("lam 1.5-3.5 rest").
New cases: angles 10, 22, 37, 52, 67, 80 (old: 0 5 15 30 45 60 75 85); plane positions (k+1/2)/4, halfway between the old ones; r = 0.6, 1.2, 3.1, 5.0 (old: 0.66 1.8 5.3; Re about 80 to 9000 at 10 cells). Flows S and P, same windows. Slowdown b = 0 and 0.25.
PASS: |flux error|, mean over the 4 plane positions, below 12 % for every window, r, angle and both b. Otherwise FAIL.
For information only: same fit in the cell frame; NGA2 fit; true us, a; today (M0). Single positions also printed.
Check first: the script on the old cases must give the old rows of fitdiag.txt.
