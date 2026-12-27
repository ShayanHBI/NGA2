# Spec: modeled convected fluxes on the faces next to the interface (2D, Python, `python modflux.py`)
Theory: ~/Desktop/relaxation_framework/design/modeled_face_flux.tex (read it first; equation numbers below are its). Base: oblique.py here (Flow, Geom, NS, Energy, lr_fit, deffs, offsets, setup, WIN, SR), value.py (Th, I, slab, face means), diag2.py (solver with prescribed convected fluxes on some faces; its "none" rows agree with oblique.py). Do not modify these three; import them. dx=1, rho=1, theta_I=0, theta_inf=1. Work only in this directory.

## Mass fluxes (volume flux on every wetted face)
- `exact`; `slow0`, `slow.25`: as in oblique.py (NS cached per case to disk once and reused).
- Corrected fluxes from node values of the stream function: psi_c = psi_sol + w(eta)*(...) at the mesh nodes in the gas, 0 in the liquid; the flux of a face is the difference of the values at the ends of its wetted part (cut point on the plane: psi=0). w=1 for eta<=h1, 0 for eta>=h2, cos ramp 0.5*(1+cos(pi*(eta-h1)/(h2-h1))) between.
  (a) `sol`: psi_sol by summing the solver's fluxes along mesh edges from a node in the liquid (check path independence to round-off); correction w*(psi_mod-psi_sol).
  (b) `fit`: correction w*dU, dU = (us+L s')*max(0, eta*G_lev(eta/lu) - eta*erf(eta/2) - 2/sqrt(pi)*(exp(-eta^2/4)-1)).
  psi_mod = (us+L s')*eta*G_lev(eta/lu), lu as in oblique.py `model`.
  Each node takes the average over the interfacial cells c with |s_node-s(xI_c)|<2.5, weights 1-|s_node-s(xI_c)|/2.5, s' relative to xI_c.
  us,L: `true` (exact outer flow at xI_c) or `fit` (lr_fit, literal, relative to ui). For (a) with `fit` add t.ui to us (psi_sol is in the frame at rest); for (b) no addition.
- Check: net flux out of every region cell equals that of the solver's fluxes (to 1e-12).

## Convected value
- `weno` (as before), `ex` (exact flux-weighted theta of the face, on set I+1; WENO elsewhere), `mod`: eq. (8): theta_f = theta_U * <Theta>_f/<Theta>_U with U upwind for the corrected flux, psi- and Theta-means over the wetted face by Gauss quadrature, <Theta>_U = G_lev(2dg/ell) in an interfacial cell and eq. (9) in a pure cell. Implicit in theta_U (linear). Two face sets: `I` (faces of interfacial cells), `I+1` (also faces of the first pure layer, as in diag2.py). WENO elsewhere. If U lies outside the region use its exact value.
- ell, lu: exact (`true`) or from the fit formulas of `C-fit-ell` in oblique.py (`fit`); pure cells take the average over interfacial cells with the same weights as the nodes. deff Leveque with the same ell.

## Cases (all: S and P, r=0.66,1.8,5.3, A=0,5,15,30,45,60,75,85, offsets as before; windows as before)
V0 exact flux + weno (must reproduce the "exact velocity" rows of oblique.py results: ~/Desktop/relaxation_framework/drivers/gas_supply/oblique/results.txt)
V1 exact flux + mod on I; V2 exact flux + mod on I+1 (true ell)
M0 slow + weno, no correction (reproduce); M1 slow + (a) true + ex
B1 slow + (a) true + mod I+1, true ell; B2 slow + (b) true + mod I+1, true ell; B3 slow + (a) fit + mod I+1, fit ell; B4 slow + (b) fit + mod I+1, fit ell; B4I = B4 with set I; N1 slow, NO flux correction + mod I+1 true ell
Each slow case for b=0 and 0.25. Default h1=2, h2=4. For B1 and B4 also (1.5,3), (2.5,5), (2,6).

## Output
results.csv; results.txt: per window and r, rows = case, columns = A, entries = offset-mean flux error in %, last column largest |error|; then one summary table of the largest |error| over A (columns window x r), and the same for the largest single offset; largest theta anywhere (upper bound check) and smallest theta per case; tangential speed ratio over exact in interfacial cells / layer 1 / layer 2 / layer 3 after the correction (window means); numbers of non-converged solves. All checks printed in checks.txt.
Run time: aim at about one minute per run with multiprocessing (set OMP_NUM_THREADS=1, 8 processes). Do not change equations to improve results; report failures as numbers.
