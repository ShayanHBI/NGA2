# Spec: option C on a mesh oblique to the interface (2D, standalone Python, `python -I oblique.py`)
Background: ~/Desktop/relaxation_framework/design/gas_supply.tex. 1D predecessor: drivers/gas_supply/{supply,exchange}.py and drivers/profile_shape/prof.py there (reuse G_exp, G_lev, and the similarity ODE set-up of `exact`/`flow`; add those folders to sys.path by absolute path). Env: source ~/venv/combustion/bin/activate. Work only in this directory. Edit nothing in ~/Desktop/relaxation_framework or ~/Repositories.

## 1. Geometry (dx=1)
Cells [i,i+1]x[j,j+1]. Plane through P0 with tangent t=(cos A,sin A), normal n=(-sin A,cos A), gas at eta=n.(x-P0)>0, s=t.(x-P0). A in {0,5,15,30,45,60,75,85} deg (A and 90-A differ: same staircase, flow reversed). Offsets: P0=k/K*(|sin A|+|cos A|)*n shifted by a small irrational amount, K=8 for A=0, else 4.
Per cell, by polygon clipping: gas area V, gas barycentre xb, plane segment (length AI, midpoint), per face the wetted (gas) length w and its end points. Interfacial: 1e-9<V<1-1e-9. dg = eta(xb). xI = point of the plane nearest the cell centre.

## 2. Exact flows, Pr=0.65, theta=0 on the plane, 1 outside
r=dx/ell in {0.66,1.8,5.3} ("Re 100, 1000, 1e4 at 10 cells"), ell the exact conduction length.
S, planar stagnation: a=1, F'''+F F''+1-F'^2=0, Theta''+Pr F Theta'=0, g=Theta'(0); lam=sqrt(nu/a)=g/r; psi=sqrt(a nu) s F(eta/lam) (u_s=a s F', u_n=-sqrt(a nu)F); theta=Theta(eta/lam). Exact plane flux D/ell uniform, D=nu/Pr. Pressure p=-a^2 s^2/2-a nu(F^2/2+F').
P, flat plate: U=1, F'''+F F''/2=0, Theta''+(Pr/2)F Theta'=0, lam(s)=sqrt(nu s/U), ell(s)=lam(s)/g, nu such that ell(5)=1/r; psi=sqrt(nu U s)F(eta/lam(s)). p=0. Here s is the distance from the leading edge.
Face volume fluxes from differences of psi at the end points of the wetted part, psi=0 on the plane: divergence-free to round-off in every cell, cut cells included.
Windows for the result (plane midpoint in the window): S-front s in [-2.5,2.5]; S-side s in [2.5,7.5]; P s in [4,9]. Computed region: S s in [-6,11], P s in [2,12], 0<eta<H, H=max(8, 8 lam). Every value needed outside the region is the exact one (theta: exact at the cell centre).

## 3. Velocity of the "solver"
- `exact`: exact fluxes everywhere.
- `slow b`, b in {0, 0.25}: every wetted face of an interfacial cell carries b times its exact flux (still divergence-free). The other faces (both cells pure gas) from the steady incompressible Navier-Stokes equations on the staggered mesh: unknown face velocities and cell pressures of the pure cells, nu as above, faces of interfacial cells given (velocity = flux/w, zero if w=0), faces inside liquid zero velocity, outer faces exact, except at the downstream ends (S: both ends, P: s>12), where the face velocity is an unknown and the pressure beyond is the exact one. Viscous term: 2nd-order 5-point. Convection: the upwind WENO of supply.py (`sw`, 3 points), Picard iterations with under-relaxation on sparse direct solves until the change is <1e-8; if it does not converge say so and use 1st-order upwind for those cases (mark them).
Report the tangential gas speed over the exact one, cell means, in the first and second layer of pure gas cells (layer 1 = pure cells sharing a face with an interfacial cell; layer 2 = the next), per window. Runs of NGA2 gave 0.64-0.87 and 0.94-1.00 with 0.20-0.39 in the interfacial cells.

## 4. Steady energy balance of each gas cell i (faces f, neighbour j, phi_f outward volume flux)
sum_f [ phi_f theta_f - w_f D (theta_j-theta_i)/d_f ] + D AI_i theta_i/deff_i - sum_{f interfacial-pure} S_f (theta_j-theta_i)*(+1 for the interfacial cell, and the opposite amount to the pure cell) = 0
d_f = |component along the face normal of xb_j-xb_i| (as NGA2). theta_f: `weno` = 3-point upwind WENO of supply.py on cell values, donor value where the far upwind cell holds no gas; `band` = the same, but the donor value on every face of an interfacial cell. Nonlinear weights by Picard.
deff: `resolved` dg; `exponential` ell*G_exp(2dg/ell); `Leveque` ell*G_lev(2dg/ell). ell: exact local value, or `fit` (section 5).

## 5. Supply S_f (volume flux, >=0) of an interfacial-pure face, e = unit normal out of the interfacial cell
Model velocity in the frame of the cell, position eta,s' relative to xI: u_t=(us+L s')psi(eta), u_n=-L*int_0^eta psi, psi(eta)=(x G_lev(x))' i.e. int_0^x exp(-C q^3)dq = gammainc(1/3,C x^3), x=eta/lu, int_0^eta psi = eta*G_lev(eta/lu), 1/lu=max(1.2326 sqrt(max(L,0)/nu), 0.332 sqrt(|us|/(nu Lc))), Lc=inf for S, s of the cell for P. (Check: G_lev(x)*x is the integral of the profile.)
Eq. 6 of the note: S_f=max(0,-e.(u_mod(x_f)-u_f)) at the face centre x_f, u_f the solver's face velocity in the same frame.
Sources of us,L:
- `C-true`: us,L of the exact outer flow at xI (S: a s, a; P: U, 0), frame at rest.
- `C-fit`: least squares of NGA2 (heat_rate_tools.f90 `lr_fit`, dim 2, kappa=0): samples = solver face velocities with both cells pure gas, 0<eta<=2.5, |s'|<=2.5, minus e.ui, ui = mean of the two (mixture) face velocities of the cell per direction, mixture face velocity = flux/1; model u_t=(us+L s')erf(eta/2), u_n=-L*int_0^eta erf(q/2)dq. Unknown us, L. Fewer than 4 samples: S_f=0 and resolved. u_f minus ui too. L<0 kept in u_mod, max(0,L) in the lengths.
- `C-fit-ell`: C-fit and also ell of deff from the fit: 1/ell=max(0.5707 Pr^0.3945 sqrt(max(L,0)/nu), 0.332 Pr^(1/3) sqrt(|us|/(nu Lc))).
- `C-exact`: S_f=max(0, exact inflow - solver inflow) through f.
- `C-normal`: S_f=max(0, (e.n)*L*int_0^eta psi) with the true L (normal part only, diagnostic).
- `C-true-20`, `C-true+20`: us and L of C-true times 0.8 and 1.2.

## 6. Checks first (print each number)
1. psi fluxes against quadrature of the velocity on 20 random cut faces; largest |div|.
2. `exact` velocity, `resolved`, r=0.05 for S with window and region scaled so the layer is covered (or r=0.1), A=0 and 30: flux error (should tend to 0).
3. A=0, S, b=0: spread of the flux along s (should be small).
4. Global scalar conservation: plane flux = net inflow through the region boundary, to round-off.

## 7. Output
results.csv (flow,window,r,A,offset,velocity,conv,deff,variant,flux_error) and results.txt with tables: for each window and r, rows = variant (exact velocity without exchange; slow b without exchange; each C variant with slow b), columns = A, entries = mean over the offsets of (sum flux AI)/(sum exact AI)-1 in %, for deff Leveque and exponential, conv weno; then a short table of the largest |error| over A per variant for both conv. Layer speeds table. Total run time under 10 min in the foreground (precompute per geometry; use sparse solves).
Do not change equations to improve results. Report failures as numbers.
