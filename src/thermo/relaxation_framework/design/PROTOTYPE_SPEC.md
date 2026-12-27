# Prototype of the gas supply step (scratch copy of the solver only). Session 32, 2026-12-24
Theory: modeled_face_flux.pdf (N), missing_flow.pdf (F), low_gas.pdf (L). Coding rules: NGA2/CLAUDE.md. Lengths in dx unless said.
Mirror tree: <scratch>/mirror/{src,tools,examples/gas_over_liq_drop}; build with `make NGA_HOME=<mirror>`; .mod files never in ~/Repositories.

## Place in the time step
New step `apply_gas_supply`, in every sub-iteration, after set_heat_rate and before apply_heat_step. It changes only Q(4), Q(5) of the finest level. It reads the fluxes of the last get_dQdt: SLV(1:3) component 2 (gas volume moved, sign +x), Fx/Fy/Fz components 2, 4, 5 (gas mass, internal energy, vapor; stored with the opposite sign, dQ/dt=+div F). Off: bitwise the present code.

## Decisions (Claude)
1. Input key `Gas supply : off | modeled`, default off; requires the mass step and `Heat rate : modeled`.
2. Outer flow: laminar fit F4 of dropfit.py (samples 1.5 to 3.5 dx, |s|<=2.5 dx, frame of the liquid, potential decay h if kappa>0, else h=1). 1/lu and 1/ell from this fit (lr_inv_ell, with Sc for the vapor). Not enough samples or not converged: the cell gives no model flow and is left out of the averages.
3. Velocity of the liquid u_l of an interfacial cell: mean of the face velocities with both cells liquid within 2.5 dx of xI; none: mixture velocity of the cell.
4. Face wet fraction a_f: mean of the gas fractions given by the planes of the two cells, zero if either is zero. An edge is dry if one of its four faces has a_f=0; its value is zero. (Then no corrected flux enters a cell without gas.)
5. rho_g: one value per edge, the mean over the adjacent cells that hold gas.
6. Modeled value on the gas faces of the interfacial and of the first gas cells. On the other faces with a corrected mass flux: the solver's face value times the corrected mass flux; if the flux changes sign or was zero, the value of the new upwind cell.
7. Plane values: T_I and mdot_I from get_UpsilonC with the conductances of get_heat_rate, Y_I=1-(1-Y_v)exp(-mdot_I/kap); in a pure gas cell and on edges the average over the interfacial cells within 2.5 dx, weights (1-s/2.5)*Sigma.
8. Evaporation outflow: does not enter the edge values (F, Section 3).
9. Distance d_eff in the heat step: exponential as today (user), but the 2D test was made with the Leveque profile, which lowers the gas conductance by about 15 % at Re 1000. Key `Layer profile : exponential | leveque`, both to be run at Re 1000. The user decides afterwards.
10. Correction applied behind the drop as well; report its share in front of and behind 90 deg. The model was tested for attached flow only.

## Stage 1: module gas_supply_tools.f90 (no AMReX), with a standalone driver
gs_psi(x)=P(1/3,C x^3), C=Gamma(4/3)^3, gs_Ipsi(x)=int_0^x psi, gs_G(x)=gs_Ipsi(x)/x (series for small x; no table lookup outside the module; cost matters)
gs_fit: F4 with Us as a vector, Lambda (2x2 in t1,t2), trL, 1/lu, ok
gs_Umod(eta,s1,s2): vector U=(R/rho)(us+Lambda s) int_0^eta (rho'/R) h psi d eta', rho=R+eta, R=2/kappa; plane: (us+Lambda s) int psi
gs_edge_model: int over the part of an edge with eta>0 of (U x n).dl for one cell, 4 Gauss points on that part
gs_strip: A_e of F eqs. (6), (7), dS=(n x dl)dt, exact along the ray (split at the cell crossings), m Gauss points along the edge (default 6), face fluxes passed as three local arrays
gs_ramp: 1 for eta<=2, cosine to 0 at 4
gs_ratio: r_f=<Theta>_f/<Theta>_U (N eqs. (8), (9)); face integrals on 6x6 midpoints with eta>0
gs_donor_test, gs_donor_Y, gs_donor_T: L eqs. (4), (5), (7)
Checks: against dropfit.py (F4) on 50 cells of Re1000_cpd10_mod_cfm; against missflow.py strips() on 200 edges of the sphere and of a drop; ratio against modflux.Faces.ratio for planes containing the z axis; donor rules against lowgas_rule2.py on 20 networks. Expected: round-off, or the stated quadrature.

## Stage 2: solver copy
apply_gas_supply in module gas_supply.f90, 5 ghost layers (own copies), one pass for the donor values repeated until nothing changes, monitor file `supply`: interfacial cells, cells without fit, low-gas cells, passes, max |net corrected mass flux| per cell, change of total vapor and energy (must be round-off), largest and smallest new T_g and Y_v, share of the correction in front and behind.
Tests in this order: off = bitwise identical; uniform gas at rest unchanged; continuity and conservation at round-off; still drop and Stefan within 0.1 %; 50 steps of Re 1000 from the checkpoint. Then ask the user for the three runs at Re 100, 1000, 10^4.
Accept (handoff): Sh at Re 1000 within 5 % of 18.16, Re 100 not worse than now.

## After stage 1 (done: drivers/gas_supply/tools/, all checks at round-off or quadrature error)
11. No fitted cell in the average of an edge: the correction of the edge is zero (not minus the solver's strip).
12. gs_donor_test for the ratios of Y and of T; the end value for both if either fails.
13. Donor passes: until the largest change is below 1e-12 of the range, at most 20; report cells that did not converge.
14. The concave-interface sign error of lr_fit (heat_rate_tools.f90 l.199-200: abs(Rc) must be Rc in s1, s2) is NOT corrected in the copy, so that `off` stays identical; the supply step uses gs_fit. The user decides about the repository.

## After the first solver tests (stage 2: off identical, conservation at round-off, ranks identical; speed ratio next to the drop 0.33-0.59 -> 0.93-1.01)
Failure 1: a cell without gas at the start (1-VF 3e-8) breaks 147 steps after switch-on: its corrected outflow faces had no plane data and used an explicit value.
15. The donor rule (low_gas.tex eqs. (amp), (Yb), (Tb)) holds for EVERY upwind cell with a corrected outflow face, not only for modeled faces. A face without plane data has r=1.
Failure 2: Y_v down to -1.6e-3 in the first gas cells and T_g up to 10 K above the inlet after 200 steps.
16. Conduction and vapor diffusion on the modeled gas faces with the profile conductance (drivers/gas_supply/excess/RESULTS.md). Interfacial faces: factor on H^F of the heat step before its caps (heat with ell, vapor with ell_v). Faces between pure cells: explicit difference (factor-1)*two-point flux in the supply step.
Whether 16 is enough for failure 2 is open.

## Session 33
17. A cell with the end value gives it to all its outflow faces, r=1 (low_gas.tex eq. (r1)). Cures failure 1.
18. Layer thickness of the face values from the cell and the gas sampled at 2.5 to 3.5 dx (bounded_value.tex), key `Face layer : cell`. Cures failure 2. The start value is allowed only with max(1,r,r_hat), for T times c_p/c_v.
19. Decision 16 withdrawn: profile conduction off. It changes the still drop by 6 % (limit 0.1 %). Its gain in the 2D test (plate at Re 100: 14.6 -> 6.8 %) is given up until the still drop is understood.
