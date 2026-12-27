# Spec: missing flow from the solver's own fluxes, strip potential (Python, `python missflow.py`)
Theory: design/missing_flow.pdf. Previous work: ../modflux (2D, modflux.py), ../dropfit (stored drops, dropfit.py). Import them, do not modify them. dx=1 unless said.
Env: source ~/venv/combustion/bin/activate. Never write in ~/Repositories or ~/Desktop. No background runs. Do not tune anything to improve agreement; report failures as numbers.

## 1. Definition to implement
Input: gas volume flux phi_f of every face (positive along +x,+y,+z), zero on faces without gas.
Field w (lowest-order Raviart-Thomas): in a cell, w_x is linear in x between the two x-face values phi/dx^2 and constant in y,z; same for y,z.
Node normals n_a (unit, from liquid to gas), one per mesh node. For an edge e from node a to node b (positive axis direction) the strip is X(al,t)=(1-al)*x_a+al*x_b - t*((1-al)*n_a+al*n_b), 0<=al<=1, 0<=t<=T, T large enough that the strip ends in cells whose faces all have phi=0.
A_e = int int w(X) . (dX/dal x N(al)) dt dal, N(al)=(1-al)*n_a+al*n_b.
SIGN: chosen so that for a flat interface and tangential w, A_e=int_e (U x n).dl with U=int u_t d eta. Check this sign on w=(1,0,0) above z=0.
t-integration: split at every cell crossing, exact on each piece (integrand is polynomial there). al-integration: Gauss, m points (default 4); report convergence for m=2,4,8,16.
Face flux of an edge field: circulation (Stokes) = sum of the signed edges around the face.
Dry-edge step: an edge is dry if it has no part in the gas. The faces with four dry edges have phi=0, so A on dry edges is a gradient: c(node)=sum of A along dry edges from a node deep in the liquid (all its edges have A=0) to the node, stepping along the axis of the largest |n| component; c=0 at gas nodes. A'_e=A_e-(c_b-c_a). Then A'=0 on dry edges.

## 2. Check A: flat interface in 3D, known flow
Box of about 14^3 cells, plane through a random point near the centre, 12 random normals plus (0,0,1), (0,1,1)/sqrt2, (1,1,1)/sqrt3. Known potential U=(us+La s) * int_0^eta psi, psi=Leveque profile of modflux.py (Th, Ith), thickness lu constant, 1/lu in {0.5,1.5,4}; us random unit vector in the plane, La random symmetric 2x2 with norm 0.2. Edge values Aex=int over the part of the edge in the gas of (U x n).dl (Gauss, 12 points); phi=curl Aex (exact, since U=0 on the plane).
Solver flows: S1 phi exact. S2 "slow": edge field = 0.25*Aex on all edges of interfacial cells, Aex elsewhere, phi=curl. S3 = S2 with a random +-10 % (of |Aex|+0.05) change on every edge with a part in the gas within eta<3.
Print, on faces well inside the box (choose the margin so the strips stay in the box) and max over normals:
 A1 max|curl A_e - phi| and the same for A' (m=4,8,16), relative to max|phi|: must go to zero with m; say how small.
 A2 correction phi_c=phi+curl(vp*(Aex-A)) with vp=1 for eta<=2, cosine ramp to 0 at eta=4 (eta at the edge midpoint), 0 on dry edges, for A=A_e with dry edges simply zeroed, and for A=A'. Error phi_c-phi_exact on faces of interfacial cells and on faces with all edges at eta<=2, rms and max relative to rms phi_exact there; also net flux change of every cell (must be round-off).
 A3 on S1, the same error over the ramp region (2<eta<4): spurious part made by the gauge.
 A4 the furthest cell touched by a strip of an edge with eta<4, in cells per direction, from the edge (ghost cells needed).

## 3. Check B: sphere
Sphere R=5, centre random (4 offsets), at rest. Axisymmetric flow u_theta=1.5 sin(th) h psi(eta/lu), h of F4 in dropfit SPEC, lu=1 constant, stream function by continuity; exact potential A_phi e_phi with Stokes stream function/(r sin th); edge values over the part of the edge outside the sphere; phi=curl. Node normals: (i) radial, (ii) radial with random tilt of 5 degrees per node. Print A1 and A2-type errors (correction target = the exact edge values, solver = slow version as S2) and max|A'-Aex|/max|Aex| for eta<4.

## 4. Check C: 2D
In 2D the strip is the ray from the node, value = int w x n dt = stream function. For all jobs of modflux.jobs_all() and b in {0,0.25}: solver fluxes from m.ns_vel (first `python modflux.py checks` in ../modflux writes nscache there, about 10 s), psi from Nodes.psi_solver. Print max |ray value - psi| over the gas nodes with 0<eta<4 of the region (nodes whose ray stays in the computed cells), over max|psi|.

## 5. Check D: stored drops (dropfit.load, cells_of, fit; 10 cells per diameter)
Cases Re100_cpd10_res_cfm, Re1000_cpd10_mod_cfm, Re10000_cpd10_mod_cfm, the five times. Fluxes: phi_f=(face velocity - liquid velocity of the drop).e_f * gas area fraction of the face (from the PLIC planes, mean of the two cells; 0/1 for pure cells) * dx^2.
D1 net flux of the interfacial cells and of the first gas cells over (U_rel dx^2): rms (the stored velocity is not the flux used by the solver).
D2 above the plane point xI of each interfacial cell, along its normal, at eta/dx=0.5,1,1.5,2,2.5,3,4: Usol=int w_t dt from the liquid up to eta (component along us of the F4 fit). Umod=us*int_0^eta h psi (F4: us, a, lu), dU=Umod-Usol. The present estimate dUerf=us*[int_0^eta h psi - int_0^eta h erf(eta'/2dx)] (>=0). Bins of the angle from the front 15-45, 45-75: area-weighted mean of Usol, Umod, dU, dUerf, all over (1.5 U_rel sin(th) dx), and dU/dUerf as ratio of the means; mean and rms over the five times.
D3 curl A' - phi on the faces of the interfacial cells over rms phi (node normals = weighted mean of the PLIC normals of the interfacial cells within 2.5 dx, normalised).

## 6. Output
results.txt with one table per check, checks first; total under 5 min in the foreground (OMP_NUM_THREADS=1, up to 8 processes). Return: the printed numbers and every departure from this spec.
