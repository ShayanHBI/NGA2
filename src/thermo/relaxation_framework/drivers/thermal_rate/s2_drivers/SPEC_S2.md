# S2.1 spec — standalone drivers for the local thermal rate and the velocity fit (lead, 2026-12-17)

Theory: ~/Repositories/NGA2/src/thermo/relaxation_framework/refs/local_rates/sections/lr_resolved.tex, lr_subgrid.tex, lr_fit.tex, lr_decisions.tex (items 3–14).
Everything here is nondimensional unless said: Δx = 1, U∞ = 1. Fortran in NGA2 style (real(WP), 1.0_WP, 3-space
indent, .eq./.ne., no spaces around operators, 1–2 line comments). Link only
~/Repositories/NGA2/src/libraries/precision_dp.f90. Build objects and .mod files ONLY in an absolute scratch dir
(`-J <abs scratch>`), never in this folder or in the repo. Sources and results stay in this folder (s2_drivers/).

## 0. The module under test: `heat_rate_tools.f90` (will be copied into the repo unchanged)
`module heat_rate_tools`, `use precision, only: WP`, pure procedures only, no I/O, no test hooks.

1. `pure real(WP) function lr_H(x)` = 𝒢(x)/x = (x−1+e^{−x})/x², x ≥ 0. Series Σ_{n≥0} (−1)^n x^n/(n+2)! for
   x ≤ 0.5 (sum until the term < epsilon·sum, at most 30 terms), direct formula otherwise. lr_H(0)=1/2.
2. `pure real(WP) function lr_inv_ell(a,Us,nu,Pr,L,dim)`: 1/ℓ of eq. lr_ell =
   max(c_F Pr^{n_F} sqrt(a/ν), 0.332 Pr^{1/3} sqrt(Us/(ν L))); dim=2: c_F=0.5707, n_F=0.3945; dim=3: 0.5392, 0.3825.
   a<0 or Us<0 treated as 0 (caller passes a = max(0,trΛ) anyway).
3. `pure real(WP) function lr_L(kappa,dx,dim)`: L = max(1/|κ_c|, dx) (2D), max(2/|κ_c|, dx) (3D); κ_c=0 → huge(1.0_WP).
4. `pure real(WP) function lr_rate(Sigma,dl,dg,kl,kg,inv_ell)`: R_T = Σ/(dl/kl + d_eff/kg),
   d_eff = 2·dg·lr_H(2·dg·inv_ell) (never form ℓ itself; inv_ell=0 is the resolved flux, d_eff=dg exactly).
5. `pure real(WP) function lr_un(eta,trL,kappa,dx,dim)`: normal velocity of the model.
   3D (eq. lr_un3): −trΛ/(1+κη/2)² · [η Ψ(η) + (2dx/√π)(e^{−η²/(4dx²)}−1)], Ψ=erf(η/(2dx)).
   2D (eq. lr_un2): −trΛ/(1+κη) · ∫₀^η Ψ(η')/(1+κη') dη', 6-point Gauss–Legendre on [0,η] (decision 7).
6. `pure subroutine lr_fit(dim,ns,xf,ef,uf,ui,n,xI,kappa,dx,Us,a,nfit,ok)`:
   in: ns candidate faces (the caller gives every face of the ±3-cell stencil whose two cells are pure gas),
   xf(3,ns) face centres, ef(ns) ∈ {1,2,3} face direction, uf(ns) face velocity (lab frame), ui(3) velocity of the
   interfacial cell, n(3) unit PLIC normal into the gas, xI(3) point of the plane nearest the cell centre, κ_c, dx.
   out: Us (after limiter), a (= max(0,trΛ) after limiter), nfit = |𝒩|, ok (.false. = fallback to resolved flux).
   Steps (lr_fit.tex): frame u_f − ui(ef); r = xf−xI, η = n·r, r_t projections on t (2D: t=(−n2,n1,0)) or on an
   orthonormal pair t1,t2 ⊥ n (3D); keep 0<η≤2.5dx and |r_t|≤2.5dx; fallback if κ_c·dx ≤ −0.4 (2D) / −0.8 (3D) or
   nfit < 2·nunk (nunk = 2 in 2D, 5 in 3D); model column of each unknown = e_f·(u_t + u_n n) with
   u_t = (U_s + Λ r_t) Ψ/(1+κη) (2D) or Ψ/(1+κη/2) (3D), u_n from lr_un; unknowns 2D (U, Λ), 3D (U1,U2,Λ11,Λ12,Λ22),
   Λ symmetric. SCALE: use r_t/dx as coordinate and Λ·dx as unknown (velocity units) so the normal matrix is O(1)
   for any dx; unscale after. Normal equations by Cholesky; singular (pivot ≤ 1e-12·max diagonal) → fallback.
   Limiter (decision 14): u_max = max|frame-corrected u_f| over 𝒩, r_max = max|r_t| over 𝒩; U_s = min(|U_s|, u_max),
   a = min(max(0,trΛ), u_max/r_max). Also return (optional args or a second routine) the raw |U_s|, U_s vector and trΛ
   for the driver diagnostics.

## 1. Driver A `test_rate_formulas.f90` (target: round-off)
A1 lr_H vs a real(16) reference of (x−1+e^{−x})/x² (series in quad for x<1e-3) on 200 log points x ∈ [1e-12, 1e4]:
   max relative error (expect ≤ ~4 ε).
A2 limits: inv_ell=0 → d_eff = dg bit-exact; thin layer 2dg/ℓ = 1e8 → d_eff vs quad reference ℓ(1−(1−e^{−x})/x);
   thick 2dg/ℓ=1e-8 → d_eff/dg − 1 vs −x/6 (rel. ≤ 1e-6 of x/6). Bound d_eff ≤ min(dg,ℓ) and modeled R_T ≥ resolved
   R_T on 1e5 random inputs (log-uniform dg, ℓ, k ratio 1e-3..1e3): count of violations (expect 0).
A3 planar slab: cube Δx=1 cut by a plane ⟂ x at liquid fraction f ∈ {1e-3,0.01,0.3,0.5,0.9,0.999}: Σ=1, dl=f/2,
   dg=(1−f)/2, kl/kg ∈ {1e-2,1,25,1e2}. lr_rate(inv_ell=0)·(T_l−T_g) vs the flux of the two linear profiles built
   independently (T_I from flux continuity, eq. lr_TI; flux = k_l(T_l−T_I)/d_l): rel. error. dg=0 or dl=0 alone: finite.
A4 lr_inv_ell: Pr=0.7 coefficients c_F Pr^{n_F} = 0.49587 (2D) and 0.47049 (3D) to 5 digits; branch switch at the
   right U_s for given a; lr_L for κ_c = 0, ±0.1, ±10 in 2D/3D.

## 2. Driver B `test_un_continuity.f90` (the separate continuity test)
Model field built from lr_un on a curved surface, divergence by 4th-order central differences in Cartesian
coordinates (step 1e-3·dx), at η ∈ {0.1,0.5,1,1.5,2,2.5}·dx and 5 surface positions away from the poles.
Surface: circle (2D) / sphere (3D) of radius R ∈ {5,10}·dx, centre c, ρ = R + σ η, σ=+1 convex (gas outside,
κ_c = +1/R 2D, +2/R 3D), σ=−1 concave (gas inside, κ_c = −1/R, −2/R). Tangential field with uniform surface
divergence D=1: 2D V(s) = D·s along the arc (s = Rθ); 3D V_θ = D R tan(θ/2) ê_θ. Velocity:
u = V Ψ(η)/(1+κ_cη) ê_t (2D) or V_θ Ψ(η)/(1+κ_cη/2) ê_θ (3D), plus lr_un(η,D,κ_c,dx,dim)·σ ê_r.
Report max |∇·u|/|D|. Expect: 3D at FD level (≤1e-8), 2D ≤ ~1e-6 (quadrature, check D2). Control: the same field
with the 2D formula used in 3D (κ_c in place of the mean) must show the 12–30 % violation (relative to |∂u_n/∂η|).

## 3. Driver C `test_fit_sphere.f90` (decisions 5–14; acceptance of the note)
Grid Δx=1, sphere (3D) or circle (2D) of radius R ∈ {3,5,8}, centre c = (0.37,0.21,0.13) (2D: (0.37,0.21)), box
R+7 cells around it. Cell type from exact geometry: liquid if all corners inside, gas if the minimum distance from c
to the cell box > R, else interfacial. Interfacial cell: VF by 20³ (2D 20²) midpoint sub-samples; skip VF<1e-3 or
>1−1e-3 (count them); PLIC plane: n = (x_cell−c)/|…| (into the gas), offset by bisection so the sub-sampled liquid
fraction below the plane equals VF; x_I = nearest point of the plane to the cell centre; κ_c exact (1/R 2D, 2/R 3D).
Candidate faces: all faces with both adjacent cells in the ±3 stencil and both pure gas; face value = exact velocity
component at the face centre.
Exact flow (drop frame), stream U∞ along +z (2D: +y), θ from that axis, P(η) = erf(η/2), η = r−R:
- PRIMARY (slowed layer, divergence-free): 3D Stokes stream function ψ = ½ sin²θ G(r), G' = P(r−R)(2r+R³/r²),
  G(R)=0 → u_r = cosθ G/r², u_θ = −sinθ G'/(2r) (= P × potential-flow u_θ). 2D ψ = sinθ G(r), G' = P(1+R²/r²),
  u_r = cosθ G/r, u_θ = −sinθ G'. G by composite Gauss–Legendre to ≤1e-13.
- SECONDARY (report only): literal ψ = ψ_potential·P (3D ψ_p = ½ sin²θ (r²−R³/r); 2D ψ_p = sinθ (r−R²/r)), which
  overshoots by ~25 % near η=2 (a jet, not a slowed layer). Also report PRIMARY with stream direction (1,2,3)/√14
  (2D (1,2)/√5).
Lab frame: add V_d = (0.3,−0.2,0.5) (2D (0.3,−0.2)) to every face velocity; ui = V_d for every interfacial cell.
Exact outer values at x_s = c + R(x_I−c)/|x_I−c|: 3D U_s = 1.5 sinθ, trΛ = −3cosθ/R (windward 3/R);
2D U_s = 2 sinθ, Λ = −2cosθ/R (windward 2/R). a_ex = max(0,trΛ_ex).
Per R report: #interfacial, #skipped, #fallback, min/mean nfit; max over cells of e_U = |U_s,fit−U_s,ex| and
e_a = |a_fit−a_ex|/(windward) for the final (limited) values, and the same for raw |U_s|, raw trΛ, and the U_s vector.
ACCEPTANCE (3D primary, note): max e_U ≤ 0.21, 0.09, 0.05 and max e_a ≤ 0.15, 0.15, 0.12 at R = 3, 5, 8, no fallback
except skipped cells. 2D: report only (no reference numbers).
Dimensional check: rerun R=5 with dx=1e-4 (positions ×1e-4, velocities unchanged): U_s equal, trΛ×1e-4 equal, to 1e-12.

## 4. Planted mistakes (mutation test, ≥6; each must FAIL at ≥1 radius in 3D primary: e_U or e_a above acceptance, or
more fallbacks than the clean run)
Apply each to a COPY of heat_rate_tools.f90 (scripted string replacement that must match exactly once; abort if not)
or as a driver-side flag where the mistake is in the caller; build and run each separately; the clean module is never
edited. Report a table mutation × R (e_U, e_a, #fallback, caught yes/no), 3D and 2D.
M1 n flipped (fit uses −n everywhere). M2 curvature factor dropped (κ=0 in u_t and u_n). M3 erf width dx instead of
2dx. M4 frame: ui not subtracted. M5a u_n omitted. M5b 3D u_n with the 2D form and κ_c (single power, 1+κη).
M5c 3D u_n with (1+κη/2) to the first power. M6a (caller) face centre placed at the adjacent cell centre (half-cell
shift along e_f). M6b η and r_t measured from the cell centre instead of x_I. M7 (caller) stencil ±2 instead of ±3.
A mutation that is NOT caught is a finding, not a failure to hide: report it.

## 5. Deliverables
s2_drivers/: heat_rate_tools.f90, the three drivers, a Makefile (targets rate, cont, fit, mut; FC=gfortran,
-O2 -ffree-line-length-none, -J/objects in an absolute scratch dir), results_s2.txt (all tables above, plain text).
Return to the lead: the numbers only (tables), build commands, any deviation from this spec in one line each.
