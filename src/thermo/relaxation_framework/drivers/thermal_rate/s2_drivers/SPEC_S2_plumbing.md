# S2.2 spec — repo plumbing of the local heat rate (lead, 2026-12-17; user said "implement")

Repo: ~/Repositories/NGA2 (branch thermo). No commits. NGA2 CLAUDE.md coding standards. Theory: sections/lr_*.tex.
Abbrev: S = src/amrmpsolvers/amrmpcompstag_class.f90, G = examples/gas_over_liq_drop/src/simulation.f90.

## 1. Module copy
Copy s2_drivers/heat_rate_tools.f90 unchanged to src/amrmpsolvers/heat_rate_tools.f90; register it (and the new
module of sec. 2) in src/amrmpsolvers/Make.package (order: tools before the user).

## 2. New module src/amrmpsolvers/interface_heat_rate.f90
`subroutine get_heat_rate(fs,R_T,model,mu_g,diag)`; fs: class(amrmpcompstag), R_T: amrdata (ncomp 1), model: integer
(HR_RESOLVED=1, HR_MODELED=2, public parameters of the module), mu_g: real(WP) gas dynamic viscosity, diag: optional
amrdata with 10 comps [Σ, d_l, d_g, 1/ℓ, d_eff, U_s, a, nfit, fallback(0/1), h]. If fs components are private, make it
a type-bound procedure of amrmpcompstag instead, same signature; say which.
Finest level only (lvl=fs%amr%maxlvl, as film_coeffs, S:3463); then R_T%average_down() is left to the case (as now).
Ghost data (stencil ±4): local copies built like film_coeffs (S:3484–3507): VF copy with nover ≥ 5 set to 1.0 first
(uncovered/outside ghosts read as liquid → never samples), face-velocity copies U,V,W with nover ≥ 5 (nodal as fs%U/V/W;
ask amrex-ref-style knowledge in mfab_build / amrex_multifab_build with nodal if needed), copy valid data, fill_boundary
(periodic + intra-level). Physical boundaries of REFLECT type (symmetry/slip walls: the BC codes of fs%VF and fs%U/V/W,
reflect_even / reflect_odd): fill those ghost layers by mirroring in the local copies (odd → sign flip of the normal
component; mirror about the boundary face for face data). Other physical boundaries: VF ghosts stay 1 (no samples there).
Per cell of the finest level, valid region:
- Interfacial cell = has a PLIC plane (|PLIC(4)|<1e9) and SD>0. Else R_T=0 (diag zero).
- n = PLIC(1:3) normalized, oriented into the gas: n = sign(1,n·(CG−CL))·n (as S:3761). Plane n_raw·x = PLIC(4):
  x_I = x_c − (n_raw·x_c − PLIC(4))/|n_raw|² · n_raw, x_c the cell centre.
- Σ = SD, d_l = |n·(CL−x_I)|, d_g = |n·(CG−x_I)|, k_l = diffL, k_g = diffG, κ_c = curv (sum of principal curvatures,
  >0 for a drop; verified convention), dim = count([nx,ny,nz].gt.1), dx = fs%amr%dx(lvl) (cubic cells assumed; die if
  dx,dy(,dz) differ by >1e-12 relative).
- HR_RESOLVED: R_T = lr_rate(Σ,d_l,d_g,k_l,k_g,0).
- HR_MODELED: candidate faces = every x/y(/z) face with both adjacent cells inside the ±4 cell stencil and both pure gas
  (VF < fs%VFlo, the threshold film_coeffs' gas_clear uses); face centre position; face value from the local copy;
  u_i = cell-centred velocity of the interfacial cell (average of its two faces per direction). call lr_fit(...).
  ok → U_s, a from lr_fit; ν_g = mu_g/RHOG; Pr = mu_g·c_p,g/k_g with c_p,g evaluated as film_coeffs does (S:3779–3781);
  L = lr_L(κ_c,dx,dim); inv_ell = lr_inv_ell(a,U_s,ν_g,Pr,L,dim); R_T = lr_rate(Σ,d_l,d_g,k_l,k_g,inv_ell).
  not ok → resolved R_T, fallback=1.
- No guards/clamps added on the rate.

## 3. Case G (gas_over_liq_drop)
- New key `Heat rate` : `fixed` (default; exactly the current behaviour: R_T/tau_T from 'Thermal relaxation rate',
  'Thermal relaxation time', 'Film model') | `resolved` | `modeled`. resolved/modeled: die if 'Film model' is not off;
  before EVERY call of fs%apply_relax_splitremix (G:~1003, 1068, 1070) call get_heat_rate on R_T and set tau_T to 0 so
  the class uses R_T as given (check the class: tau_T ≤ 0 → R_T untouched). mu_g = the case's gas viscosity (mu_g /
  the value given to film_mu_g, G:686). Diag amrdata `HR` (10 comps, ng 0, registered) passed as diag and written to the
  amrviz output in the same way as FD; only built when resolved/modeled.
- Make sure the SD field exists (calculate_curv true) in resolved/modeled.
- Add `Heat rate : fixed` to examples/gas_over_liq_drop/input (only that line; report it).

## 4. Build and check
Build the case (make -j8, output to a scratch log, tail only); fix compile errors. Do not run the case (the runner does
the smoke run). Check for stray .mod files outside the build dirs. Report: files changed/added with line counts, the
diff summary, how ghost/reflect filling was done, anything in this spec that did not fit the code (one line each).
