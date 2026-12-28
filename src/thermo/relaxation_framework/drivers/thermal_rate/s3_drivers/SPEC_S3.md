# S3.1 spec — standalone drivers for the heat step (lead, 2026-12-17)

Theory: ~/Repositories/NGA2/src/thermo/relaxation_framework/refs/local_rates/sections/lr_coupling.tex (sec. lr_sec_heat: eqs. lr_Hf, lr_Econd, lr_heat, lr_heat_sol,
lr_convex) and sections/lr_decisions.tex (items lr_dec_explicit, _cap, _w, _d, _k, _faces, _closed, _energy, _cv).
Fortran in NGA2 style (real(WP), 1.0_WP, 3-space indent, .eq./.ne., no spaces around operators, comments 1–2 lines).
Build objects and .mod files ONLY in an absolute scratch dir (`-J <abs scratch>`), never in this folder or the repo.
Sources, Makefile (`make results`), results_s3.txt and notes_s3.txt stay in ~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/thermal_rate/s3_drivers/.
Do NOT edit anything under ~/Repositories/NGA2 (read-only use of its sources).

The note (heat_flux_note.pdf) gives no domain, boundary conditions or Δt for its tests: the definitions below are ours.
His numbers are quoted for an indicative comparison only. Do not tune anything to match them.

## 0. Module under test: `heat_step_tools.f90` (will be appended to src/amrmpsolvers/heat_rate_tools.f90 later)
`module heat_step_tools`, `use precision, only: WP`, pure procedures only, no I/O.
1. `pure real(WP) function lr_kface(k1,k2)`: harmonic mean 2 k1 k2/(k1+k2); 0 if k1≤0 or k2≤0.
2. `pure real(WP) function lr_Hface(dt,kf,w,d,dx,C1,C2,dim)`: eq. lr_Hf,
   min(dt·kf·w/(d·dx), min(C1,C2)/(2·dim)); returns 0 if w≤0 or min(C1,C2)≤0 (d>0 assumed).
   Units: C per unit cell volume [J m⁻³ K⁻¹]; result = conductance over the step per unit cell volume.
3. `pure real(WP) function lr_exchange(Cl,Cg,Tl,Tg,HI)`: heat given by the liquid per unit cell volume,
   Q = (Tl−Tg)/(1/HI+1/Cl+1/Cg), with Tl,Tg the temperatures AFTER conduction (T̃ of the tex) and HI = R_T·Δt.
   Returns 0 if HI≤0, Cl≤0 or Cg≤0. This form is algebraically eq. lr_heat_sol (gap+ = gap/(1+HI(1/Cl+1/Cg)),
   C-weighted mean kept) and stays finite for HI = huge. Caller applies ΔE_l −= Q, ΔE_g += Q (decision lr_dec_energy).

## 1. Common grid model for the thermal drivers (T1–T5)
Nondimensional: Δx = 1, gas ρc_g = 1, k_g = 1 (α_g = 1). Liquid ρc_l = 4855, k_l = 23.08 (water/air: ρc_v ratio
4.18e6/861, k ratio 0.6/0.026). Phase heat capacity per unit cell volume C_k,i = (phase-k volume fraction)·ρc_k.
Phase volumes fixed (no mechanics). Interfacial cell = 1e-12 < VF < 1−1e-12 (NGA2 VFlo/VFhi). Adiabatic outer ends.
Initial T_l = 1, T_g = 0 in every cell (both phases of the interfacial cells too).
Time: N = cells per gas diffusion length, t_end = N², Δt = D (D = gas diffusion number α_gΔt/Δx²), N²/D steps.
Exact heat per unit interface area into the gas (two semi-infinite media): Q_ex = 2 e_l e_g/(e_l+e_g)·sqrt(t/π),
e_k = sqrt(k_k ρc_k). Numerical Q_num = gas energy gain per unit interface area. Error E = Q_num/Q_ex − 1 (in %).
Domain: liquid side ≥ 12 cells; gas side ≥ 8N+12 cells (measured along the normal in T2; check the far ends stay at
their initial T to 1e-6 and report it).

PLIC geometry is exact (the interface is a straight line/plane): per cell, liquid fraction, phase barycentres,
interface length Σ (per unit cell volume), distances d_l, d_g from the phase barycentres to the line, and per face
the wetted fraction of each phase. Pure cell: barycentre = cell centre; w_k = 1 if phase k fills the cell, else 0.
Resolved rate R_T = Σ/(d_l/k_l + d_g/k_g) (eq. lr_resolved, no sub-grid model).

### Methods
- **M0 (the repo method, tex sec. lr_sec_heat).** Each step: (a) transport conduction, explicit, on faces where
  NEITHER cell is interfacial and both cells are pure phase k: ΔE = Δt·k_k(T_j−T_i)/Δx² (uniform k); update T.
  (b) heat step with the temperatures after (a): on every face touching an interfacial cell, for each phase:
  w = min(w from cell i, w from cell j) (decision lr_dec_w), d = |component along e_f of the difference of the two
  phase-k barycentres| (lr_dec_d), kf = lr_kface, H = lr_Hface(...,dim); flux computed once, ±H(T_j−T_i) to the two
  cells (lr_Econd, start-of-(b) temperatures). Interfacial cells: T̃ = T + ΔE^cond/C, Q = lr_exchange(C_l,C_g,T̃_l,
  T̃_g,R_TΔt), T_l = T̃_l − Q/C_l, T_g = T̃_g + Q/C_g. Pure cells: T += ΔE^cond/C.
- **M1 (planted fault: no cap).** M0 with H = Δt·kf·w/(d·dx) uncapped (the note's "explicit conduction").
- **M2 (present NGA2 path, `Conduction into mixed cells : true`, pT).** Transport conduction explicit on every face
  where both cells hold phase k (VF ≥ 1e-12 liquid / ≤ 1−1e-12 gas): ΔE per unit cell volume = Δt·min(a_i,a_j)·
  0.5(k_i+k_j)(T_j−T_i)/Δx², a = phase fraction (amrmpcompstag cond_weight, conduct_dist off; ~l.1991). Then
  interfacial cells: instantaneous exchange at fixed volume, T_l = T_g = (C_lT_l+C_gT_g)/(C_l+C_g).
  (Departure from the repo: the repo's pT is at equal pressure with the real EOS; here the thermal analogue.)
- **M3 (present path, framework R_T).** M2 transport, then gap × exp(−Δt·R_T(1/C_l+1/C_g)), C-weighted mean kept,
  same R_T as M0, whole cell (split-remix reactor not modelled; its effect is in s1_checks/test_sr_rate).

## 2. Tests
**T1 aligned slab (1D).** Liquid x < x_I, gas x > x_I; interfacial cell gas fraction a ∈ {0.5, 0.1, 0.9}.
N ∈ {2,4,8}, D ∈ {1e-3, 1e-2, 0.1}. Methods M0–M3. Table of E [%]. (Note, M0-type: −1.6/−0.40/−0.06 % at N=2/4/8.)

**T2 tilted slab 1:2 (2D).** Liquid where x − y/2 < c (cell units), gas normal n = (2,−1)/√5. Rows j = 1,2 with
sheared periodicity state(i,j+2) = state(i−1,j) (the plane is invariant under the shift (1,2)); each y-face counted
once (faces 1|2 and 2|3 ≡ (i,2)|(i−1,1)). x ends adiabatic. Q_num = gas energy gain·Δx²/√5 (interface length √5 per
period). Offsets c = c0 + m/8, m = 0..7: report mean, min, max of E. N ∈ {1,2,4,8}, D ∈ {1e-3, 1e-2, 0.1}
(D ≤ 0.25 keeps (a) stable in 2D). M0–M3. (Note: −9.7/−4.2/−2.0 % at N=1/2/4.)
Exact cell geometry by clipping the unit square with the half-plane (polygon area, centroid, face intersections).

**T3 nearly empty phase (1D, aligned).** Gas fraction a ∈ {1e-3,1e-4,1e-5} in the interfacial cell (gas-minor) and,
report only, the mirrored case with liquid fraction ∈ {1e-3,1e-4,1e-5} in the interfacial cell (liquid-minor).
N ∈ {2,4,8}, D ∈ {1e-4, 1e-3, 1e-2}. M0–M3. Report E and, for every method, max over the run of
(T − 1) and of (0 − T) over all cells/phases (range violations). (Note, gas-minor: −1.6/−2.2/−32 %; explicit up to
760× the exact heat.)

**T4 random networks (bounds + energy).** Periodic random grids, 2D 64² and 3D 24³, 20 seeds each. Per cell: 30 %
pure liquid, 30 % pure gas, 40 % interfacial with VF = 10^U(−6,0) or 1 − 10^U(−6,0) (equal odds). ρc_k per cell
10^U(−1,1)·(1 for gas, 4855 for liquid); k_k per cell 10^U(−2,2); T_l, T_g ∈ U(0,1) independent. Per face and phase:
w ∈ U(0,1) (0 if either cell lacks phase k), d ∈ 10^U(−3,0); interfacial cells: Σ ∈ U(0,3), d_l, d_g ∈ 10^U(−6,0).
Δt chosen per seed so that max face diffusion number Δt·kf·w/(d·C_min) is 5e4 (half the seeds) or 1e5, and
max Δt/τ_T^V = R_TΔt(1/C_l+1/C_g) ≥ 1e8 (scale Σ up in a few cells if needed). One heat step (b) of M0 (no (a)).
Checks: (i) every new T_k,i within [min,max] of the start temperatures of both phases in cell i and its face
neighbours, tolerance 1e-14; (ii) |Σ C T after − before| / Σ|C T| ≤ 1e-14. Report counts and maxima.
Same with M1 (no cap): report the number of violations (must be > 0: the cap is what bounds).

**T5 heat budget.** In the M0 runs of T1 and T3: accumulate Q_ex_sum = Σ_steps Σ_cells Q (exchange) per unit area;
report |liquid energy loss − Q_ex_sum|/Q_ex_sum and |total energy change|/(initial liquid energy) (expect round-off).
(Note: "liquid energy gain equal to 3e-8".)

**T6 isolated cell + equal-pressure step, real EOS.** Link the repo thermo like examples/eos_relax (Makefile there;
src/libraries/{precision,material_class,thermorelax_class}.f90, src/thermo/*.f90, messager stub). EOS exactly as
examples/gas_over_liq_drop (simulation.f90 ~l.600 and its `input`): NASG water with brhomax=1e10, igmix vapor+air.
Relaxation class relax_igmix_nasg_max_ent_finite, initialize(liq,gas,indV=1,indA=2), R_M = huge, R_T = 0, R_C = 0,
tau_T and tauC negative (see examples/eos_relax/test_coupled.f90 ~l.120 for the setup), Pjump = 0.
Cell: VF = 0.5, p_l = p_g = 1e5 Pa, T_l = 300 K, T_g = 350 K, gas Y_v = 0.02. C_v,l = VF ρ_l c_v,l(ρ_l,T_l),
C_v,g = (1−VF) ρ_g c_v,g (get_cv_from_rho_T). For Δt/τ_T^V ∈ {1e-2, 1, 1e2, 1e4, 1e8}: HI = (Δt/τ)/(1/C_l+1/C_g),
Q = lr_exchange; Q(3) −= Q, Q(4) += Q; T_k from the EOS at fixed ρ_k. Report (a) |(T_l−T_g)/(gap₀) −
1/(1+Δt/τ)| (expect ≤1e-12), (b) after the class `apply` with I = {M}: (T_l−T_g)/gap₀ (reopened fraction; note: up to
4 %), |p_l−p_g|/p, total energy relative change, ierr.
**T7 random states.** 240 000 states: VF ∈ U(0.05,0.95) (whole-cell range; near-pure cells use split-remix in the
repo), p_l, p_g ∈ 10^U(log10 3e4, log10 3e6) independent, T_l ∈ U(280,400) K, T_g ∈ U(280,700) K, Y_v ∈ U(0,0.2),
Δt/τ_T^V ∈ 10^U(−3,8). Heat step as T6, then the class with I = {M}. Report: ierr counts by code; non-admissible
count (T_l, T_g > 0, ρ_l < get_rho_max, VF ∈ (0,1)); max relative energy change of each part (heat step, M step);
max |p_l−p_g|/max(p_l,p_g) after; count of final T_k outside [min,max] of the four start/after-heat temperatures.
(Note: all admissible, energy 4e-16.)

## 3. Module checks and planted faults
U1: lr_exchange vs a real(16) solve of eq. lr_heat, 1e5 random (C_l,C_g ∈ 10^U(−8,4), HI ∈ 10^U(−8,14), T ∈ U(0,1)):
max |residual of each line of eq. lr_heat| / (C_k·max|T|) (expect ~1e-16) and |Q_dp − Q_qp|/|Q_qp|; also
HI = huge(1.0_WP) gives the C-weighted mean. U2: lr_kface, lr_Hface against the formulas (and the zero cases).
Planted faults (one at a time, a copy of the module, like s2_drivers/mutate.py): F1 cap with max(C1,C2);
F2 cap without /dim (just /2); F3 Q with 1/Cl only; F4 face flux given with the same sign to both cells (in the
T4 loop); F5 exchange with start temperatures instead of T̃. For each: which of U1, T4, T5 catch it.

## 4. Return to the lead (≤40 lines)
Tables of E for T1/T2/T3 (M0–M3, every N, D, a), T3 range violations, T4/T5/T6/T7 numbers, U1/U2, fault matrix,
any deviation from this spec and why. Put full tables in results_s3.txt, short notes in notes_s3.txt.
