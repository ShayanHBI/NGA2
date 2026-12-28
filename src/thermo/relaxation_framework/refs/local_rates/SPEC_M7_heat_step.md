# Spec M7: heat step in which receivers see their face heat inside their own solve (lead, 2026-12-20)
STATUS 2026-12-20 evening: NOT pursued. N0 done: the error grows as dt shrinks (5e-8 -2.575 %, 2.5e-8 -2.811 %, 1.25e-8
-2.924 %), so the M5 lag below is not the dominant term; see examples/gas_over_liq_drop/validation_handoff.md START HERE.

## 0. Why (established numbers, cpd 10 Re 0, Nu referenced to Ts, mean error over t* 0.1-2, linear in t*)
| scheme | mean | t* 0.1-0.2 | 0.2-0.5 | 0.5-1 | 1-2 |
|---|---|---|---|---|---|
| M5 (repo) | -2.56 % | -1.82 | -2.42 | -2.85 | -2.54 |
| coupled implicit II faces (Jacobi, 2026-12-19 scratch run, now deleted) | -1.89 % | -0.91 | -1.64 | -2.20 | -1.91 |
| advisor (digitized Fig. 2a) | -2.06 % | -1.61 | -1.81 | -2.14 | -2.14 |
- With the II faces coupled, the rest of NGA2 reaches his accuracy, so the 0.67 pt sits in M5's treatment of faces between
  two interfacial cells (II faces). His heat step is local (no global solve); the target is a local scheme as good as his.
- Offline count on 4 frames (t* 0.075, 0.45, 0.97, 1.95): the M5 caps bind on 0 faces (liquid/gas, II/IP). The gap is not
  the cap value.
- His note gives no II-face rule ("q_k ... implicit in δ_k"; "the conductance of a face is capped so that this needs no
  global solve"). M7 below is our choice, stated as such.

## 1. Notation (per phase k, per unit cell volume, integrated over the step Δt)
- C_k(c): phase heat capacity of cell c (α ρ c_v). T_k^0: temperature at the start of the heat step.
- H_f = Δt k_f w_f/(d_f Δx): uncapped face conductance (repo face_H). H_I(c) = R_T(c) Δt: exchange conductance.
- II face f: owner o(f) = cell with the smaller C_k (tie: lower index), receiver r(f) = the other. IP face: owner = the
  interfacial cell, its conductance capped at C_k(pure)/(2 dim) (unchanged).
- G_f = min(H_f, β̲_k(r) C_k(r)/(2 dim)) on II faces, β̲ as in the repo block `weights` (unchanged). g_f = G_f/C_k(r).
- Closed-form cell solve Σ_c(b): a_k = C_k + Σ_{owned and IP faces} G, b_k = C_k T_k^0 + Σ G T_k^0(neighbour) + s_k
  (s = extra known source, 0 in M5), Q = lr_exchange(a_l,a_g,b_l/a_l,b_g/a_g,H_I), T_l = (b_l - Q)/a_l,
  T_g = (b_g + Q)/a_g. This is the repo pass_interfacial solve with s = 0.

## 2. Derivation: what M5 does at a steady state (derived; verified, toy_m5_series.py)
M5: step A T^A = Σ_c(0) for every interfacial cell; step B T_r^+ = T_r^A + Σ_{f: r(f)=r} g_f (T_o^A - T_r^0).
Take a time-invariant state (T^+ = T^0 = T every step). For a receiver r with outflow F = Σ_f G_f (T_r - T_o) through its
receiver faces, step B gives T_r^A = T_r + F/C_k(r). Every implicit term of the receiver's own solve (its IP faces to
pure cells, its owned faces, its exchange) is therefore evaluated at T_r^A, which is hotter than its end temperature by
F/C_k(r), while its owners draw on T_r. Eliminating T_r: F_f = G_f (T_r^A - ΣF/C_k(r) - T_o), i.e.
**M5 at a steady state = the exact network with a series resistance 1/C_k(r) between each receiver and all its receiver
faces.** For one face: G_eff = G/(1 + G/C_k(r)) = G/(1 + g).
- Relative error of the flux through the face ≈ g = G/C_k(r) ∝ Δt (the exact network's conductances are all ∝ Δt, and
  1/C does not scale with Δt): first order in Δt, independent of the caps. g ≤ β̲/(2 dim) ≤ 1/6.
- Toy check (pure reservoir - IP - receiver - II - owner, both exchanging with a fixed liquid): M5 steady flux = the
  series-resistance prediction to 7 digits; the coupled implicit step = exact.
- Consequence for one step from a given state: the receiver exchanges at T^A (too hot), so one M5 step moves more
  exchange than the coupled step (offline: +2 % on the cpd 10 frames), but over many steps the receiver draws less from
  the pure gas, and the steady Nu is lower. [The 0.67 pt being this effect is a hypothesis until test N0.]

## 3. Method M7 (derived; one phase index k, k' the other)
Pass A (= M5 step A): T^A = Σ_c(0) for every interfacial cell. Fill ghosts of T^A.
Pass B: every interfacial cell solves again from its start state with its receiver heat as a known source:
  s_k(c) = Σ_{f: r(f)=c} G_f (T_k^A(o(f)) - T_k^0(c)),  T^B = Σ_c(s).  Fill ghosts of T^B.
  The owned and IP face fluxes and the exchange of c are those of this solve (owner side: G_f (T_k^0(r) - T_k^B(c))).
Pass C: receivers add the change of their owners between the passes: T_k^+(c) = T_k^B(c) + Σ_{f: r(f)=c} g_f (T_k^B(o) - T_k^A(o)).
Pure cells (repo pass_pure): use T^B of the interfacial neighbour (pass C does not touch IP faces).
Properties:
- Energy (derived): each II face gives the owner G(T_r^0 - T_o^B) (pass B) and the receiver G(T_o^A - T_r^0) + G(T_o^B - T_o^A)
  = G(T_o^B - T_r^0) (passes B + C): equal and opposite. IP faces: both sides use T^B. Exchange: inside each cell solve.
- Steady state (derived; verified in the toy for 2- and 3-cell chains): a receiver's implicit terms see T^B, which
  contains its receiver heat, so the 1/C_k(r) series resistance of M5 is gone. Residual: the pass C term, which is the
  owner's response to its own receiver heat (zero when the owner receives nothing).
- Bounds: pass A and pass B stay in the range of the 2-ring start temperatures (derived: s folds into the start value,
  T~ = (1 - Σg) T^0 + Σ g T_o^A, a convex combination because Σg ≤ β̲ ≤ 1, and Σ_c is convex in its start values).
  Pass C is NOT proven bounded: T^+ puts weight (β - 1)Σg ≤ 0 on T_o^A. Open; test T4 below. No guard is to be added.
- Local: three passes, each needs only face neighbours of the previous pass (fill_boundary of T^A, T^B; Wk as now).
  No iteration, no global solve. Cost ≈ 2x the repo pass_interfacial.
- Unchanged: the β̲ weights, the caps, ownership, IP faces, pass_pure (input T^B), stats, HQ.

## 4. Tests
### N0 (runner; no code change; do this FIRST): is the 0.67 pt first order in Δt?
- Scratch copy of examples/gas_over_liq_drop (exe + input_Re0_cpd10_res + restart/Re0_cpd10_res/1.00000E-04), never the
  case folder's monitor/amrviz/restart. In the copy only: Restart from 1.0e-4, Max dt 2.5e-8, Max time 2.0e-4
  (t* 0.75-1.50, 4000 steps, ~10 min with 8 ranks).
- Report: mean (Nu Ts / exact - 1) over t* 0.8-1.5 from the copy's nusselt monitor (column 'Nu Ts'), and the same from
  the repo monitor monitor/Re0_cpd10_res_nusselt (Max dt 5e-8; old monitor: re-reference Nu exch with
  overlay/Ts_Re0_cpd10_res.txt as in overlay/fig2a.py).
- Expected if the lag is the cause: the half-dt error moves about half-way from M5 to the coupled value (bins 0.5-1 and
  1-2: M5 -2.85/-2.54, coupled -2.20/-1.91). Unchanged → the hypothesis of section 2 is wrong; stop and report.

### D (driver-dev; standalone, copy ~/Desktop/local_rates/s3_drivers to a scratch S, BUILD=$S/build, never -J.)
- Add to $S/heat_net.f90, same arguments as net_heat_b4:
  net_heat_b5 = M5 exactly as the repo apply_heat_step (blocks weights, pass_interfacial, receive_II, pass_pure;
  src/amrmpsolvers/interface_heat_rate.f90 lines 295-453), net_heat_b6 = coupled reference (II faces implicit and
  uncapped on both sides, IP and pure as M5; point-Jacobi to 1e-13 relative, conservative final fluxes; reference only),
  net_heat_b7 = M7 of section 3. Optional `fault`: F9 pass C omitted (energy error expected), F10 pass B source with T_o^0.
- D1 toy chain (port ~/Desktop/local_rates/s3_drivers/toy_m5_series.py): steady flux of b5 = series prediction, b6 = b7
  = exact (≤ 1e-10 relative for 2 cells, report 3 cells).
- D2 T4 random networks (as for M4/M5, incl. diffusion numbers 5e4/1e5 and R_T Δt/C ≥ 1e8): violations of the 2-ring and
  3-ring range for b5 and b7, max energy error (≤ 1e-14 relative), F9/F10 caught. Report the largest violation of b7 and
  the R_T Δt/C, g of that cell.
- D3 T2 tilted slab: E [%] for b4, b5, b6, b7 at every N, D of the existing table. Acceptance: |E_b7 - E_b6| ≤ 0.1 |E_b5 - E_b6|.
- D4 T1/T3: b7 = b4 to round-off where there are no II faces; T5 budget ≤ 1e-10.
Return ≤ 40 lines: tables, VERDICT lines, build command. Numbers only.

### N1 (only if N0 confirms and D passes; repo code untouched): M7 in a mirror tree
- Mirror per memory reference_nga_home_env (rsync $NGA_HOME/{src,tools} + the case's GNUmakefile/src), edit only
  $M/src/amrmpsolvers/interface_heat_rate.f90: Tp with ncomp=4 (T^A, T^B), pass_interfacial run twice (second with s),
  receive_II replaced by pass C, pass_pure reads T^B. make NGA_HOME=$M.
- cpd 10 full run (input_Re0_cpd10_res unchanged, ~11 min, background with dt watchdog: ask the user first).
  Copy the monitors afterwards to examples/gas_over_liq_drop/monitor/m7/ (new names; scratchpads are wiped at restart).
- Report: table of section 0 for M7 (Nu Ts column), heatstep budget residual, TLmin/TGmin/TLmax/TGmax vs the M5 run.
- Acceptance: M7 mean within 0.2 pt of the coupled -1.89 % and of his -2.06 %, energy residual as M5, no new extremes.

## 5. Decisions for the user (lead does not decide)
- After N0: continue to D, or accept M5.
- After D2: if pass C violates the range, report the numbers; options are then discussed, no guard added.
- After N1: adopt M7 in the repo (then cpd 25, tex lr_coupling.tex eq. lr_Hf and the boundedness section, handoff).
