# drop_vap: drop-evaporation validation of `amrmpcomp`, handoff

Updated 2026-12-23 (note in I.0); the rest is from 2026-12-11, end of session 6. The case lives in **one example, `examples/drop_vap`** (session 6 merged
`droplet_vapor_stag` and `drp_b16_l1` into it; older sections below use the old folder names). **Part I** is the current
task: drop in air after Pathak & Raessi (PR) Sec. 4.1, now as a fictitious fast fluid (I.11). **Part II** is the earlier,
parked work on PR Sec. 4.3 (drop in its own vapor). Start with I.0.


> **History:** every earlier section (numbering unchanged) is in `validation_handoff_history.md`, a verbatim copy of this file as of 2026-12-12. Read it by section (grep the heading) only when a block below cites it.

# Part I: water drop in air (PR Sec. 4.1 / Tanguy 2007 Sec. 4.1)

## I.0 Start here (fresh session)

**2026-12-23: this case now runs the coupled non-local heat and mass step (`Relaxation type : coupled`, `input` = 16 + 2).
Current state and next steps: ~/Desktop/relaxation_framework/PAPER_HANDOFF.md, START HERE. The text below is the earlier pTg work.**
Changed since then: monitors are `<case>_<type>` (was `<type>_<case>`), written every step (`Monitor period` removed), with `_convergence` and
`_massstep` added; `Edge viscosity` is read (harmonic; all earlier runs used the arithmetic mean). Moved to `cellar/` (ignored by git), so read their
paths below with `cellar/` in front: `plot_drop.py`, `plot_fields.py`, `plot_mesh_PR.py`, `plot_mesh_study.py`, `plot_validation.py`, `radial_model.py`,
`drp_573.ref`, `PR_rho10.ref`, `drp_dip.ref`, `eos_check/`, `run_drp_b24_l2.log`, the `drp_b24_l2` and `drp_b32_l3` outputs. `plot_fields.py` and
`plot_validation.py` need `input` and its reference table in their own folder. Current figure script: `plot_d2.py`.

**State at the end of session 6:** the fictitious fast drop (I.11.3) runs from the reference solution at t0 = 2 µs
(I.11.6). The full 24 + 2 run (old impulsive start) matches the model (I.11.5). The user is running **32 + 3** with the
current `input` (estimated ≈ 20 h on 16 Mac Studio ranks, I.11.7). Next: I.11.8.

1. Read the repo `CLAUDE.md` (auto-loaded), then I.11 (session 6). I.2–I.10 are background (the PR 573 K design and the
   16 + 1 run); Part II is background only.
2. Run `git status`:
   - session 6 moves are staged (`git mv` of `droplet_vapor_stag` to `drop_vap`, `drp_b16_l1` content moved in, old
     inputs removed); `input`, `plot_fields.py`, `plot_validation.py` are untracked; `src/simulation.f90`,
     `radial_model.py`, `water_model.py` are modified on top of the staged moves;
   - no commits unless the user asks.
3. Activate Python first: `source ~/venv/combustion/bin/activate`.
4. The Mac Studio outputs come back by copy (the user copies them into a separate folder; `ssh macstudio` needs a
   password). Ask the user where they are before post-processing.
5. The only input is `input` (32 + 3 fast case). Other variants come from copies of it with changed keys (I.11.2).


## I.11 Session 6 (2026-12-11): one example `drop_vap`, fictitious fast drop, reference start

### I.11.2 Merged example `examples/drop_vap`
- `src/simulation.f90` serves Part I and Part II. Keys (besides the EOS/transport keys of I.10.3):
  `Dimension` 2|3 (2D = quarter plane, nz = 1, z periodic; 3D = octant), `Base nx`, `Max level`, `Regrid nsteps`,
  `Drop radius`, `Outer radius / R0` (cube side r_e/√3 in 3D, r_e/√2 in 2D), `Drop temperature`, `Gas temperature`,
  `Temperature shift`, `Gas vapor fraction` (Y_e; 0 air, 1 own vapor), `Pressure` (default p_sat(T_d0 + S)),
  `Density ratio`, `Probe radius 1/2`, `Reference table`, `Initial gas state` uniform|quasi-steady|reference,
  `Start time` (reference only), `Outer boundary` reference|quasi-steady (quasi-steady: 2D own vapor only), `Run label`.
- Case name `drp_b<nx>_l<maxlvl>[_label]`. Regression (scratch, may be gone): PR 573 (uniform) and N10 (2D quasi-steady)
  reproduce the old executables bit for bit; PR_rho10 runs with `PR_rho10.ref` converted to the format below.
- Table format (all `.ref`): header line, line `nt nr R0 re X Te Td0 S`, radii line, rows `t R T_I+S Y_I T(r)+S Y(r)`.
  `water_model.py` (Part I) and `radial_model.py --Td0 --Te` (Part II) both write it.
- Monitors: `simulation_`, `drop_` (d2 mass, d2 volume, d2 ref, T_I and ref, Y_I and ref, T centre and ref, mdot and
  ref, probe T/Y and ref, mixed cells, Spread/dx), `cfl_`, `conservation_`, `grid_`, `timing_`. T_I and Y_I average
  only cells with sliver ≤ VF ≤ 1 − sliver (removes the ~+10 K sliver bias).
- amrviz adds `T` (VF·T_L + (1 − VF)·T_G, shifted like TL/TG), `Umag`, `Mach` (Umag/C) through `write_viz`.
- Old inputs were removed at the user's request (only `input` remains). Key settings to rebuild them from the current
  `input` (EOS values are in git HEAD `examples/droplet_vapor_stag/input*` and `examples/drp_b16_l1/input`):
  - PR 573: 3D, 16 + 1, R0 150e-6, r_e/R0 4, T_d0 353, Te 573, X 25, probes 225e-6/300e-6, `drp_573.ref`,
    uniform start, Max dt 3.55e-7, CFL 0.6;
  - PR_rho10: 2D, 32 + 3, R0 2e-4, r_e/R0 4, T_d0 500, Te 505, Y_e 1, X 10, uniform start, reference boundary
    `PR_rho10.ref`, p_cav 0, Max dt 3e-10, label PR_rho10;
  - N10: 2D, 32 + 1, R0 5e-4, r_e/R0 5.656854249492380, T_d0 500, Te 520, Y_e 1, quasi-steady start and boundary,
    p_cav 0, Max dt 1e-6.

### I.11.3 Fictitious fast drop (design, verified with `fluid_fit`)
- Same PR transient model (`water_model.py`), new constants so the drop dies in ~0.2 ms with dt ≈ 2.4e-8 s at
  R0/dx_f = 55 (24 + 2): X = 1.5, h_lg = 80 kJ/kg, Le = 1 (D = α_g = 3.752e-5 m²/s), c_pl = c_pg = 1000 J/(kg K),
  k_l = 0.5·X·k_g (α_l = α_g/2), T_e = 573 K, T_d0 = 367.1698 K = wet-bulb plateau with the solver's saturation curve,
  Y_Γ = 0.720, B ≈ 2.55, r_e/R0 = 3, Y_e = 0.
- Sound speeds set so CFLa ≈ 0.45 at the CFLv = 0.65 dt of 24 + 2: c_g = 36.0, c_l = 1.4·c_g = 50.4 m/s
  (c_l/c_g > 1 keeps R_l/R_v > 1, needed by `get_psat`); energy scale s = 0.9391, p_amb = 1589.16 Pa.
  Mv, Ma are fixed in `relax_igmix_sg_class`, so R_v/R_a = Ma/Mv is enforced.
- `fluid_fit/fluid_fit.f90` keys: Te Td0 R0 hlg D kl cpl reR0 Tflo Tfhi YGp CFLa TGp X S cg clr nx0 maxlvl CFL tend
  (CFLa > 0 sets c_g from the CFLv dt). The exact command is in the `input` comment. Checks: ρ_l = X·ρ_g, c_l, c_air,
  c_p, h_lg = 8e4 at both ends, saturation within 1.5 % of IF97 over 352–372 K, Y_Γ 0.7148 vs model 0.7201.
- Reference table `drp_fast.ref` (84 MB, nr = 901, 0.5 µm spacing; ends at (d/d0)² = 0.005, t = 212.1 µs):
  `python3 water_model.py input --table drp_fast.ref --hlg 8e4 --D 3.752039e-5 --k_l 0.0345 --cp_l 1000 --tend 3e-4
  --d2stop 0.005 --nout 3001 --nr 901`. Model converged to 0.06 % in (d/d0)² with 3× the points.
- Known model departure: the model keeps ρ_g constant; the vapor-rich gas near the drop is ~30 % lighter in the CFD.

### I.11.4 Why CFLc stays small and why T_Γ is flat (derived)
- u_Γ ≈ α_g ln(1+B)/R, so CFLc/CFLv = (α_g/4ν_max)·ln(1+B)·dx/R ≪ 1 (cell Péclet ≪ 1). CFLc cannot be raised without
  coarsening; cost ∝ (R0/dx)⁴.
- The T_Γ dip needs a large liquid heat capacity/effusivity relative to the gas, X·(c_l/c_g)·√(α_l/α_g). The fast case has
  (ρc)_l/(ρc)_g = 1.5 and starts at the plateau, so T_Γ is flat (reaches the plateau in < 1 µs). A dip case (`drp_dip.ref`,
  full life 5.1 ms, ~179k steps, ~2 days) was designed but not run. c_pl ≠ c_pv would make h_lg vary with T, which the
  model does not have.

### I.11.5 Full 24 + 2 run `drp_b24_l2` (impulsive uniform start, before I.11.6)
- 10,480 steps, 1 h 27 min on 8 laptop ranks. Aborted when the drop vanished: `[amrmpcomp get_dQdt] the finest
  level must exist` (no interface cells left); results unaffected.
- d² runs ≈ 0.06 below the model, offset set by the impulsive start and then roughly constant; the drop is gone at
  ≈ 248 µs vs ≈ 215 µs in the model. T_Γ 367.3 ± 0.7 K vs 367.17 K; T(r), Y(r) profiles match.
  Remaining drift: hypothesis = the model's constant ρ_g.
- Outputs: `monitor/*_drp_b24_l2`, `amrviz/drp_b24_l2`, `restart/drp_b24_l2` (20–240 µs), `drp_b24_l2_{validation,
  talk,Tfield,Tr}.{pdf,png}`, `run_drp_b24_l2.log`.

### I.11.6 Start from the reference solution (`Initial gas state : reference`)
- Clock starts at `Start time` t0; R = R(t0) from the table; each cell's liquid and gas take T, Y of the table at that
  phase's barycentre radius (liquid ρ, e at p_amb, T_L; gas at p_amb, T_G, Y); gas velocity
  u = (1 − X)·Ṙ(t0)·(R/r)^(ndim−1) outside the drop. Needs `Outer boundary : reference`.
- d² stays normalised by the R0 drop (mL0, VL0 scaled by (R0/R(t0))^ndim); the mdot monitor starts from the actual mass.
- t0 = 2 µs: (d/d0)² = 0.903, 10–90 % gas layer 24 µm = 24 cells at 32 + 3, 9 at 24 + 2, 6 at 16 + 2.
- Reason: the impulsive start crashed 32 + 3 at step 4 (PL 3848 Pa, "Nonfinite state or negative phasic mass").
  With the reference start: 31 steps, PL 1569–1712 Pa, Umax 1.7 m/s, d² 0.90063 vs 0.90009, T_Γ 367.7 vs 367.3 K.
- Fixed after the first launch: a fresh start always writes plotfile 000001 at t0 (`viz_evt%occurs().or..not.restarted`);
  the event alone fires only at multiples of `Output period`.

### I.11.7 Current run 32 + 3 (`input`)
- 3D, 32 + 3 (R0/dx_f = 148), reference start t0 = 2e-6, `Max dt 3.3e-9` (CFLv 0.65 rescaled from 24 + 2 by
  (96/256)²), CFLa ≈ 0.17 (same fluid as 24 + 2 for the mesh study), Max time 3e-4, output 1e-5, checkpoint 2e-5.
- Initial cost 4.6 s/step on 8 ranks, 1.11 M cells, ~570 MB per rank; ~67k steps to the end of life; estimate ≈ 34 h
  on 8 laptop ranks, ≈ 20 h (17–25) on 16 Mac Studio ranks. Plotfiles ~110 MB each (~2.5 GB), checkpoints ~1.5 GB total.
- The local `monitor/*_drp_b32_l3` and `amrviz/drp_b32_l3` hold only a start (step 0); the user runs the full case.

### I.11.8 Next steps
1. Post-process 32 + 3 (copied outputs): every CFL, PL range, conservation; `python plot_validation.py drp_b32_l3
   2.5e-5 7.5e-5 1.5e-4 2.25e-4` and `plot_fields.py` (args: case, times in s; profiles are shell averages over radial
   bins of the finest dx, Y weighted by gas volume).
2. Mesh study with the reference start: rerun 24 + 2 (≈ 1.3 h laptop, `Max dt 2.4147e-8`) and 16 + 2 if a third grid
   is wanted; change only Base nx, Max level, Max dt. The existing `drp_b24_l2` used the impulsive start.
3. Done: clean stop when the drop vanishes; `drp_573.ref`, `PR_rho10.ref`, `drp_dip.ref`, `eos_check/` moved to `cellar/`; `plot_drop.py`, `plot_mesh_PR.py`, `plot_mesh_study.py` read old monitor columns.
4. Finite-rate d² check (moved 2026-12-17 from ~/Desktop/finite_rate_framework/HANDOFF_history.md): candidate paper
   Redding & Khare 2022 (Zotero P96D7JJY, n-dodecane drop; check its exact conditions in the paper). Hypothesis to test:
   with T finite the evaporated mass leaves at the liquid state (coupled scheme θ = 1, μ̂_I = μ̂_l), so the gas pays the
   latent heat. Theory: ~/Desktop/relaxation_framework.

### I.11.9 Files (session 6)

| file | role |
|---|---|
| `src/simulation.f90` | merged case (I.11.2, I.11.6) |
| `input` | the only input: 32 + 3 fast case |
| `water_model.py` | PR transient model; `scaled_case` reads `Outer radius / R0`; CLI `--hlg --D --k_l --cp_l --nr --tend --d2stop --nout` |
| `radial_model.py` | Part II model, unified table writer (`--Td0 --Te`) |
| `fluid_fit/` | fluid design driver (`make MODDIR=<absolute scratch path>`) |
| `drp_fast.ref` | reference table of the fast case |
| `plot_validation.py`, `plot_fields.py` | validation and field figures (untracked) |
| `drp_573.ref`, `PR_rho10.ref`, `drp_dip.ref`, `eos_check/` | unused now (PR 573, Part II, dip design) |

