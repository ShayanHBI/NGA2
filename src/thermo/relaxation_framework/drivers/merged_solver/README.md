# Merged solver: the version to port (session 36, 2026-12-25). NOT in the repository; port only on the user's word
Gas supply step + curved layer profile (drivers/gas_supply/solver_copy) + hot-gas plane, per-cell gas viscosity, nucleation of the coupled step (drivers/impact_coupled).
- `merged_vs_repo.patch`: against the working tree of 2026-12-25 (git apply --check passes); not against HEAD, because gas_over_liq_drop/src/simulation.f90 has uncommitted changes of the user. files/ holds the same 8 files whole.
- All new behaviour is behind keys: `Interface plane` (default linear), `Layer shape`, `Profile conduction`, the supply keys, `Heat step` in the impact case. The acceptance runs passed (2026-12-26); defaults stay as the repository.
**Tests, from the same checkpoints as the unmerged builds: PASS.** Re 100 present step, Re 100 curved + profile conduction (60 steps), impact C and E (20 steps): evaporated mass and field monitors identical; identical in every value (memory columns aside) without -ffast-math.
**Merge points that needed a decision:** supply step reads T_I and the mass flux from get_plane when the plane is nonlinear (a plain merge took the linear ones); laminar fit uses the per-cell viscosity; get_heat_rate has both `mu_field` and `VFhi`.
**Hot-gas plane at Re 100 (gas 75 K hotter than the drop), against linear:** evaporated mass +2.4 % at step 1, +0.9 % at step 60 and falling, +1.4 % accumulated. Too short for the steady value.
**Before porting:** remove the debug print in check_state and decide on the `step_wall` column of the impact case.
**Not tested in the merged tree:** nonlinear without the supply step, supply step in the impact case (needs 3D), more than 60 steps, stefan and drop_vap (they only build), eos_relax drivers.

**Accepted settings (2026-12-26):** `Layer shape : flat`, `Profile conduction : true`, `Layer profile : leveque`, `Outer flow fit : laminar`, linear plane. Re 1000 and the still drop have now been run in this tree.

## Rebuild from nothing (scratch may be gone)
1. Copy `src`, `tools`, `examples/gas_over_liq_drop`, `examples/amrcomp_impact` of ~/Repositories/NGA2 into a new scratch folder <M>, without build folders, restart, amrviz and monitor; delete old .mod files in <M>/src.
2. Copy files/ over it (or apply merged_vs_repo.patch from <M>, if the repository is still at the state of 2026-12-26).
3. Delete build/{d,f,o} in the copied case folders (stale objects break the build). In <M>/examples/<case>: `make -j8 NGA_HOME=<M>` (NGA_HOME is exported in the shell and points to the repository, so it MUST be given).
4. Drop runs: inputs and 1.5e-4 checkpoints in drivers/gas_supply/solver_copy/runs/{Re100,full_lev_fixed}; the accepted inputs in runs/accept_*. Evaluate with solver_copy/evaluate_accept.py (Re 100 and Re 1000 only).

## Still drop: DONE, PASS (+0.63 %)
See the end of drivers/gas_supply/solver_copy/RESULTS.md; inputs and monitors in solver_copy/runs/still_flat (the input file must be named input_Re0_cpd10_mod_cfm).
