# Lost interface area in examples/drop_vap (found and traced 2026-12-23)

## TRACED 2026-12-23 (scratch runs only, no solver change)

All runs 16+2, start 2 us, Max dt 3.5e-8 unless noted. "Area" = PLIC area / sphere area of the liquid volume.

### Cause
Cells that the surface has just entered do not follow it. Planes of nearly full cells stay 0.06 to 0.17 dx outside the mean sphere,
so there are steps between neighbours, and the steps are not counted as area.
Net plane speed at steps 3-6 (1e-3 dx per step; drop -18.3): VF 0.98-0.999: -10.4; 0.999-0.9999: -5.5; 0.9999-0.999999: -0.7.
1. A new cell opens late (verified). A pure liquid cell has no plane and cannot evaporate. All 810 openings came from transport, none from
   the relaxation, with a median gas fraction 1.6e-8, when the sphere was already 0.18 dx (median) past the far corner.
2. After opening it lags (verified). Evaporated volume = start-of-step geometry * dt. In a new cell the plane area and the open gas parts of
   its faces are almost zero at the start of the step and grow a lot during it. Correcting the plane area alone does not help (0.918 at
   step 20), the plane speed of nearly full cells does not change: presumably the faces limit too (hypothesis).
3. The size of the heat and mass step itself matters, with the geometry held (verified as an effect, mechanism NOT traced).

### Area
| run | step 5 | 10 | 20 | 40 |
|---|---|---|---|---|
| baseline | 0.996 | 0.978 | 0.909 | 0.833 |
| no mass transfer | 0.999 | 1.000 | 1.001 | 1.002 |
| cells opened on time (trace gas 1e-6) | 0.996 | 0.978 | 0.920 | 0.859 |
| plane area averaged over the step | 1.000 | 0.985 | 0.918 | 0.841 |
| both of these | 1.000 | 0.984 | 0.926 | 0.866 |
| 8 heat+mass sub-steps, geometry held | 1.008 | 1.003 | 0.952 | - |
| 8 sub-steps, geometry follows | 1.016 | 1.016 | 0.981 | - |
| 8 sub-steps, geometry follows, on time | 1.016 | 1.018 | 1.001 | 0.973 |
Half dt (1.75e-8), same times as steps 10, 20, 30, 40: 0.996, 0.943, 0.894, 0.873.
24+2 (dt 1.55e-8): 0.970 at step 15, 0.899 at 30, 0.836 at 52 (retreat 0.56 dx): refinement does not remove it.
pTg: 0.849 at step 10; later the planes scatter by more than 1 dx, so its area means nothing.
Geometric model without solver (kin.py, sphere receding 0.018 dx per step), step 40: exact 0.992, late opening only 0.798, start-of-step area only 0.901, both 0.726.

Caveats: areas above 1 at steps 5-10 mean planes of nearly empty cells lag too (+0.06 dx), which hides part of the loss: the 1.001 is
partly a cancellation. The sub-step runs also evaporate less, so the surface has crossed slightly fewer cells at the same step.

### Evaporation rate / reference (mean of 5 steps)
| run | 2.35 us | 2.70 us | 3.40 us |
|---|---|---|---|
| baseline | 0.999 | 0.957 | 0.932 |
| cells opened on time | 1.004 | 0.966 | 0.942 |
| half dt | 0.972 | 0.950 | 0.932 |
| 8 sub-steps, geometry held | 0.946 | 0.884 | - |
| 8 sub-steps, geometry follows | 0.958 | 0.917 | - |
| 8 sub-steps, geometry follows, on time | 0.974 | 0.974 | 0.959 |
| 24+2 | 0.975 | 0.940 | - |
At 3.4 us the area goes from 0.833 to 0.973 but the rate only from 0.932 to 0.959: most of the low rate is NOT the lost area, see next.

### Low evaporation rate: traced 2026-12-23
1D radial model (area_trace/radial.py): same constants, saturation curve and start as the case, constant k and rho_g*D_v. With the constant
rho_g of the reference it reproduces drp_fast.ref (R/R0 offset constant at 0.0006, evaporated mass within 0.3 %). With rho_g = p/(R_mix T):
| | 2.35 us | 2.70 us | 3.40 us | 6.20 us |
|---|---|---|---|---|
| rate, 1D with EOS density / 1D with constant density | 0.983 | 0.973 | 0.960 | 0.947 |
| rate, 16+2 run / 1D with EOS density | 1.006 | 0.986 | 0.965 | 0.992 |
| mass evaporated since 2 us, 16+2 run / 1D with EOS density | 1.001 | 0.996 | 0.981 | 0.982 |
1. Main cause: the REFERENCE (verified). It holds rho_g = 1.226 (air at the mean temperature); the gas of the case is 0.935 at the drop and 1.127 far away.
   At 6.2 us this is about 5 of the 6 % deficit, at 3.4 us about 4 of 7 %. The ratio returns slowly towards 1 (0.961 at 20 us).
2. The rest is about 3.5 % at 3.4 us and 1 % at 6.2 us, although the area is still 0.82 there: the lost area costs little once the gas layer is
   thick. At 3.4 us the rate over the 1D EOS rate is 0.977 with cells opened on time, 0.996 with 8 sub-steps, geometry following, on time.
   Consistent with the lost area, not proven: sub-steps also change the rate by themselves (item 4).
3. Start velocity (verified, small effect on the rate). u_init = (1-X) dR/dt (R/r)^2 uses the constant density: 0.97 m/s at the surface instead of 1.88.
   This sends out a pressure front of about 30 Pa (2 %), near rho*c*du. Starting with the EOS velocity (`Diag test` 32) removes the front in the gas,
   but the rate does not improve (0.953 at 3.4 us). In the 1D model 30 Pa gives T_I +0.24 K and 1.7 % less mass at 2.35 us, 0.7 % at 3.4 us.
4. OPEN: less mass evaporates in the first 0.35 us with a smaller step: 0.959 of the 1D EOS mass with half dt, 0.947 with 8 sub-steps, 1.001 with
   Max dt 3.5e-8. So the good early agreement of the baseline is partly a time-step error. At 3.4 us: half dt 0.968, baseline 0.981.
   24+2: 0.995 at 2.36 us, 0.984 at 2.70 us.
More files in area_trace/: radial.py, cum.py (runs against the 1D model), pex.py (pressure excess), u0.py (writes u0.dat), fld.py, input_u0.

### Files (area_trace/)
simulation_trace.f90 (`Diag test` bits: 1 no mass, 2 open on time, 4 averaged plane area, 8 eight sub-steps, 16 geometry held), ana.py, ana2.py,
ana3.py (plane speed per stage), ana4.py, md.py, kin.py, input_subont40. The run folders were temporary.

---
Below: the state before the trace.

## Finding (16+2, coupled step, start from the reference at 2 us)
Area of the PLIC planes / 4 pi R^2, R from the liquid volume:
step 0: 0.9995, 5: 0.996, 10: 0.978, 15: 0.945, 20: 0.909, 25: 0.877, 30: 0.852, 35: 0.839, 40: 0.833; then 0.81 to 0.83 up to step 120 (6.2 us).
A closed surface cannot have less area than the sphere of its volume, so the planes of neighbouring cells do not join.

## Why it matters
The coupled step uses this area: Sigma = fs%SD (polygon area, src/amrmpsolvers/amrvof_class.f90 near line 1091) multiplies the conductances of the plane
(get_heat_rate and mass_cell_step in src/amrmpsolvers/interface_heat_rate.f90). At 6.2 us the evaporation rate is 6 % below the reference
(1.4 % at 2.4 us). Hypothesis: part of it comes from the lost area. Not shown. The reference also keeps rho_g constant.

## Established
- Every interfacial cell has a positive area; none skipped (no zero mass, no zero conductance, ierr 0). Pure liquid - pure gas faces: 0, once 3.
- Not the plane directions: mean cosine between the normal and the radial direction 1.0000 at step 0, 0.9982 at step 40 (about 3 deg);
  fraction of grid-aligned normals 1.6 % (1.0 % for the radial directions). The idea of grid-aligned planes is ruled out.
- Interfacial cells: 2902 at step 0, 2441 at step 40, 0 failed, 0 unrelaxed.
- Plane values at 6.2 us (area means): T_I 367.594 (reference 367.294, cell mean 367.627), Y_I 0.7173 (0.7195, 0.6968).
  Sum of area*mdot at the plane, end of step = 0.93 of the actual liquid loss: not explained.

## Hypotheses to test (done: 1 holds, 2 does not, see TRACED)
1. Steps between the planes of neighbouring cells, the same effect as the columns that separate at a cell crossing in stefan
   (VF spread in y after a crossing): cells near VF 0 or 1 have small polygons, and a cell that has just opened evaporates too slowly.
2. The transport: the same loss without phase change?

## Suggested tests (done) (short scratch runs)
- Spread of the plane radius over the interfacial cells, histogram of VF, and area against VF, at steps 0 to 40.
- 16+2 against 24+2 at the same time (not checked: only 16+2 was run). Max dt 3.5e-8 and 1.55e-8.
- `Relaxation type : pTg` with a `Run label` (its area was never measured), and a run without mass transfer.
- Only then: how much the evaporation rate changes with the area.

## Files here
- simulation_area_diag.f90: copy of the case with extra prints, for scratch use only, NOT the repo version. `CNT` lines: step, area ratio, interfacial cells, cells without mass,
  cells without conductance, liquid-gas faces, cells with ierr, their area, cells with T_I<=0, dx. `NRM` lines: step, mean max component of the normal, of the radial direction,
  normal.radial, fraction of normals and of radial directions within 5 deg of an axis.
- area_40steps_16p2.txt (those lines), input_area_40steps (input of that run), drop_120steps_16p2.txt (drop monitor, extra columns 26 to 29: T_I and Y_I without slivers, mdot at the plane, area).

## Running in scratch
- Copy src/, GNUmakefile, input and build/ (cp -Rp) of examples/drop_vap to scratch, link drp_fast.ref, `make -j8 NGA_HOME=/Users/shayanhbi/Repositories/NGA2`.
- `touch src/simulation.f90` after every edit: an edit in the same second as the last build is not recompiled. Check that new columns are really there.
- `mpiexec -n 8 ./nga2.dp.gnu.opt.mpi.exe -i input_c`: 40 steps in about 20 s, 120 steps in about 60 s. Runs are repeatable to all printed digits.
