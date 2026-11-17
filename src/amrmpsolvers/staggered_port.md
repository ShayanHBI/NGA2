# Staggered solver port (`amrmpcompstag`) — handoff

Started 2026-11-12. Read this first in a new chat; it covers everything since the request to port Chase's staggered solver.
§10–§12 were added later on 2026-11-12 (pressure wiggles and IC ramp, pTg diagnosis, evaporation-front validation).
§13 (2026-11-13): validation scope and the ordered task list. **Resume from "RESUME HERE" at the end of §13.**
§14 (2026-11-14): dodecane shock tube pTg against Pelanti 2022 / Saurel 2008 / Sirianni & Re 2026 (EOS fix, noise, p_cav, mesh study).
§15 (2026-11-15/16): water cavitation tube `examples/cav_tube_stag`; pure-liquid noise = solver acoustics; 1 m tube to 3 ms with wall band + non-reflecting ends. **For cav_tube_stag, resume from "RESUME HERE (end of 2026-11-16 session)" in §15.**

## 1. Request and agreed decisions

Port the staggered, total-energy compressible two-phase solver from `~/Repositories/CHASENGA2`, branch `amrmpcomp_staggered`
(snapshot of commit `409ad4fc`, 2026-11-10; Chase keeps developing it, later changes must be merged by hand) into this repo.

Decisions agreed with the user:
1. **Two separate classes.** `amrmpcomp` (collocated, unchanged) and `amrmpcompstag` (new, `src/amrmpsolvers/amrmpcompstag_class.f90`).
   Both extend `amrmpflow`. Example cases pick one.
2. **Species.** All species of the collocated class (liquid `Yl`, gas `Yg`, first `ns-1` transported, carrier `1-sum`), so
   `amrcomp_impact` (water + vapor/air) can use it later.
3. **Relaxation driver.** Only `apply_relax_splitremix`, ported from the collocated class, following the thermo branch's gates
   and flow. Chase's `apply_relax` (positivity gate `gate_cell`/`floor_phase`, `rhoG_min` refusal, failure counters) is
   **not ported**; a comment at the top of `apply_relax_splitremix` says it may have to come back. Debug (`dbg_*`) lines of
   the collocated split-remix were left out.
4. **Sliver step** (Chase's, in `get_energy`) kept unchanged; the user wants to keep watching it (explained in §6).
5. **First case:** `examples/dodecane_shocktube_stag`, from the collocated `dodecane_shocktube`, with
   `relax_igmix_nasg_max_ent_finite` through split-remix. Interface location kept at `0.75025` (center of the cell
   [0.7500,0.7505] for nx=2000, so that cell starts at VF=0.5), as in the collocated input. The staggered code does not
   require the discontinuity on a cell face.

## 2. Shared base-class changes (additive; collocated behavior unchanged)

| File | Change |
|---|---|
| `src/amrmpsolvers/amrvof_class.f90` | `nover_old` (ghosts of VFold, CLold, CGold, PLICold; `<0` → `nover`, capped at `nover`), used in rebuilds and `store_old` copies; `reset_vf=.true.` flag, `reset_moments` overwrites VF only if set |
| `src/amrmpsolvers/amrmpflow_class.f90` | `nover_vel` (ghosts of U/V/W and old; `<0` → `nover`); `Qold` sized with `nover_old` |
| `src/amrbase/amrgrid_class.f90` | `mfab_rebuild(...,nodal)` optional nodal flags |
| `src/amrbase/amrsgs.f90` | `get_viscartif` detects staggered U/V/W (nodal flags) and uses face differences; identical to CHASENGA2's file |
| `src/amrmpsolvers/Make.package` | `amrmpcompstag_class.f90` registered |
| `src/amrbase/amrex_wrapper.cpp` | Chase's `wrap_thin_periodic` (CHASENGA2 `13c520e1`), called after the cell and face `FillPatchTwoLevels`/`InterpFromCoarseLevel`: fine ghosts more than one period out in a periodic direction thinner than the ghost width (quasi-2D z) were never filled; stag z-stencils read them (NaN in `amrcomp_impact_stag` with AMR). Added 2026-11-12 |

Not ported from CHASENGA2: `amrvof` surface variables (`add_surfvar`), `amrex_interface` imultifab fill / same-layout,
`amrgrid%fire_postregrid` (restart helper), `amrccl_class`.

## 3. `amrmpcompstag` design

Base: Chase's `amrmpcomp_class.f90` (renamed module/type/dispatchers to `amrmpcompstag`).

**Q layout** `nQ=4+(liq%ns-1)+(gas%ns-1)`:
`Q(1)=VF ρ_l`, `Q(2)=(1-VF) ρ_g`, `Q(3)`, `Q(4)` = phasic **total** energies, `Q(Yl_lo:Yl_hi)` with `Yl_lo=5`,
`Yl_hi=3+liq%ns`, `Q(Yg_lo:Yg_hi)` with `Yg_lo=4+liq%ns`, `Yg_hi=2+liq%ns+gas%ns`. Momentum lives on faces (`rhoU/V/W`).
Dodecane (pure liquid, vapor+air gas): nQ=5, vapor partial density is `Q(5)=Q(Yg_lo)`.

**Species additions**
- Fields `Yl,Ylold,Yg,Ygold` (amrdata, ng=nover, only if ns>1), `Ylmin/max,Ygmin/max`, `nSLF=17+nQ-4`.
- Helpers: `mass_y(ns,qs,m)`, `cached_y(ns,pY,i,j,k)`, `liq_y/gas_y(this,pQ,i,j,k)` (full composition, carrier last).
  Every EOS call that was `y=[1.0_WP]` now uses the cell (or face) composition.
- `get_primitive` caches Y from Q; `store_old` copies to `Y*old`; `prepare_midpoint` averages Y like RHO (midval).
- Band (semi-Lagrangian) fluxes: species are carried per phase volume like the collocated `tet2flux_plic`
  (`myVflux(phase)*Qold(species)/phase fraction`), stored in SLF components `isl+1:nSLF` (Q component q → SLF `13+q`).
- Bulk fluxes: contained `species_flux(ph,b,n,yp,ym)` — WENO mass fractions times the phase mass flux (same form as
  collocated); returns the face compositions used in the energy flux `rhoe(p,rho,y)`. Other phase's species get zero flux.
- `isentrope_factor(gas,p,rho,y)` (sliver) takes the composition; sliver uses the transported gas composition.
- `get_info`: `Qint` over all nQ, species extrema where the phase exists.

**`apply_relax_splitremix(dt,time,CRR,tauC)`** (stag version)
- Returns if no relax model or clvl<maxlvl; recomputes face velocities first (for the kinetic energy K of each cell, `cell_ke`).
- Per finest cell: pack into the **collocated layout** `qc` (size nQ+3): `qc(1:2)=Q(1:2)`, `qc(3:4)=Q(3:4)-m_k/Σm K`
  (internal energies), `qc(5:7)=0`, `qc(8:)=Q(5:nQ)`. Then exactly the collocated flow: regular branch (pure cells,
  `|VF-0.5|<VFrb`, non-positive mass) → `relax%apply`; else nucleation attempt, else split → VF=0.5 reactor →
  `relax_noguard` → rigid remix (`remix_rigidM` option kept); `fail` dies on reactor failure; CRR/tauC diagnostics.
- Pure-cell cleanup on `qc` (zero the absent phase), then unpack: `Q(1:2)`, species, and
  `Q(3:4)=qc(3:4)+m_k^new/Σm K` (kinetic energy re-split by the new masses, since relaxation transfers mass).
- PLIC re-fit as collocated, but the VF overwrite follows `reset_vf` (the stag case sets `.false.` like all of Chase's cases).
- End: `VF%average_down`, VOF fill, `restrict_Q` (Chase's kinetic-energy-aware restriction).

**Fix added after testing (keep it):** in `get_dQdt` `volume_moments`, cells **off the band** take `VF, CL, CG` from
`VFold, CLold, CGold` in every sub-iteration. Reason: each sub-iteration rebuilds `Q=Qold+dt dQdt`, but VF was only
recomputed in band cells, so a cell relaxed/nucleated outside the band kept the relaxed VF while its Q reverted (stale VF →
density/pressure inconsistency). p run is bit-identical with and without it.

## 4. Case `examples/dodecane_shocktube_stag`

- `src/simulation.f90` (new): collocated IC/EOS/restart/regrid/monitors; Chase's iterative-midpoint loop
  (`store_old` → viscosities → `it=1..Subiterations`: `prepare_midpoint`, `add_surface_tension_jump` if σ>0, `get_dQdt`,
  lincomb Q and rhoU/V/W, `get_energy`, `build_plic`, `apply_relax_splitremix` (after `Relaxation start time`),
  `get_primitive`, convergence monitor) → `check_state` → regrid/viz/checkpoint/monitors.
  Liquid `brhomax=1` (unclamped, required by max-ent pTg; inactive here, bρ≈0.38). Relaxation types p, pT, pTg.
  `fs%reset_vf=.false.`. Debug probe/trace of the collocated case not ported.
- `input`: collocated input + `Max viscous CFL : 0.5`, `Subiterations : 3`, `CTU alpha : 0.5`; relaxation type `p`;
  `Interface ramp width : 4` (§10). `input_test` = pTg copy with nucleation off (§11); never edit `input` for tests.
- Monitors: simulation (+Yvmin/max), cfl (+CFLp), conservation (masses, vapor mass, total energies, `Energy drift`,
  momentum, KE, `VF guard cells`, `Sliver cells`), grid, timing, convergence (dQ/Q, drhoU/rhoU per sub-iteration).
- `plot_pelanti_compare.py` copied here (writes PDFs next to itself, so the collocated PDFs are not overwritten):
  `python plot_pelanti_compare.py --p --case amrviz/dodecane_stag_relax_p` (same for `--pTg`).
- Build: `make -j8`; run: `mpiexec -n 4 ./nga2.dp.gnu.opt.mpi.exe -i input_test`.

## 5. Results

**p relaxation** (2000 cells, 4730 steps, 1 min 54 s on 4 ranks): masses exact, energy drift 3.4e-15, last-sub-iteration
dQ/Q ≤ 4e-3, VF guard 0, sliver active in 48 steps. Profiles vs exact/Pelanti as good as collocated; staggered has a
smaller velocity spike at the interface. PDF: `dodecane_shocktube_stag/dodecane_shocktube_p.pdf`.

**pTg relaxation** (6 min 20 s): runs to t=473 µs after the nucleation fix (§7). Energy drift 4e-15, total mass drift
-3.1e-7 (not exact — open), sliver active in 4705/4730 steps. Profiles ≈ collocated pTg: both match rarefaction, pressure,
liquid T; both miss Pelanti's evaporation-front structure near x≈0.88 (u bump to ~290 m/s, intermediate ρ plateau);
both show an α_v spike at the initial VF=0.5 cell x=0.75 (stag ~0.2, collocated ~0.13).
PDF: `dodecane_shocktube_stag/dodecane_shocktube_pTg.pdf`.

## 6. The sliver step (Chase's, in `get_energy`)

In a finest mixed cell whose transported gas fraction `1-VF < sliver_frac` (1e-2), with both masses positive: the gas in
the cell came from several parcels on different start-of-step isentropes, and a tiny gas volume makes its internal energy
unreliable. For an ideal/stiffened gas `(p+p∞)^(1/γ)·v` is constant on an isentrope. The band transports the sum
`A = Σ volume·(p+p∞)^(1/γ)` of the gas parcels (SLF component `isl=17`, plus the cell's own start-of-step gas). Requiring
all parcels at one pressure p* that fills the gas volume a_G gives `(p*+p∞)^(1/γ)=A/a_G`. The gas internal energy is
reset to its value at p* (gas density kept), the liquid takes the difference (total energy conserved), VF unchanged.
Counted in `nsliver`. Caveats: exact only for one fixed gas composition (with species γ comes from the cell
composition); dodecane vapor γ=1.021 gives e=p/(γ-1), amplifying p* errors ~48×. User: keep watching it, no change yet.

## 7. Bugs found and fixes

1. **Fortran case clash**: locals `wp`/`wm` collided with kind `WP` → renamed `wenop`/`wenom`.
2. **Stale VF across sub-iterations** → off-band VF/barycenter reset (§3).
3. **Spurious nucleation of the compressed liquid (root cause of the first pTg failures).** At 642 K the dodecane
   NASG + ideal-gas pair has two g_l=g_v crossings (solver EOS routines): ≈5.2e5 Pa (physical saturation) and ≈6e7 Pa
   (artifact). d(g_l-g_v)/dp = v_l-v_v has its minimum where v_v=v_l (≈R_v T ρ_l ≈ 1.6e7 Pa); above the upper crossing
   the ideal-gas "vapor" is denser than the liquid (ρ_v≈3200 vs 500 kg/m³ at 1e8 Pa). The left state (1e8 Pa, 642 K) is
   above it, so `get_pvsat(p_l,T_l)>p_l` and, with `p_cav=1e30`, max-ent `nucleate` seeded vapor in the whole left
   liquid; pTg relaxed it to VF≈0.976 with ~10% vapor at p≈6e7. With `BC_LIQ` ghosts (VF=1) this drove outflow at x=0
   (mass loss 7e-4, then cell 0 drained). The old `relax_igmix_nasg_finite` avoided it only through its pure-phase
   stability block (compares `p_l` with the lower root `get_psat(T_l)`), which the user removed from max-ent on purpose
   (not physical for finite rates, not needed with split-remix); `get_psat`'s comment in `relax_igmix_sg_class.f90`
   documents the spurious upper root. Physically this liquid must not nucleate (p ≫ p_sat, even > p_c).
   **Fix (option C, user's choice):** in `relax_igmix_max_ent_inst%nucleate`, cavitation returns if the vapor seed at
   `pvs` is at least as dense as the liquid; condensation returns if the liquid seed is not denser than the gas.
   EOS-agnostic, inherited by the NASG/finite classes. `test_max_ent` nucleation section unchanged.
   Derived: on the upper branch the test always rejects (pvs>p_l>p_min ⇒ v_v(pvs)<v_v(p_l)<v_l(p_l), assuming a single
   minimum of g_l-g_v). Not proven: acceptance on the lower branch needs v_v(p_sat)>v_l(p_l) (true far from the critical
   point). **Not in the tex** (user: skip the tex for now). Rejected options: finite `p_cav` (tuning), lower-root
   `get_psat` gate (SG/NASG-specific; its general form needs the same density condition to pick the branch).

## 8. Open items

1. ~~pTg total-mass drift~~ closed (§11): not real, the monitor prints masses to 6 digits; plotfile totals agree to 1e-15.
2. α_v spike and vapor layer in the rarefied liquid in pTg: caused by nucleation of pure liquid (§11); the physical
   nucleation criterion is open (classical nucleation theory proposed, not derived).
3. Sliver step fired in ~4600/4730 steps in pTg only because of nucleated vapor slivers; 48 steps with nucleation off.
4. Positivity gate / `rhoG_min` refusal: ported to a scratch copy and tested (§10): never fires in this case, no effect.
5. Untested: restart of the stag case, AMR (maxlvl>0; `get_dQdt` dies if the finest level is missing), surface tension,
   species with ns>1 in the liquid, `amrcomp_impact` with `amrmpcompstag`.
6. Collocated cases were not rebuilt after the base changes (defaults keep behavior; compile-check `amrcomp_impact` and
   `dodecane_shocktube` with exe backup before relying on them).
7. Nucleation density condition not yet in `relaxation_ent_max.tex` nor in `max_ent_open_items.md`.
8. Sub-cell vapor in liquid cells is not advected by single-plane PLIC (vapor pinned at the upstream face; §11).
9. The sharp interface does not reproduce the experimental evaporation front (§12); no accepted fix yet.
10. `amrmpcompstag` limits found while testing (§12): `get_primitive` sets p_G=0 when the gas internal energy is <=0
    (wrong for EOS with negative reference energies); the AMReX callbacks are registered under `type is (amrmpcompstag)`,
    so a subclass registers nothing and segfaults unless it registers its own dispatchers.

## 9. Scratch material (not in repo)

`/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/a7a75648-520e-4af0-be04-69fb0f89604e/scratchpad/`:
`stagdbg/` (debug copy of the case: mass per stage, boundary fluxes, left-boundary state), `groot/groot.f90`
(g_l-g_v scan of the dodecane pair at 642 K), `splitremix_stag.f90` (source of the ported routine).

Earlier in the same session (before the port): `examples/eos_relax/sat_sweep.f90` (`make sat`; six VF0 0.3-0.7
saturation sweeps through both max-ent inst classes) and a `sweeps` mode in `NGA2_VS_IAPWS.py`
(`python NGA2_VS_IAPWS.py sweeps` → `NGA2_VS_IAPWS_sweeps.pdf`); all 2400 relaxations converged, both classes on the NASG
model's own saturation curve (`sat_nasg_model.csv`).

## 10. Pressure wiggles behind the rarefaction tail (p relaxation) and the IC ramp

- The ±3e5 Pa wiggle in the p-relax inset is a start-up error: a ~10-cell wave train created in the first ~50 steps by the
  sharp 1e8 Pa jump, riding the u*-c* characteristic (= rarefaction tail), decaying afterwards. 0.2% density error times
  the stiff liquid c² gives the pressure amplitude. Not collocated vs staggered: a pure-liquid shock tube shows it at 8% of Δp.
- Chase's own code on his `amr_shocktube` (sharp IC on a face) has the same relative wiggle (p_min ≈ -6e6 Pa at nx=400);
  his 0–1e9 Pa plot hides it. Chase does not ramp: his shock tube and every interface are sharp; his shock-droplet cases only
  smooth the incoming single-phase gas shock at grid scale (`Hshock`, logistic δ=dx/2: H=0.73/0.27 in the two cells next to it).
- Tested and rejected: artificial-viscosity switch outside compression (worse, AV at the interface feeds the wave);
  relaxation off for the first steps (5x worse, crashes at 200 steps); Chase's positivity gate/`rhoG_min` refusal (never fire).
- Adopted (our choice, not in Chase's code): `Interface ramp width` (cells, default 0) in `examples/dodecane_shocktube_stag/src/simulation.f90`
  (`liquid_ramp_state`): liquid pressure tanh-ramped toward x0 along the left-state isentrope (T by bisection on
  `get_s_from_p_T`), initial condition only. Fixed-density ramp left a ~25 K cold spike at the interface; isentropic none.
  At 47 µs: sharp -9.7e5, 1 cell -5.0e5, 4 cells -1.0e4 Pa below plateau. `input` uses 4.
- Chase's logistic gas-shock profile (δ=dx/2) leaves a ~10 K hot spot (entropy start-up error) at the initial shock location; a sharp
  start leaves ~15 K (1D copy of `amr_sembian_simplified`).

## 11. pTg diagnosis (4-cell ramp)

- Bulk liquid nucleation: the rarefied liquid (≈593 K, p≈2.9e5) is below this NASG pair's p_sat(593 K)=3.33e5 on the
  physical branch; with `p_cav=1e30` max-ent nucleates every such cell (459 cells, α_v≈0.012), holding the plateau at p_sat.
  Pelanti 2022 relaxes only where min(α)>1e-4 and chemistry only if T>Tsat, so his liquid stays metastable.
  The trigger p_l<p_sat assumes no nucleation barrier; CNT estimate for dodecane at 593 K needs Δp≈1 MPa (estimate only).
- Stuck vapor / spike at x≈0.755: sub-cell vapor in liquid cells is reconstructed as a slab at a face; if that face is
  upstream the vapor never leaves (cells unchanged for 330 µs at 240 m/s).
- With `p_cav=-1e30`, `Tctol=1e30` (input_test): no vapor in the liquid, sliver 48 steps, 2 min instead of 6.
  Still missing: Pelanti's evaporation front (his liquid plateau 4.8e5 Pa, vapor 290 m/s; ours 2.94e5 Pa, 255 m/s).

## 12. Evaporation-front validation (Simões-Moreira & Shepherd 1999)

- `examples/dodecane_evaporation_front`: Pelanti 2022 Sec. 8.2.3 setup (liquid at p_sat(T), 1 mbar vapor chamber,
  SG dodecane of Pelanti & Shyue 2014 Table 2), 8 temperatures 453–573 K, 1.4 m tube (1 m: chamber shock exits at
  340 µs and corrupts the mass measurement), nucleation off. `make_inputs.py`, `front_velocity.py` (mass and jump
  methods), `compare_experiment.py` → `evaporation_front_comparison.pdf`. Digitized data in `data/`: Pelanti Fig. 7,
  Le Métayer et al. 2005 Fig. 5 (experiment and RH+CJ theory).
- Result (400–500 µs): the sharp pTg interface moves with the liquid (speed into liquid -0.15..+0.06 m/s vs 0.25–1.58
  measured), pressure behind the front about half the measured; late-time ṁ grid-converged (≈132 kg/m²/s at 523 K,
  ≈340 measured). Not merely sharp vs diffuse: relaxation of the interface cell leaves saturated residual liquid there,
  and nothing advances the front into the liquid.
- Trial, not adopted (user: not good ideas): Chapman–Jouguet interface flux with HEM products, notes in
  `src/thermo/cj_evaporation_front.md`, code in new untracked files `src/thermo/hem_mixture_class.f90`,
  `src/thermo/cj_front.f90`, `src/amrmpsolvers/amrmpcompstag_cj_class.f90`, case `examples/dodecane_cj_front`
  (one line each in `src/thermo/Make.package` and `src/amrmpsolvers/Make.package`). Components verified standalone,
  but in the solver the liquid-ahead state P0* is not selected (front speed 0.5x–8x experiment), and it needed a 3000 Pa
  chamber and a +1 MJ/kg energy datum. Remove these files and Make.package lines if not pursued.

## 13. Validation scope and task list (agreed 2026-11-13)

**Scope.** The code must handle regular evaporation, cavitation and condensation near the validity range of the EOS pair.
Near-critical states and explosive flashing are out of scope.

**Why the Simões-Moreira & Shepherd (S-M&S) evaporation front is out of scope for a sharp interface.**
- The equations are closed and the model picks a front speed, but the speed is set by the front's internal structure.
  A subsonic front has a precursor wave, so mass, momentum and energy conservation leave one unknown (LMS05 Sec. 1).
- Measured ṁ is 160–790 kg/m²/s (453–573 K). A flat interface fed by conduction from the superheated liquid gives
  1–3 kg/m²/s at 450 µs (real dodecane, CoolProp): 130–280 times less. Ja_s = c_p,l ΔT/L against the pressure behind
  the front is 0.24–0.98, so the products carry liquid droplets. The real front fragments the liquid (LMS05 Fig. 3).
- Across the front u₁−u₀ = ṁ(v₁−v₀) and p₀−p₁ = ṁ²(v₁−v₀): ~100 m/s and ~0.4 bar at 523 K. Larger ṁ gives the higher
  products velocity and liquid plateau of Pelanti's shock tube; ours has ṁ ≈ 0 relative to the liquid.
- Saurel et al. 2008 (Sec. 7.3–7.4): in their relaxation zone (ε₂ ≤ α ≤ 1−ε₂, ε₂ = 1e-6, mass transfer only if
  T > T_sat) the model becomes the equilibrium Euler system; the front is its expansion wave at u − c_eq (their Fig. 13),
  front speeds "of the same order" as S-M&S. They also state that under moderate conditions fronts are governed by
  multi-dimensional effects (thermal diffusion, capillarity). A sharp interface has no equilibrium-mixture region, so
  that wave cannot form.
- EOS validity is not an argument: Pelanti uses the same pair, and the S-M&S runs (453–573 K) sit inside the 400–600 K fit.

**Findings to keep (not acted on yet).**
- Heat conduction in `amrmpcompstag` (as in Chase's code) acts only off the band and only between two pure cells
  ([amrmpcompstag_class.f90](amrmpcompstag_class.f90) `get_dQdt`, x/y/z face loops). The band is the 3×3×3 neighbourhood
  of mixed cells, so no heat reaches the interface. `amrmpcomp` conducts on every face where the phase exists on both
  sides, weighted by the smaller phase fraction, and has gas-species diffusion (Le = 1) with interdiffusion enthalpy.
- **Species-diffusion units in `amrmpcomp`:** the flux is `condG·ΔY` with `condG = (1−maxVF)·k/Δx`, i.e. ρD = k
  [W/(m·K)] instead of k/c_p [kg/(m·s)]. In `amrcomp_impact` (non-dimensional, c_p,air = 0.877) this gives Le = 1.14
  instead of 1; in an SI case ρD would be ~1000 times too large. Not fixed yet, to keep the impact runs consistent.
- **The 10 % conduction content limiter** (`amrmpcomp` x-face heat flux, commit `1b534bf2`) caps the flux by
  max(Q(3),0), which depends on the energy reference q. Leave it out of the port.
- **The interface heat flux** in `amrmpcomp` uses cell-centre distances and the smaller phase fraction as face weight.
  Standalone 1D Stefan test (St = 0.5, no flow, interface cell held at T_sat): s/s_exact = 0.830, 0.900, 0.925, 0.959
  at 20, 40, 80, 160 cells; using the distance to the interface gives 1.0004 at 20 cells. Measure in the solver (task 7).

**Task list.**
1. **Agree on the explanation and the port decisions.** Done 2026-11-13.
2. **1D cavitation check: two liquid columns pulled apart.** Closed water tube, columns at ±U₀, exact reference from
   linear acoustics with a vapor cavity at p_sat (discrete vapor cavity model). Case `examples/column_separation_stag`.
3. **1D cavitation against experiment: water hammer with column separation.** Bergant & Simpson 1999 rig (37.2 m,
   22 mm copper pipe), first cavity collapses. Needs a reservoir pressure boundary.
4. **Port heat conduction from `amrmpcomp` into `amrmpcompstag`.** All faces including the band, collocated rule, no
   10 % limiter. Deferred until the impact runs are done.
5. **Port gas-species diffusion with the unit fix, in both solvers.** Separate ρD field (`rhoDL`/`rhoDG`) set by the
   case. Deferred until the impact runs are done (changes `amrcomp_impact` results).
6. **1D sucking problem.** Superheated liquid evaporating into a vapor layer, analytical (Sato & Ničeno 2013 §3.2).
7. **1D Stefan problem: evaporation and condensation.** Analytical; grid convergence of the interface heat flux.
8. **1D Stefan diffusion tube.** Water into air; Stefan's law, Sparrow & Nunez 1988, Medrado et al. 2022.
9. **2D/3D cases, later.** Scriven bubble, d²-law droplet, venturi. Diffusion-driven cases cost ≥1e7 explicit steps.
10. **Decide what to do with the CJ trial code** (§12): keep or remove the untracked files and Make.package lines.

**Candidate cases added 2026-11-14** (proposed, not agreed; all papers in Zotero). Pure-vapor cases need no species
diffusion and reuse `stefan_stag`; cases with air need task 5. Real water is too stiff for most of them: use a refitted
fluid (N10-style, §13 Stefan status); the analytical answers hold for any constant properties.

11. **1D pool, pure vapor (two-sided Neumann problem).** Liquid at rest on a closed bottom (x < X(t), initially T_l0),
    vapor x > X(t) (initially T_∞) leaving through a fixed-p outlet, interface at T_sat(p). Similarity solution (derived):
    X = 2λ√(α_l t), ṁ = −ρ_l λ√(α_l/t), u_v = λ√(α_l/t)(1 − ρ_l/ρ_v) uniform, liquid T = T_l0 + (T_sat − T_l0)
    erfc(−η_l)/erfc(−λ), vapor T = T_∞ − (T_∞ − T_sat) erfc(ξ − κ)/erfc(ξ_I − κ) with η_l = x/(2√(α_l t)),
    ξ = x/(2√(α_v t)), κ = λ√(α_l/α_v)(1 − ρ_l/ρ_v), ξ_I − κ = λ√(α_l/α_v)ρ_l/ρ_v; λ from ṁL = k_v ∂T_v/∂x − k_l ∂T_l/∂x
    (α = k/(ρc_p)). One solution covers three cases: sucking (T_∞ = T_sat, T_l0 > T_sat), hot vapor over a saturated
    pool (T_l0 = T_sat), condensation on a subcooled pool. **Verified** in the sucking limit: water 1 atm, ΔT = 5 K gives
    β = 0.76774 vs Bureš & Sato 2021 Table 2 0.7677. Real water: liquid effusivity is ~300× the vapor's, so +10 K vapor
    over a pool 0.1 K subcooled already condenses (ṁ√t = −2.7e-5 vs +1.4e-5 kg/m²/s^½ at T_l0 = T_sat). Here the
    moving phase is the vapor, so the liquid-column deceleration dips of the Stefan case (§13 Stefan status) are absent.
    Departures: constant ρ_v (vapor thermal expansion ~ΔT/T makes u_v non-uniform; keep ΔT small), recoil
    p_l − p_v = ṁ²(1/ρ_v − 1/ρ_l) neglected (a diagnostic, cf. Hardt & Wondra 2008 Stefan problem 2).
12. **1D pool, cold liquid under hot air (needs task 5).** igmix vapor+air gas; interface at the wet-bulb state set by
    p_sat(T_I) = Y-based vapor partial pressure, which pTg gives in mixed cells. Same similarity structure with an
    erf(ξ − κ) profile for both T and Y_v; unknowns λ and T_I (derived form, not yet written out or verified). The
    planar analogue of the d² law; steady finite-domain version is task 8.
13. **d² law, droplet in its own superheated vapor (2D first).** No species: droplet stays at T_sat, quasi-steady
    ṁ = 4π r_s (k_v/c_p,v) ln(1 + B_T)/(1 − r_s/R_∞), B_T = c_p,v(T_∞ − T_sat)/L, d(d²)/dt = −8k_v ln(1 + B_T)/(ρ_l c_p,v)
    for R_∞ → ∞ (Law 1982). 2D circular drop needs a finite R_∞: ṁ' = 2π(k_v/c_p,v) ln(1 + B_T)/ln(R_∞/r_s), from the
    species solution of Pathak & Raessi 2018 (circular and spherical, steady and transient) by the heat/mass analogy;
    hold T = T_∞ outside R_∞. Real water: lifetime ~2 s at d = 100 µm, B_T(50 K) = 0.045, so compare the quasi-steady
    ṁ(r_s) over a window or use a refitted fluid. With air (needs task 5): Pathak & Raessi 2018 directly, Palmore &
    Desjardins 2019 §6, Wenzel & Arienti 2023 §5.4, Tanguy et al. 2007 §4.1.
    **Status 2026-11-14:** case `examples/droplet_vapor_stag` (quarter domain [0,L]², drop at the origin, symmetry at
    x/y-low; x/y-high ghosts = vapor at p_sat and T_qs(r, R_measured), the Pathak & Raessi Fig. 2 Dirichlet with
    R_e = √2 L; zero-gradient velocity). N10 fluid, ΔT = 20 K (B_T = 0.4, Ja_g = 0.01), R0 = 0.5 mm, L = 2 mm, 64²;
    init = quasi-steady T(r) and radial u. Formulas checked against direct ODE integration (profile and R(t)).
    Smoke test to 0.17 ms (1460 steps): R/R_ex − 1 within ±2e-5, ṁ within ±3 % (monitor-period noise), probe T
    within 0.01 K, 33 mixed cells, no nucleation.
    **Mesh study done 2026-11-14** (`input_nx16`, `input_nx32`, `input` = 64²; to 18.5 ms, (R/R0)² = 0.36; single
    level, `conduct_mixed` + `conduct_dist`, pTg split-remix, CFL 0.5, 3 subit):

    | grid | R0/Δx | steps | wall | R/R_ex − 1 (end) | mean ṁ'/ṁ'_qs − 1 | T − T_qs at 18 ms, rms (max) |
    |---|---|---|---|---|---|---|
    | 16² | 4 | 29,611 | 3.2 min, 4 ranks | −5.2 % | +6.7 % | 0.43 K (1.24) |
    | 32² | 8 | 59,222 | 12 min, 8 ranks | −1.8 % | +2.3 % | 0.10 K (0.55) |
    | 64² | 16 | 158,861 | 94 min, 8 ranks (partly contended) | −1.3 % | +1.6 % | 0.09 K (0.81) |

    dt is acoustic at 16²/32², heat-diffusion limited at 64². Quasi-steady model error ε = (ρ_v/ρ_l)ln(1+B)/ln(R_e/R0)
    ≈ 0.005. Radius error drops 2.9× from 16² to 32² but only 1.4× from 32² to 64²; at 64² it is < 0.02 % up to
    6 ms, then grows. **Cause (measured): the drop loses circularity.** Axis vs diagonal extent differs by up to
    −14 % (64², 6 ms) and +39 % (32², 15 ms); at 64² the axis radius grows to 0.514 mm at 1 ms while the area
    shrinks, i.e. liquid is carried toward the axes by tangential flow (liquid 2–3 cm/s, vapor up to 0.2 m/s).
    The flow is driven by ±200 Pa pressure noise in mixed cells (physical recoil ṁ''²/ρ_v ≈ 0.7 Pa); many mixed
    cells sit at liquid fraction 0.010 (the VF_nuc edge of the split-remix band test). Not `conduct_dist`:
    with it off the 1 ms distortion is larger (axis radius 0.531 mm). The 1D slab distance of `conduct_dist` is
    still wrong on oblique faces (multi-D fix: axis crossing of the PLIC plane, Gibou et al. 2002), not done.
    Untested hypotheses for the noise: discrete evaporation pulses (vapor c ≈ 92 m/s), random PLIC normals of
    newly mixed cells in split-remix. Proposed discriminator (not run): 64² to 0.2 ms with k_v = 0.
    Plots: `plot_mesh_study.py [--height-cm 4]` → `mesh_study[_4cm].pdf` (R(t) and T(r) vs analytical, user style);
    `plot_drop.py <case>` → diagnostics (radius error, ṁ, 2D T − T_qs map). Open user decisions: fast fictitious
    fluid and AMR for finer runs; fix of the mixed-cell pressure noise.
14. **Closed-tank evaporation/condensation** (Bibal et al. 2024 §4.1.1). Closed 1D tube, liquid layer under saturated
    vapor, bottom wall set to T_w; end state exact from total mass, volume and T_w: T = T_w, p = p_sat(T_w), interface
    position from ρ_l V_l + ρ_v V_v = M. Both directions in one setup; end state independent of k, so k can be scaled.
15. **1D interface conduction, no phase change** (Wenzel & Arienti 2023 §5.2): air/water erfc solution, a check of
    `conduct_dist` and of task 4 before tasks 6 and 11.
16. **Near-interface evaporation shock tube** (De Lorenzo et al. 2019 §7.4): near-pure saturated liquid at 10 MPa vs
    near-pure vapor at 9 MPa; check the NASG fit range first.
17. **Water expansion tube, like-for-like** (Pelanti & Shyue 2014 §5.1, Sirianni & Re 2026 Table 5): start from
    α_v = 1e-2 as the papers do; band cells take the whole-cell relaxation, the papers' model.
18. **Multi-D:** Scriven bubble (Tanguy et al. 2014 §4.2, Bureš & Sato 2021 §3.2; 2D cylindrical analytic in Shalaby &
    Abu-Bakr 2021) and vapor bubble collapse with condensation (Pelanti & Shyue 2014 §5.4, Bibal et al. 2024 §4.3).
Out of scope or blocked: Edwards–O'Brien/Canon blowdown (flashing at high superheat), planar evaporation with species
(Wenzel & Arienti 2023 §5.3, needs task 5). Suggested order: 15 → 11 (sucking, then subcooled pool) → 14 → 13.

Tasks 6–8 depend on 4–5. Papers in Zotero: Bergant & Simpson 1999, Saurel et al. 2008, Simões-Moreira & Shepherd 1999.

**Task 2 status (2026-11-13).** Case `examples/column_separation_stag` (new; `compare_dvcm.py` = DVCM reference with a
cavity allowed at every node, `column_separation.pdf`). Water 300 K, 1 bar, U₀ = 10 m/s, 1 m tube, nx = 2000, max-ent
NASG finite class at instantaneous rates. `p` run: matches linear acoustics (−16.9 MPa tension, wall hammer timing),
energy drift 6.5e-15, ringing at the jumps. `pTg` run: cavity 4.9 mm vs 6.16 mm, collapse ~0.58 vs 0.62 ms, second
cavity 3.3 vs 6.1 mm. Cause: split-remix relaxes only the reactor (2·min(VF,1−VF) of the cell); with
`remix_mode=remix_rigid` the inert liquid keeps its tension, so mixed cells hold PL = −1…−8 MPa next to PG = p_sat for
~0.3 ms. The slow centre cavity lets a tension wave run out and nucleate the whole rarefied region (810 cells at 0.19 ms).
Open: test `remix_rigidM` (whole-cell mechanical relaxation after remix), which needs a one-line change in
`amrmpcompstag_class.f90`.
`remix_rigidM` test (line flipped temporarily, restored): first cavity 6.074 mm at 0.306 ms (reference 6.155 at 0.310),
liquid in mixed cells at p_sat, stray seeds ≤ 1.7e-5 gas fraction (99.9 % of the gas within 20 cells of the centre).
Crashes in the collapse (0.557 ms; 0.527 ms with `Sliver fraction : 0`): `RELAX_BAD_GAS` in a near-pure seed next to
the cavity (1−VF ≈ 1.4e-6) whose gas energy gives T_g ≈ −270 K (−955 K without sliver). The seeds are sound (300 K,
p_sat) at 0.52 ms, so their gas energy is corrupted within ~7 µs as the columns close. Not the sliver step. Open: trace
Q(4)/Q(2) of that cell through transport, `get_energy` and relaxation (scratch copy of the solver).
Case keys added: `Run label` (appended to the case name; keep it short, the amrviz plotfile path overflows its string
at ~64 characters) and `Sliver fraction` (`fs%sliver_frac`).
User (2026-11-13): `remix_rigidM` is not a good option; do not pursue it. The rigid-remix result stands as the result
of the current split-remix design.

**`rigidM` crash: root cause and fix (2026-11-13, later).** Traced stage by stage in a scratch copy of the solver.
1. The `rigidM` whole-cell step is mechanical only (`Prelax`). When the collapse wave raises the liquid to MPa while a
   vapor seed sits at p_sat, pressure equilibrium at the end pressure p* puts p*·ΔV into the seed: e_g rises from
   2.4e6 to 1e8–3e8 J/kg (T_g ~ 1e5 K) instead of the seed condensing.
2. `get_energy` band cells price the gas work at the midpoint PG: S_G = −(1−VF)·PG·div. When transport replaces a
   cell's gas with a p_sat parcel, PG is still the old seed's pressure (11–15 MPa), and a 0.07–0.25 % expansion takes
   more than the new gas holds (thermal content p_g·V_g/(γ−1)) → T_g < 0 → `RELAX_BAD_GAS`. The sliver step resets the
   gas to its parcels' common pressure p*, but the work pass after it still used PG.
Fix (input-selectable, defaults unchanged): `remix_mode=remix_rigidMT` (whole-cell pT after remix; the seed stays at
the liquid temperature) and `sliver_pwork=.true.` (in sliver cells the gas works at its post-sliver pressure; the
mixture work dW is unchanged, so energy is conserved). Case keys `Remix mode : rigidMT`, `Sliver gas work : .true.`.
Result to 0.8 ms (`probes_pTg_rigidMT_pwork`): max cavity 6.074 mm at 0.306 ms (ref. 6.155 at 0.310), cavity closes
0.599 ms (0.604), collapse peak 17.5 MPa at 0.618 ms (17.1), wall cavity and second cavity track the reference,
energy drift 1e-13. Remaining: brief pressure spikes next to the centre at 0.52–0.6 ms (stray seeds collapsing).
`remix_mode` and `sliver_pwork` are now fields of `amrmpcompstag` (were a compile-time parameter / absent).
Full 1.2 ms run (`rigidMT` + `sliver_pwork`) crashed at 1.018 ms in `check_state`: a stray seed cell at x ≈ 0.34 m with
1−VF = 1.06e-12 (just below `VFhi`, so "mixed") and gas mass −1.7e-14. Split-remix cleans pure cells by VF only, so a
mixed cell with a non-positive phasic mass is never cleaned. Tested in the scratch copy only (NOT in src yet): after
relaxation, a mixed cell with Q(2) ≤ 0 (Q(1) ≤ 0) is set pure liquid (gas) and goes through the existing cleanup. With
it the run reaches 1.2 ms (energy drift −1.3e-13); second cavity ≈ 5.8 mm vs 6.1 mm reference
(`probes_pTg_rigidMT_pwork_clean`, stitched: real case to 0.95 ms + scratch restart). Paused here 2026-11-13; next:
agree on porting the cleanup (as an option, default off), then the early seed-collapse spikes.
Scratch debug case: `/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/1e3b7037-1286-4191-8630-fbad875078c3/scratchpad/coldbg`.
Cleanup ported as `clean_empty_phase` (default off; case key `Empty phase cleanup`). Full run from t = 0 to 1.2 ms with
all three fixes (`input_test_allfix`, `probes_pTg_allfix`, `column_separation.pdf`): first cavity 6.074 mm at 0.306 ms
(ref. 6.155 at 0.310), closes 0.599 ms (0.604), second cavity 5.812 mm at 0.908 ms (6.142 at 0.927); early spikes up to
~19 MPa from stray seeds at 0.52–0.6 ms. Energy drift < 1e-12 until 1.17 ms, then 2.9e-9 by 1.2 ms (second collapse;
cause not yet traced).
`VFrb` routing now capped at 0.5 − VF_nuc (near-pure cells always go to nucleation/split-remix; no change for VFrb ≤ 0.49);
case key `VF relaxation band`. Runs to 1.2 ms (`runs/vb49`, `runs/vb49pw`; `column_separation_pTg.pdf`, pTg only):
rigid remix + VFrb = 0.49, no other fix: first cavity 6.073 mm at 0.306 ms, closes 0.601 ms, second cavity 5.676 mm at
0.905 ms (ref. 6.155/0.310/0.604/6.142/0.927); same as rigidMT all-fixes (6.074/0.306/0.599/5.812/0.908) except the second
cavity; no crash without fixes 2–3; adding the sliver gas work changes nothing. Pre-collapse spikes next to the centre up to
37.5 MPa (all-fixes 31.4); energy drift at 1.2 ms 1.1e-8 (vb49), 5.4e-9 (vb49pw), 2.9e-9 (all-fixes).

### RESUME HERE (end of 2026-11-13 session)

**Agreed configuration for `column_separation_stag`** (now in `input`): `Remix mode : rigid`, `VF relaxation band : 0.49`,
`Sliver gas work : .false.`, `Empty phase cleanup : .false.`, `Cavitation pressure threshold : 1e30` (not yet changed).
The user rejected `rigidM` as a direction but chose plain rigid + VFrb 0.49 without other fixes.

**Solver switches in `amrmpcompstag_class.f90`** (all default to the old behaviour; set from the case input):
- `remix_mode` = `remix_rigid` (default) | `remix_rigidM` | `remix_rigidMT` (whole-cell p, or pT, after remix).
- `sliver_pwork` (fix 2): sliver cells' gas work at the post-sliver pressure instead of the stale midpoint PG.
- `clean_empty_phase` (fix 3): after relaxation, a mixed cell with Q(2) ≤ 0 (Q(1) ≤ 0) becomes pure liquid (gas).
- `VFrb` routing capped at 0.5 − VF_nuc (no-op for VFrb ≤ 0.49).
Case keys: `Remix mode`, `Sliver gas work`, `Empty phase cleanup`, `VF relaxation band`, `Sliver fraction`, `Run label`
(keep it short: amrviz path string overflows ~64 chars).

**Spike investigation (pre-collapse pressure spikes next to the centre, 0.45–0.6 ms):**
- Mechanism (traced): liquid slugs inside the cavity region collide at ±16 m/s → Joukowsky ρc·16 ≈ 27 MPa. Slugs come from
  gas pockets at the cavity edges: the edges become bubbly (VF 0.36/0.76/0.92 over 3 cells at 0.3 ms) and break into
  liquid layers + gas pockets while the columns return.
- Seeds appear in a band travelling with the wave fronts: (1) a start-up tension pulse leaving the centre before the
  cavity opens; (2) undershoot ("ringing") at the 17 MPa → p_sat drops after 0.31 ms. Seeds then survive in the
  marginal p_sat liquid.
- Cavitation threshold scan (runs/vb49pc0, vb49pcm2, vb49pcm8; `column_separation_pTg_pcav.pdf`): p_cav = 0 / −2 / −8 MPa →
  gas cells at 0.5 ms 1028 / 18 / 8; max centre spike 28.6 / 18.7 / 23.4 MPa; first cavity unchanged (6.07 mm). The
  user saw "not much improvement". −2 and −8 MPa runs crashed at 0.604 / 0.591 ms (`RELAX_BAD_GAS`, the stale-PG gas
  work that `sliver_pwork` fixes); the instrumented p_cav = 0 scratch run crashed at 0.55 ms. **Rigid + VFrb 0.49
  without `sliver_pwork` is not robust through the collapse** (one run survived by luck of seed orientation).
- Remaining spike source with few seeds: the cavity's own edge pockets (8–21 gas cells) → scheme overshoot at the pressure
  drops or the relaxation of mixed cells at a closing interface. Not pursued further.

**Reference caveat:** the DVCM reference (`compare_dvcm.py`, my construction, no paper) allows a cavity at every node. Its
short drops to p_sat at 0.85/0.93/1.0 ms are multi-cavity features; Bergant & Simpson 1999 warn DVCM "may generate
unrealistic pressure spikes associated with multicavity collapse" (ratio cavity/reach volume should be < 10 %). Trust
only the main cavity history and plateau timing, not these short dips. A plane+wall-only DVCM variant drives interior
liquid to −8.5 MPa instead.

**User's state:** conference approaching; needs minimum vaporization validation. Shock tube, cavitation tube, column
separation "none worked" in their view. Task 3 (Bergant & Simpson) set aside: same collapse issues plus reservoir BC,
pipe elasticity, friction.

**Stefan problem: DONE 2026-11-13 (see "Stefan status" below). Original proposal kept for reference:**
- Benchmark: Welch & Wilson 2000 §4 (Zotero) one-phase Stefan: heated wall at T_sat+ΔT, vapor layer, liquid at T_sat
  pushed away; δ(t) = 2λ√(α_v t), λ e^{λ²} erf λ = c_p,v ΔT/(h_lg√π); T(x,t) = T_w + (T_sat−T_w) erf(x/(2√(α t)))/erf λ.
- Needs heat conduction into interface cells: add `conduct_mixed` (default .false.) to `amrmpcompstag` using the
  `amrmpcomp` rule (all faces incl. band where the phase exists on both sides, weight = min phase fraction, no 10 %
  limiter). First order: standalone test s/s_exact 0.83/0.90/0.925/0.959 at 20/40/80/160 cells; distance-to-interface
  variant exact (§13 findings).
- Fluid (Welch & Wilson film-boiling property set): ρ_l = 200, ρ_v = 5 kg/m³, c_p,l = 400, c_p,v = 200 J/kg/K,
  h_lg = 10 kJ/kg, k_v = 1 W/m/K (α_v = 1e-3 m²/s), T_sat = 500 K at p = 1.0135e5 Pa. Vapor IG: R = p/(ρT) = 40.54,
  c_v = 159.46, γ = 1.254. Liquid SG, soft (c_l ≈ 400 m/s): γ = 1 + c²/(2e5) = 1.8, c_v = 400/γ, p+p∞ = c²ρ/γ ≈ 1.78e7.
  Fix q_l (with q_v = 0) from h_v − h_l = h_lg and q'_l (q'_v = 0) from g_l = g_v at (p_sat, T_sat); verify T_sat(p) and
  h_lg with the EOS routines before running.
- ΔT = 5 K → St = 0.1, λ ≈ 0.22, vapor density change 1 %; δ ≈ 1 mm after ~5 ms; ~2e5 steps at 100 cells.
- Wall: hold T_wall by resetting cell 0's vapor energy each step (shift reference to that cell centre); far end open
  (foextrap). Settings: rigid, VFrb 0.49, p_cav = 0, pure vapor gas (air zero carrier).
- Outputs: interface position and liquid velocity vs analytical, grids 25/50/100 cells.

Scratch debug case (solver copy + stage trace + tension logger): `/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/1e3b7037-1286-4191-8630-fbad875078c3/scratchpad/coldbg`
(temporary; its amrmpsolvers copy is the current src plus nothing else; `src/simulation.f90` has `trace` and `tension_log`).

**Stefan status (2026-11-13).**
- Solver: `amrmpcompstag%conduct_mixed` (default `.false.`; case key `Conduction into mixed cells`). When on, every x/y/z face,
  band included, gets phasic conduction where the phase exists on both sides (VF ≥ VFlo liquid, VF ≤ VFhi gas), weight =
  smaller phase fraction (collocated rule), no 10 % limiter; when off the old pure-cell off-band code runs unchanged. Band
  cells keep the transported content `Qold+dt·div F` in `get_energy`, so the band-face term reaches the interface cell.
- EOS: `examples/stefan_stag/eos_check/` (`make run`): SG liquid (NASG b=0) γ=1.8, p∞=1.7676e7, c_v=222.2, q=−1.1e5,
  q'=1237.53; IG vapor γ=1.25423, c_v=159.46 (R=40.54), q=q'=0. Verified with the EOS routines: ρ_l=200, ρ_v=5, c_l=400,
  c_p 400/200, h_lg=1e4, g_l−g_v=−6e-11, `get_psat(500)`=1.0135e5 (rel. 1e-14), dp_sat/dT = Clapeyron (102.56 Pa/K, i.e.
  dT_sat/dp ≈ 0.01 K/Pa: 5 K superheat ≈ 500 Pa), VF=0.5 pTg cell conserves mass and energy exactly. λ=0.22002.
- Case `examples/stefan_stag`: wall x=0 (reflect), cell 0 vapor held at T_w each sub-iteration (gas energy shift at fixed
  ρ_g, `hold_wall_temperature`), exact reference at x_w=dx/2; open end = `ext_dir` Q ghost of saturated liquid at p_sat
  (`stefan_bc`; zero-gradient U). Needed: a non-reflecting/foextrap end lets p drift by ρ_l c_l Δu ≈ 8 kPa (80 K of T_sat).
  IC = exact solution at t0 from `Initial vapor thickness` (0.4 mm → t0=0.826 ms), liquid at u_exact(t0). Lx=1.2 mm,
  t_end=5 ms, rigid remix, VFrb 0.49, p_cav=0, Tctol=1e30, sliver 1e-2, k_l=0. Monitors every 1e-5 s:
  `monitor/stefan_<case>` (x_I, u_l, P interface, wall heat, each with the exact value). Plot: `python plot_stefan.py`
  → `stefan_validation.pdf` + error table.
- Results at 5 ms (displacement error = (x_I−x_I(t0))/exact −1): 25 cells −6.4 % (x_I −3.7 %, wall heat −7.2 %),
  50 cells −4.0 % (x_I −2.4 %, wall heat −4.4 %), 100 cells −2.3 % (x_I −1.3 %, wall heat −2.6 %); observed order
  0.67 (25→50), 0.83 (50→100). The error builds up between t0 and ~2.2 ms (+2 % overshoot, then deficit) and is flat
  afterwards (late interface speed ≈ exact); cause of the early transient not traced. 100 cells: 2.9e5 steps. Control 25 cells without
  `conduct_mixed`: interface stalls at 0.45 mm (−55 %), wall heat 1.1 vs 30.6 J/m². Run time 2 / 7.5 min (25/50, 1 rank).
- u_l noise tests (25 cells, `input_nx25_<label>`): `VF relaxation band` 0.2 and 0 → interface stalls (−98 %
  displacement): in split-remix the interface cell (VF 0.958) ends thermally equilibrated at 501.9 K, liquid beyond 500.6 K,
  i.e. conducted heat superheats the liquid instead of evaporating it; whole-cell pTg (VFrb 0.49) is required. Sliver 0
  and CFL 0.25: identical to baseline. u_l error binned by the interface cell's gas fraction: 25 cells −1 % near faces,
  −13 % mid-cell; 50: −1.5…−7 %; 100: −0.4…−4 % → the oscillation is the first-order interface heat flux (cell crossing),
  not a relaxation or time-step effect.
- `conduct_dist` (default `.false.`, case key `Interface distance conduction`, needs `conduct_mixed`): a face between a
  pure cell and a mixed cell with phase fraction a ≥ `conduct_dist_min` (0.01, = the near-pure routing threshold) gets
  weight 1/(½+a) instead of a, i.e. k(T_pure−T_mixed)/d with d the 1D distance from the pure cell centre to the interface
  (exact only in 1D; multi-D needs the PLIC distance and face aperture). 25 cells (`input_nx25_dist`): displacement error
  −0.13 % (was −6.4 %), max |x_I err| 1.2 % (3.9 %), wall heat −0.4 % (−7.2 %), slow u_l error 3.1 % (9.1 %), u_l swing
  over a cell −5…+2 % (−13…+1 %); T_v profile on the exact one. Remaining: early overshoot +4.6 % at 1.3 ms (start-up),
  u_l drops at each cell crossing (a < 0.01 falls back to weight a).
  50 cells (`input_nx50_dist`, 7.6 min): x_I +0.013 %, displacement +0.02 %, wall heat −0.3 % at 5 ms. The start-up
  overshoot is grid-independent (+4.6 % at 25, +4.4 % at 50 cells, peak ~1.3 ms, gone by ~3 ms), so it is not the
  conduction discretization; suspects: IC of the interface cell, early interface-pressure dips (to −246 Pa at 50 cells).
  Plot: `python plot_stefan.py 25 50 dist` → `stefan_validation_dist.pdf`. 100 cells not run.
  15/30/60 cells (`input_nx{15,30,60}_dist`; 1, 3, ~10 min): x_I at 5 ms −0.42/−0.06/+0.055 %, wall heat −0.38/−0.38/
  −0.27 %, mean |x_I err| over 3–5 ms 0.40/0.056/0.056 %, vapor T rms error at 5 ms 0.008/0.059/0.042 K. 30 and 60 sit
  on the same ~0.06 % floor (no measurable order beyond 30 cells); start-up peak 5.8/5.0/4.2 % (decreases slowly).
  `python plot_stefan.py 15 30 60 dist` (overwrites `stefan_validation_dist.pdf`).
- From scratch (2026-11-14, 15 cells; pure saturated liquid at t=0, nucleation on: `p_cav=1e30`). New: thermo field
  `Tstol` (`relax_igmix_sg_class`, default 0 = old test; max-ent `nucleate` also requires p_vsat(p_l,T_l−Tstol)>p_l−p_j;
  case key `Cavitation superheat tolerance`), case keys `Initial vapor thickness : 0` (from scratch) and `Wall heating time`
  (ramp of the held T), wall hold = gas if present else liquid (fixed phasic density), monitor column `Mixed cells`.
  Results: step start (`scratch`, Tstol 1 K): the wall cell's liquid heated at fixed density makes a +32 kPa pulse; the
  scheme's ringing behind its front (−100…−300 Pa) nucleates the column cell by cell at ~c_l (15/15 mixed cells by
  3.4 µs, shown with per-step monitors in `s3short`); single interface again by 3.5 ms, x_I +7 % at 5 ms, late growth
  rate of δ² 0.75–0.81 of exact (initialized run: 0.95–0.98). Tstol 3 K (`scratch3`): same cascade, then stall and a burst
  at 4 ms. Ramp 1 ms (`scratchr`): a 1e-4 seed forms and starves (only its gas is held; < 1 % gas → split-remix, which does
  not evaporate), wall heat 0.5 vs 52 J/m². Not resolved; options: ramp + hold both phases, seed fallback.
- Refitted fluid "N10" (`eos_check 10 100 4e4`: h_lg, c_p,v, k_v ×10 → same St, α_v, λ; c_l=100, p_sat=0.4 bar,
  c_v=89.8 m/s; dT_sat/dp 9.75e-4 K/Pa, 10× lower; all checks to round-off). `get_psat` needs R_l/R_v>1 (its bracket
  starts at the minimum of ln p_vsat−ln p): p_sat=0.5 bar (R_l/R_v=0.95) fails, hence 0.4 bar. Liquid γ=1.05,
  p∞=1.8648e6, c_v=380.95, q=7e5, q'=9849.25; vapor γ=1.008065, c_v=1984, k_v=10.
  15 cells initialized (`input_nx15_N10`, 19 s vs 62 s, 4× fewer steps): start-up peak 3.4 % (was 5.8 %) and gone by
  1.1 ms; mean |x_I err| 3–5 ms 0.13 % (0.40 %); δ² growth 1.003 of exact (0.954); interface T_sat dips −0.18 K at most
  (−2 K); faster ±0.1 K acoustic ringing, noisier u_l. Plot `stefan_N10_15.pdf`.
  15 cells from scratch, step heating, Tstol 1 K (`input_nx15_N10scratch`, 35 s): works: δ² growth 0.97–0.99 of exact,
  virtual origin +0.02…+0.07 ms, x_I −1.1 %, wall heat −0.5 % at 5 ms. Early transient: the column flashes into a bubbly
  region (up to 11 mixed cells, 20–38 % gas, liquid 498 K at 0.5 ms), collapsed into one interface by ~1.5 ms; one
  near-pure seed (2.5e-3) stays next to the interface.
  The slow oscillation (period 0.3–0.5 ms) is the 1D vapor-layer spring / liquid-column mass oscillator,
  T ≈ 2π√(ρ_l L δ/(ρ_v c_v²)) ≈ 0.3 ms, excited by the step start (wall liquid 5 K superheated flashes at once) and barely
  damped (fixed-p outlet reflects). Tstol 3 K (`input_nx15_N10scr3`): max mixed cells 11→8, max |x_I err| 0.5–2 ms 30→16 %,
  x_I +0.54 % at 5 ms, δ² growth 0.997; start-up peak still ~+48 % at 0.3 ms, P_I −2.4/+5.4 kPa. Remaining options:
  gentle start (ramp + hold both phases, or thin exact layer), absorbing outlet with relaxation to p_sat.
  Gentle start tried: wall hold now heats every phase present (gas and liquid, fixed phasic densities; no change for the
  initialized runs, whose wall cell is pure vapor), `Wall heating time : 5e-4`. Tstol 0.5 K (`N10ramp`): no overshoot,
  u_l peak 1.2 m/s (2.1 step), P_I −1.1/+2.3 kPa, still 11 mixed cells (dips > 0.5 K), x_I −2.0 % at 5 ms, δ² growth 1.001,
  virtual origin +0.21 ms (ramp lag). Tstol 2 K (`N10ramp2`): 6 mixed cells, larger burst (u_l 1.5 m/s), x_I −2.4 %,
  growth 1.001, origin +0.25 ms. Trade-off: the superheat stored before the threshold is released at once and excites the
  oscillator; a low threshold lets the column nucleate. All variants reach the exact growth rate; the offset is the start.
  `N10ramp` at 30 cells (`input_nx30_N10ramp`, 2.7 min): smoother (u_l peak 0.9 vs 1.2 m/s, no backflow, P_I −0.6/+1.9 kPa),
  but up to 15 of 30 cells are mixed at once, 2 seeds left at 5 ms; x_I −2.3 %, growth 1.001, origin +0.24 ms
  (the lag does not shrink with the grid: it is the ramp). Plot `python plot_stefan.py 15 30 N10ramp`.
- Finite chemical rate as a fix (estimate, not run; N10, 30 cells): the column nucleates because the outlet-reflected ringing
  pulls p below p_sat − Tstol/(dT_sat/dp) ≈ p_sat − 513 Pa (dips −625 Pa at 30, −1088 Pa at 15 cells), not because of heat
  (k_l=0, liquid at 500 K). A uniform τ_C cannot fix it: interface cell lag ΔT ≈ q τ_C/(ρ_v c_p,v dx/2) ≈ 2.5e5·τ_C K
  (q ≈ 4.9e4 W/m² at 5 ms), so <1 % of ΔT needs τ_C ≲ 2e-7 s (≈ one dt), while smoothing the burst needs τ_C ~ 1e-4 s
  (ΔT_lag ~ 25 K). The case does not read `tauC`/`CRR` yet.
- Non-reflecting outlet tried (2026-11-14, case only): keys `Non-reflecting outlet` (default `.false.`) and `Outlet relaxation
  coefficient` σ (0.25); ghost = liquid at T_sat and P_out, P_out += ρc·Δu_b − K·dt·(P_out − p_sat) per step, K = σc/L
  (Rudy & Strikwerda 1980, Poinsot & Lele 1992); Stefan monitor column `P outlet`. Compare (temporary): `/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/d9eb685a-ea90-48a3-a744-53d382a17f0e/scratchpad/cmp_outlet.py 15 <labels>`.
  **Result: the outlet is not the cause of the dips.** They last ~0.3 ms; the acoustic round trip 2L/c is 24 µs. They are
  the liquid column's deceleration after the start-up burst: fixed outlet, u_l 1.23 → 0.24 m/s in 0.24 ms, so
  ρ_l L|du/dt| ≈ 960 Pa vs dips −400…−1000 Pa. The partially reflecting outlet adds the inertia of a column of length
  L/σ (P_out ≈ ρ_l(L/σ)du/dt; initialized N10 at 3–5 ms predicted −12.6 Pa, measured −13.3 Pa).
  15 cells, N10: from-scratch runs still nucleate (max mixed cells 10/10/12 at σ = 0.25/1/4 vs 11 fixed; min liquid p
  −1268/−1082/−1000 vs −1088 Pa); `N10rampnr` x_I −0.50 % at 5 ms (fixed −2.0 %), δ² growth 1.014, origin 0.117 ms (0.205),
  but max |x_I err| 0.5–2 ms 47 % (18 %). `N10scratchnr`: x_I +4.6 % (−1.1 %). Initialized `N10nr`: u_l high-frequency noise
  4× lower (rms 0.0012 vs 0.0049 m/s), P_I noise ~same (25 vs 30 Pa), x_I +0.39 % (+0.12 %) from the added inertia.
  Not adopted; `input` unchanged.
- p_cav below p_sat (2026-11-14; `input_nx15_N10pc{1500,3000}`, ramp, Tstol 0.5 K, p_cav = p_sat − 1.5/3 kPa): nothing
  nucleates. The wall liquid heats at p ≥ p_sat (min liquid p − p_sat = −46 Pa), so the wall cell is gated out with the bulk;
  wall heat −94 %. p_cav cannot separate the two: the wall cell is superheated at p_sat (thermal), the bulk is at T_sat
  under tension (−1…−2 kPa ≈ 1–2 K of superheat in N10).
- Tstol 0, p_cav = p_sat − 20 Pa (`input_nx15_N10{ramp,scratch}pc20`): the wall nucleates (0.04 ms) but so does the bulk
  (max 14/13 mixed cells vs 11/11). Ramp: x_I −1.53 % at 5 ms (−2.0 %), growth 0.994, origin 0.129 ms (0.205); step:
  +1.82 % (−1.06 %). Sequence (ramp): the wall cell evaporates while the column accelerates (P_I up to +2.2 kPa, u_l
  1.19 m/s vs exact 0.45 at 0.22 ms); the wall cell runs dry at 0.24 ms (gas 93 % at 0.22 ms), so vapor production drops at
  once while the column still moves at 1.19 m/s, and the whole liquid goes to −0.5…−1 kPa (0.26–0.5 ms) → bulk nucleates.
  A bulk threshold below ~1 kPa (~1 K) cannot avoid it; the wall needs p ≈ p_sat. Same contradiction as above.
- Mesh study for the talk (2026-11-14): 8/16/32/64 cells initialized from the exact solution, original fluid, `conduct_dist`,
  Lx = 1.6 mm (8 cells would reach the last cell before 5 ms at 1.2 mm), `input_nx{8,16,32,64}_ms` (64 cells: 2 ranks, 5.4 min).
  `python plot_mesh_study.py [--no-u] [--height-cm H] [cases]` (droplet_vapor_stag style; default 16/32/64, 8 cells dropped
  at the user's request) → `mesh_study[_no_u][_Hcm].pdf/.png`: δ = x_I − x_w(t), u_l(t) (omitted with `--no-u`), T_v(x − x_w)
  at 5 ms. `--height-cm H`: figure drawn H cm tall, text/lines scale by √(H/9.65), one legend row on top, short labels, no
  time label, wider panel gap, 600 dpi PNG. **Talk figure: `mesh_study_no_u_4cm.pdf`** (9.47 × 4.0 cm, δ and T_v only).
  δ error at 5 ms −3.2/−0.44/+0.15/+0.15 %, mean |δ err| 3–5 ms 1.9/0.12/0.39/0.33 %, mean |u_l err| 3–5 ms 25/7.1/2.2/4.3 %,
  T_v rms 0.11/0.11/0.030/0.038 K. 32 and 64 sit on a floor of ~0.35 % (x_I), above the 0.056 % of 30/60 cells at
  Lx = 1.2 mm; the floor is grid-independent, so it is not the discretization; the longer liquid column is a hypothesis.
- **NEXT (open user choices, 2026-11-14):** (a) non-reflecting outlet — DONE, does not help (bullet above);
  (b) optional `Chemical relaxation time` case key + 15-cell τ_C=1e-6 run to confirm the lag estimate; (c) whether to put
  `Interface distance conduction : .true.` and/or the N10 fluid into `input` (user `input` still has the original fluid, no
  distance key); (d) flagged setup choices: fixed-p outlet, k_l=0, Tctol=1e30, exact u_l kinetic energy in the ghost.
  Not done: rerun of the other stag cases to confirm the new switches (default off) leave them bit-identical; start-up
  overshoot of the initialized runs untraced. Suggested for the conference: initialized runs as the validation
  (`mesh_study_no_u_4cm.pdf`; earlier `stefan_validation_dist.pdf`, `stefan_N10_15.pdf`), from-scratch N10ramp as a
  qualitative demonstration. From-scratch nucleation: no single threshold (Tstol or p_cav) separates the wall cell from the
  bulk (bullets above); proposed, not agreed: a wall-site threshold lower than the bulk one (per-cell threshold field or a
  second relax object for the wall cell; touches shared code). Optional: rerun 16/32/64 at Lx = 1.2 mm to 4.5 ms to recover
  the 0.06 % floor.
- Caveats: interface pressure median −1 Pa, 90 % within ±14 Pa (±0.14 K), isolated −100…−165 Pa samples (likely
  cell-crossing transients); liquid-column deceleration ρ_l L du/dt (≈ 30 Pa at t0, ∝ t^-3/2) is physical but absent from
  the exact solution; u_l oscillates with the interface crossing cells (first-order face weight).

## 14. Dodecane shock tube pTg against the literature (2026-11-14)

**EOS (verified; `input` changed).** Pelanti 2022 Table 4 prints γ rounded (1.206, 1.021); her Fig. 6 was computed with
γ = c_p/c_v of Le Métayer & Saurel 2016 Table III: γ_l = 3055/2532 = 1.2065560821484992, γ_v = 2322/2274 = 1.0211081794195251.
Evidence: her liquid plateau (4.76e5 Pa, 591.5 K) and mixture (3.5e5 Pa, 566 K) lie on that saturation curve (printed γ:
T_sat(4.76e5) = 630.6 K); her unshocked vapor 1041.8 K (c_p/c_v 1041.7, printed 1047.0). R_v ≈ 48 J/kg/K, so 5e-4 in γ_l moves
p_sat by 45 %. `input` lines `Liquid gamma`/`Vapor gamma` now hold the c_p/c_v values (`input_test` unchanged).
Effect at 2000 cells, nucleation off: u_prod 252 → 276 m/s (Pelanti 295), evaporated mass 0.07 → 0.21 kg/m² (0.43).

**References.** Same setup in all three (1 m, x0 0.75, 1e8/1e5 Pa, 500/2 kg/m³, traces 1e-8 or 1e-6, 473 µs), different EOS:
- Saurel et al. 2008: SG Table 2; as printed (q_l = −755e3) there is no saturation crossing, so his run used other values.
  Fig. 10 (raster, digitized): p_liq 1.0e6, u 145/329 m/s, Y_v ≈ 0.86, rarefaction tail 3 cm right of ours. Not reproducible.
- Pelanti & Shyue 2014 / Sirianni & Re 2026: SG with q_l = −775.269e3 (Sirianni Fig. 9, vector-extracted, includes a
  Pelanti-method curve): p_liq 1.2e6 (= p_sat on the liquid isentrope, 1.16e6 at 605.6 K), u 137/312, Y_v 0.65.
  Sirianni: 7-eq Baer–Nunziato, diffuse, Δx = 1 mm, rates "high enough" for instantaneous; finite rates only in the 2D
  droplet case (closures from a given D_p, no validation).
- Pelanti 2022: NASG; mixture zone (Y_v 1–99 %) 30 mm ≈ 60 cells, mostly an equilibrium expansion fan (∝ t), contact smear
  13 cells (10–90 %). Her liquid plateau sits at p_sat because the fan's leading edge is an equilibrium mixture; she does
  not relax the bulk (α 1e-8 < 1e-4).
- Ours at 1000 cells, SG (PS2014 values): rarefaction and plateau match Sirianni with nucleation on; u_prod 287 vs 312;
  nucleation off gives ±1 MPa ringing on the plateau (stiff SG liquid, start-up wave train).

**Front gap is grid-dependent (sharp interface).** Evaporation happens in the single interface cell: evaporated mass
0.51/0.39/0.33/0.28/0.25/0.21 kg/m² at 64…2048 cells (∝ dx^0.22 from 128 up; Pelanti 0.43); u_prod peaks at 256 cells.

**Pressure ringing near the interface (diagnosed, verified at 256 cells with 1 µs output).** One pulse per interface
cell crossing (period dx/u ≈ 16 µs at 256): the cell the interface leaves becomes pure liquid, is stretched by the vapor
velocity jump (div u ≈ 760 1/s, ρc² ≈ 2.9e8 Pa) and cannot evaporate, so PL dips (to 1.06e5) while the next cell holds
p_sat. Grows with dx and with evaporation strength (c_p/c_v EOS ≈ 3× printed). p-relax: none; pT: 5× smaller than pTg.
Ruled out: VFrb 0.49, sliver step (never fires), reset_vf.

**Nucleation.** p_cav = 1e30 seeds every cell with p_l < p_sat (597 mixed cells at 2000), sub-cell seeds are pinned by the
single PLIC plane (§8 item 8), a pocket at x ≈ 0.752 grows to α 0.34 and anchors a 1–2 % vapor zone. Classical-nucleation
estimate (§11) says the bulk should not nucleate (plateau 1.4e5 Pa below p_sat, needs ~1 MPa). Delaying nucleation to
30 µs: the pocket forms anyway. p_cav from the nucleation-off run's liquid pressures (2000 cells): plateau 3.3–3.7e5,
last 2 cm before the interface 2.35–2.93e5. p_cav = 3e5: no bulk seeds, 198 seeds in the last 10 cm, sloped plateau.
**p_cav = 2.6e5 (2000 cells): clean, no seeds, flat metastable plateau 3.4e5, ringing 2.5–3.5× lower than nucleation off,
front as nucleation off (u 276).** Current source reproduces it within nucleation run-to-run scatter (random PLIC normals).

**Mesh study** (fixed 2 mm ramp, c_p/c_v, pTg, p_cav = 25th percentile of the near-interface trough minima for t > 30 µs:
2.4/2.35/2.4/2.5/2.5/2.55e5 at 64/128/256/512/1024/2048): only 2048 is seed-free. On coarser grids the 2 mm ramp is ≲ 1 cell,
start-up and rarefaction-tail tension (down to −1e6 Pa) seeds a pocket at x0 and the plateau (p_liq 4.0–4.3e5).
nx64 energy drift −6.5e-6 (not traced). Plots in `examples/dodecane_shocktube_stag/`: `dodecane_shocktube_pTg_mesh.pdf`,
`dodecane_shocktube_pTg_nx2048.pdf` (Pelanti solid black, NGA2 dashed blue).

**Tried and rejected (scratch only, never in src):** band nucleation next to mixed cells (cascades = global nucleation),
whole-cell relaxation of near-pure cells (no effect), dispersed (algebraic) transport of isolated seeds (removes the pocket
but energy drift 5e-9…4.7e-6 and 3.5× slower at 2000 cells).

**Open.** Clean coarse grids with nucleation need the start-up tension removed (resolved ramp, e.g. 4 cells per grid) or
p_cav below it (= nucleation off). Front gap (u_prod 276 vs 295, plateau 3.4e5 vs 4.75e5) is the single-cell interface
evaporation plus Pelanti's equilibrium-fan plateau; not addressed. Scratch (temporary):
`/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/83ca9182-ff5a-417e-9cfb-68521171087b/scratchpad/` (`runs/mesh`, `style/plot_pelanti_*.py`, `width/`, `sir/`, `saurel/`).

## 15. Water cavitation tube `examples/cav_tube_stag` (2026-11-14/15)

**Target.** Pelanti 2022 Sec. 8.2.1, Fig. 4/5 at t = 3 ms (pTg); secondary Sirianni & Re 2026 Fig. 10 (SG water).
Working order agreed: p → pT → pTg, mesh study last; only pTg done so far.

**User decisions.**
- Start from pure liquid (VF = 1); nucleation creates the vapor. Pelanti's IC (α_v = 1e-2 everywhere, [0,1] m, 5000 cells) is
  diffuse-interface and cannot be mimicked by the sharp solver (user). Consequence (verified): her mixture's frozen Wood speed is
  121 m/s (waves at ±0.36 m by 3 ms), ours is pure liquid at 1569 m/s (4.7 m), so Fig. 4 is a qualitative reference only.
  Her chemical relaxation is evaporation-only (activated when T > T_sat(p)); ours uses `Condensation temperature tolerance` instead.
- Whole-cell relaxation everywhere, no split-remix, no skipped cells, other cases unchanged. Pelanti's `energy_split` closure
  is set in the case `simulation.f90`, not in src. Sliver off via `Sliver fraction : 0`.
- 10.24 m tube + AMR (foextrap ends are not transmissive in `amrmpcompstag`: a 1 m / 2000-cell run blew up at 0.32 ms).

**Solver changes (all opt-in, default off; `dodecane_shocktube_stag` 200-step monitors bit-identical before/after, checked twice).**
- `relax_igmix_max_ent_inst_class.f90`: `relax_near_pure` (pTg: an unseeded near-pure mixed cell is relaxed whole instead of
  returned `RELAX_DEGENERATE` for split-remix). Set by the solver from `relax_whole_cell`.
- `amrmpcompstag_class.f90`: `relax_whole_cell` (every cell through `relax%apply`, max-ent models only, dies otherwise);
  counter `nrelax_fail` (mixed cells not returning `RELAX_OK`, in `get_info` and the case conservation monitor);
  `user_seed_normal` procedure pointer (PLIC normal of a newly nucleated cell from its centre; default random).

**Case** (`examples/cav_tube_stag/`, untracked): `src/simulation.f90` from `column_separation_stag`; pure-liquid init,
face U = ±u0 with 0 at x0 (x0 on a face), `relax_igmix_nasg_max_ent_finite`, tagger = window `Refined window width` around x0
+ gas cells + liquid eligible for nucleation. Keys: `Whole-cell relaxation`, `Seed normal toward expansion` (normal ±x, gas
toward x0), `Finite-rate closure`, `Cavitation pressure threshold`, `Cavitation superheat tolerance`,
`Condensation temperature tolerance`, `Refined window width`, `Regrid nsteps`, `Run label`, `Sliver fraction`.
EOS gammas = c_p/c_v (4285/3610, 1401/955), verified against Pelanti's figure states.
**`Run label` ≤ 11 characters**: longer overflows `filename` (`str_medium` = 64) at `amrviz_class.f90:104` → "End of record".
`plot_pelanti_compare.py --pTg` compares with Fig. 4/5 (vector-extracted from the paper PDF).

**Diagnosis history (near the cavity; window dumps, `tests/window_dump/`).**
- Transport-stage liquid stretch (P_L −1.4 MPa per sub-iteration, removed by relaxation); ¼ρu² → ½ρu² gap at the CTU switch;
  first face crossing at step 1695: faces bounding the pure-vapor cavity keep liquid speed, sweep vapor out, cavity vapor cools,
  faces reverse and overshoot (|U| > 2 m/s).
- Random nucleation normals gave a persistent third interfacial cell in ~50 % of starts → `user_seed_normal` fix (exactly
  2 mixed cells, repeat runs bit-identical, PLIC planes at x0 ± 0.587 µm).
- Variants: VFlo 1e-9, split-remix, shifted domain: no change. Tctol 0: vapor warmer, overshoot stays.
  p_cav 4.6e4 / 1e30: smooth to 0.45 ms but trace vapor (α_v ~1e-6) is nucleated through the whole rarefied liquid (1354 mixed
  cells at 450 µs) and damps the noise; this masks, not fixes. User: p_cav/Tctol to be revisited after the solver fix; they
  will not remove the noise.

**Main finding (verified): the pure-liquid noise is the solver's single-phase acoustics, not cavitation.**
In the cavitation runs the large oscillations sit right behind each rarefaction head (p_cav 0: dip to 35 kPa at 100 µs,
±8 kPa over 0.45–0.62 m at 400 µs), not at the cavity; the centre-probe history delayed by |x−x0|/c does not explain them
(correlation −0.4 at 300 µs). Pure-liquid test (`tests/acoustic/`, run from the case executable with `-i input_*`):
p0 = 5 MPa, u0 = ±0.5 m/s, p_cav 0, everything else as `input`; no gas forms; heads are 0.79 MPa steps, exact plateau 4.2105 MPa.

| Run | Min P behind head (100–400 µs) | Plateau std | Wall time |
|---|---|---|---|
| L0, dx 4 mm (`input_L0dx4`) | 4.004–4.011 MPa (~25 % of jump) | 22–52 kPa, long train filling the plateau | 72 s, 4 ranks |
| L0, dx 0.5 mm (`input_L0dx05`) | 4.019–4.022 MPa (~24 %) | 0.36 kPa at 100 µs, 0 from 200 µs | 6.5 min, 8 ranks |
| AMR 3 levels, window ±0.5 m (`input_AMR`) | as 0.5 mm | identical to 0.5 mm to 300 µs; 18 kPa at 400 µs | >10 min, 8 ranks |

- The dip is a fixed fraction of the jump (non-dissipative scheme on a discontinuity), does not decay (4.022 → 4.020 MPa), and the
  velocity swings to −0.12 m/s (plateau 0). Refinement shortens the train, not the dip. 0.24 × 53 kPa ≈ 13 kPa reproduces the
  35 kPa dip of the cavitation run.
- AMR: after the head and its grid-scale train cross the coarse/fine boundary (0.5 m), the coarse grid cannot carry them;
  noise spreads over 0.37–0.62 m, back into the fine region too.
- No damping in expansion: `get_viscartif` skips div u ≥ 0 (`src/amrbase/amrsgs.f90:247`). Shocks get `Cartif`; gas
  rarefactions spread nonlinearly; a weak liquid rarefaction stays a sharp acoustic step for the whole run.
- Relation to §10: same start-up wave-train family (there 8 % of Δp at an interface, fixed by the IC ramp). Here the step is a
  persistent near-linear acoustic front and the dip is 24 %.

### RESUME HERE (end of 2026-11-16 session) — start the new chat from this block
**State.** The 1 m tube (Pelanti geometry) runs to 3 ms with pTg. Done: `input_small` crash diagnosed, wall liquid band and
non-reflecting ends added (case only, no `src/` change), 3 ms run, Fig. 4 comparison, vapor budget.

**Inputs in `examples/cav_tube_stag/`.**
- `input` (user's working copy) = 1 m, 5000 cells (dx 0.2 mm), x0 0.5, Max time 3e-3, output 1e-4, checkpoint 1e-3, pTg, whole-cell,
  seed normals, p_cav 1e30, Tstol 0, Tctol 0, Max dt 6e-8, `Wall liquid fold : .true.`, `Wall liquid band : 15`,
  `Non-reflecting ends : .true.`, `Run label` empty → output `amrviz/cavtube_stag_relax_pTg` (the 3 ms run below).
- `input_small` = same physics, label `small`; also has the fold/band/non-reflecting keys on (user not yet asked whether to keep).
- `input_base`, `input_amr`, `input_pcav0` unchanged (10.24 m / old variants).

**Crash of `input_small` at 3.206e-4 (verified, instrumented run).** Not band transport: a ghost-state inconsistency. The ends used
VOF `BC_LIQ` (ghost VF = 1) with Q foextrap (ghost Q = the end cell's mixture Q). End cell VF = 1−ε → ghost liquid ρ_L(1−ε) at
unchanged e → P_ghost = P_cell − Kε, K = ρ∂p/∂ρ|_e = (p+γp∞)/(1−bρ) = 2.46e9 Pa → end face accelerates outward → ε grows,
d²ε/dt² = Kε/(ρdx²): discrete growth 1.594/step (dt 6e-8, dx 2e-4). Observed: U(end face) − U_int and ε both ×1.60–1.61/step for
25 steps from head arrival, U to 6.8e7 m/s, donor outside halo. Interior faces stayed at 1.99–2.0; both ends symmetric.
The early 1 m / 2000-cell blow-up of §15 is the same mechanism.

**Fix 1: wall liquid band** (user's choice, from `examples/cavitation`). Case `fold_wall_vapor`, called after every
`apply_relax_splitremix`: in cells within `Wall liquid band` finest cells of a non-periodic end, Q(1)+=Q(2), Q(3)+=Q(4)
(phasic total energies), species zeroed, VF = 1, pure-liquid barycentres/PLIC, then VF/Q average_down + fill. Keys
`Wall liquid fold` (default .false.), `Wall liquid band` (default 4); conservation monitor columns `WallFold n`, `WallFold dm`.
Removes the cause (end cells pure → ghosts consistent). Alone it leaves the end face held near u0 (zero pressure gradient).

**Fix 2: non-reflecting ends.** Key `Non-reflecting ends` (default .false.): U lo/hi_bc in x = ext_dir, callback `cavtube_bc`
sets the end face and its ghosts to U_b = ±[u0 + (P_end − p0)/(ρ0c0)] (outgoing characteristic of linear acoustics in the
initial liquid, ρ0c0 = 1.57e6). `get_end_pressure` = mean P of the end cells on the finest level holding them, called at init
(also after restart) and after every `get_primitive` (U_b uses the previous sub-iterate's P). After the heads pass, U_b = 1.967 m/s.

**Short-tube tests** (0.2 m, 1000 cells, x0 0.1, to 1.5e-4; heads reach the ends at 6.37e-5; 4 ranks, 1–3 min each):

| Run | Result |
|---|---|
| fold off | dies at 6.556e-5, same growth |
| fold on (band 15) | runs; interior P = p_sat, U 1.967; band rings −9..97 kPa, U 1.97–2.03; band-edge 1−VF 1e-2 at 1.4e-4 (≈2 µm, predicted 0.033 m/s·76 µs = 2.5 µm) |
| fold + non-reflecting | runs; band P = 48.3 kPa flat, U 1.967; band-edge 1−VF 2e-5; folded mass 3.8e-16 kg |

Viz copied to `amrviz/cavtube_stag_relax_pTg_{foldoff,foldon,nrends}` (each with `input_used`).

**3 ms run (user, `input`, 8 ranks).** dt 6e-8 throughout, 0 unrelaxed cells; ends at 1.967 m/s after 0.319 ms, P 47.2–48.3 kPa;
`WallFold dm` 3.1e-16 kg at 3 ms, linear. Cavity: 70 cells with α_v > 0.5 (4 exactly pure, hence the low "Gas cells" probe);
trace vapor elsewhere 0.0024 mm. Centre P 47.3 kPa: the liquid next to the cavity is cooled by evaporation to 352.4 K, p_sat(352.4 K) ≈ 47.2 kPa.

**Fig. 4** (`cav_tube_stag_pTg_nr_fig4.pdf`, also `_fig5`): qualitative only. Ours: waves left at 0.319 ms, p = p_sat everywhere,
u = ±1.967, sharp cavity at 0.5. Pelanti: waves inside |x−0.5| ≤ 0.33 m, α_v peak ≈ 0.27 spread over ≈ ±0.1 m.

**Why the profiles differ (verified numbers): her initial 1 % vapor, not the solver.** Wood: κ_mix = Σα_kκ_k, ρ_mix ≈ ρ_l, c² = 1/(ρκ).
At (1e5 Pa, 353 K) κ_v = 1/(γp) = 6.8e-6 /Pa is 17 000× κ_l = 4.1e-10 /Pa, so the vapor term dominates once α_v > κ_l/κ_v ≈ 6e-5.

| α_v | Wood (p-eq.) | pT-eq. (no phase change) |
|---|---|---|
| 1e-8 | 1568.7 m/s | 1568.6 m/s |
| 1e-6 | 1555.8 m/s | 1549.9 m/s |
| 1e-2 | 121.4 m/s | 100.3 m/s |

Her Fig. 4 wave: 1 % of the drop at x = 0.834 m (111 m/s), 99 % at 0.634 m (45 m/s, the fan spreads because c depends strongly on p).
Shock tube (§14): traces 1e-8/1e-6 ≪ 6e-5, so her mixture there behaves as the pure phases we start from, hence the match.

**Vapor budget at 3 ms per unit area** (`vapor_budget_3ms.pdf`; NGA2 from the 3 ms plotfile, ρ_v = ρ_G Y_v; Pelanti from her IC,
undisturbed ends, and digitized Fig. 4 α_v(x), p(x) with ρ_v = p/(R_vT0), R_v = 446.0, T = 353 K assumed):

| | NGA2 | Pelanti |
|---|---|---|
| Volume initial / at 3 ms / out / generated / evaporated [mm] | 0 / 11.808 / 0 / 11.808 / 11.808 | 10.000 / 21.892 / 0.120 / 12.012 / 7.58 |
| Mass initial / at 3 ms / out / generated = evaporated [g/m²] | 0 / 3.551 / 0 / 3.551 | 6.352 / 8.602 / 0.076 / 2.326 |

- Volume kinematics (fixed domain: vapor grows by the liquid volume leaving, minus liquid expansion, plus evaporated liquid volume).
  Ours: 2(u0 − ΔU)t, ΔU = (p0 − p_sat)/(ρ0c0) = 0.03295 m/s, = 11.802 (+0.004 evaporated liquid) vs 11.808. Before the heads reach
  the ends the liquid between them expands at 2ΔU; after, the ends slow by ΔU: same rate. Hers: 2u0(1−α0)t = 11.880 vs 11.892.
  The volume match is kinematic and does not test the relaxation; the evaporated mass does (ours +53 %).
- Her 7.58 mm evaporated volume assumes the evaporated mass sits at ρ_v(p_sat) (evaporation only where p ≤ p_sat); the remaining
  4.43 mm of her generated volume is her initial vapor expanding.
- **Corrections:** the 2026-11-15 note below ("~20.7 of her 21.89 mm" from initial vapor) assumed all her vapor at p_sat; wrong.
  The "11.82 mm from end velocities" given in chat omitted the liquid expansion behind the heads.

**p_cav (answered, not swept).** Nucleation needs p_vsat(T_l) > p_l − Pjump and p_l ≤ p_cav (`relax_igmix_max_ent_inst_class.f90:807`).
p_cav 1e30 with Tstol 0 = Pelanti's activation (T_l > T_sat(p)); finite p_cav < p_sat only delays nucleation and brings back the
pure-liquid head dip (p_cav 0). Recommended no sweep; if wanted, short tube to 3e-4 with 1e30 vs 45/40/30/0 kPa.

**NEXT, in order:**
1. Ask the user whether `input_small` keeps the fold/non-reflecting keys.
2. p and pT runs on the 1 m tube (agreed order p → pT → pTg, only pTg done), then the mesh study.
3. Open: the head dip (option A below); hypothesis that it alone creates the trace vapor behind the heads (hidden at p_cav 1e30).

**Code state.** Case `simulation.f90` only: `fold_wall_vapor`, `get_fold_census`, `get_end_pressure`, `cavtube_bc`, keys above.
Earlier: `interp_rhoe` (amrmpcompstag, opt-in), `Velocity ramp width`, viscosities after `amr%regrid`.
Scratch (temporary, session 28201e64): `bc_diag/` (instrumented build, `bcdump_00[45]`), `fold_test/{off,on,nr}` (short-tube
inputs, `prof.py`), `budget/make_budget2.py` (budget PDF), `vapor_budget_1m.py` (`tests/vapor_budget.py` pointed at the 1 m run).

### Session end 2026-11-15 (history)
**Inputs in `examples/cav_tube_stag/`** (all pTg, whole-cell, seed normals, p_cav 1e30, Tstol 0, Tctol 0, Max dt 6e-8, no ramp, no interp_rhoe):
- `input_base` = **agreed baseline**: L0, 51200 cells over 10.24 m (dx 0.2 mm = Pelanti's 5000 cells / 1 m), x0 5.12, to 1e-4.
- `input_small` = Pelanti geometry [0,1] m, x0 0.5, 5000 cells, Max time 3e-3, output 1e-4. Smooth until the heads reach the ends
  (0.5 m / 1568.8 m/s = 3.19e-4 s); dies at t = 3.206e-4 with `donor outside halo` in `tet2flux_plic` (`amrmpcompstag_class.f90:2571`).
- `input_pcav0` = `input_small` with p_cav 0, to 1e-4 (user's run, output since overwritten). `input_amr` = AMR version (dropped).
- `input` is the user's working copy (currently L0 51200, label `amr`). Never edit it for tests; `-i` paths cannot contain `/`
  (run from the folder holding the input).

**Agreed working rules (user, 2026-11-15):** one change per run; keep the finest dx = 0.2 mm in every comparison; AMR is not
pursued for this case (bug fixed, see below; cost equals L0 because trace vapor refines everything behind the heads).

**Findings this session (details in the bullets below):** the old extreme noise was p_cav = 0 (pure liquid shows the ~24 % head dip);
p_cav 1e30 hides it (trace vapor pinned at p_sat). Ramp (C) and `interp_rhoe` (D) change nothing. AMR dt bug fixed in the case.
Pelanti rounds γ (Table 3: 1.187/1.467); we use exact c_p/c_v; p_sat(353 K) 48309 vs 48437 Pa (0.26 %), no change needed.
**Vapor budget (user: "insightful", keep):** vapor volume per area added = 2·u0·t in both (Pelanti 3 ms: 11.89 mm vs 12.00; ours
0.1 ms: 0.394 vs 0.400 mm). Pelanti's 1 % initial vapor expanding 1e5 Pa → p_sat (ρ_v 0.61 → 0.30) gives ~20.7 of her 21.89 mm [wrong, corrected 2026-11-16: 4.43 mm of her 12.01 mm generated],
spread over ±0.36 m; ours must all evaporate into one cavity (α_v = 1, ~60 cells at 3 ms). Difference = initial condition, not solver.

**NEXT, in order:**
1. **2.B transmissive ends on the 1 m tube.** Diagnose first: run `input_small` to the crash (~5 min, 8 ranks) with a dump of the
   last ~20 steps near x = 1 m (face U, P, VF, band flag, donor indices i0) to tell BC (P/U foextrap at the ends, case
   `simulation.f90:487–492`) from band transport at the boundary (trace-vapor cells reach the end with the head). Then propose a
   transmissive outflow with evidence, opt-in, before implementing. Goal: `input_small` to 3 ms (~50 min est., 8 ranks).
   - **Diagnosed 2026-11-15 (verified)**: not band transport, a ghost-state inconsistency. Ends use VOF `BC_LIQ` (ghost VF = 1)
     but Q foextrap (ghost Q = end cell's mixture Q). With end cell VF = 1−ε the ghost liquid gets ρ_L(1−ε) at unchanged e, so
     P_ghost = P_cell − Kε, K = ρ ∂p/∂ρ|_e = (p+γp∞)/(1−bρ) = 2.46e9 Pa. Boundary face accelerates outward, end cell expands,
     ε grows: d²ε/dt² = Kε/(ρdx²); discrete growth 1.594/step at dt 6e-8, dx 2e-4. Observed (instrumented run): U(end face) − U_int
     and ε both ×1.60–1.61 per step for 25 steps from head arrival (3.19e-4), U to 6.8e7 m/s, donor 6493 → die. Interior faces
     stay at 1.99–2.0; both ends symmetric. The 2000-cell blow-up of the early §15 runs is the same mechanism.
     Build/dumps: session scratch `bc_diag/` (shadow `amrmpcompstag_class.f90`, `bcdump_00[45]`, `run.log`).
   - Even with consistent ghosts, foextrap P+U gives the end face zero pressure gradient: U_b stays u0 (velocity end), so the head
     reflects as a second tension wave (derived, not run). Proposal (case-only, opt-in): (1) `user_vofbc` zero-gradient VOF
     ghosts (VF, translated barycentres/PLIC); (2) ext_dir U with characteristic BC U_b = ±[u0 + (P_end − p0)/(ρ0c0)].
   - **User chose the `cavitation` near-wall band instead of (1) (done 2026-11-15)**: case `fold_wall_vapor` after every relaxation,
     keys `Wall liquid fold`/`Wall liquid band` (default off/4), monitor columns `WallFold n/dm`; `input`, `input_small` set to on/15.
     Short-tube test (0.2 m, 1000 cells, x0 0.1, to 1.5e-4, scratch `fold_test/`): off dies at 6.556e-5 (same growth), on runs
     through, dt 6e-8, interior P = p_sat flat, U 1.967. Left: band-edge pocket grows as predicted (1−VF 1e-2 at 1.4e-4, ≈2 µm vs
     0.033 m/s·76 µs = 2.5 µm); the pure-liquid band rings between −9 and 97 kPa (U 1.97–2.03). Both are the u0-held end face;
     next per user: non-reflecting ends.
2. **Fig. 4 comparison + integrated values.** `plot_pelanti_compare.py --pTg --case amrviz/cavtube_stag_relax_pTg_small --x0 0.5
   --out cav_tube_stag_pTg_small` (all panels now linear; it also writes a fig5 the user did not ask for). Add the integrated
   comparison: ∫α_v dx and vapor mass per area vs t against Pelanti's 3 ms values (logic in `tests/vapor_budget.py`; it
   reads Pelanti's curve through the script's own extraction; case path inside is hard-coded).
3. Open: the head dip itself (option A below); hypothesis that it alone creates the trace vapor behind the heads.

**Code state:** `amrmpcompstag`: `interp_rhoe` + RHOIL/RHOIG (opt-in, default off, bit-identical off). Case `simulation.f90`:
keys `Interpolate phasic rhoe`, `Velocity ramp width`; viscosities recomputed after `amr%regrid`. Analysis scripts:
`tests/noise_t.py` (P/U/VF noise behind the heads at 50/100 µs), `tests/vapor_budget.py`.

### NEXT (earlier 2026-11-15, history): fix the liquid acoustic wave train
Use `tests/acoustic/` as the unit test (goal: no dip behind the head, plateau std → 0 at 4 mm and 0.5 mm, AMR equal to L0
0.5 mm after the C/F crossing), then rerun the cavitation case (p_cav 0, seed normals) to 0.45 ms with `Refined window width : 0.1`.
Every option as an opt-in type field + case key; nothing changes for other examples.
- **A. Artificial bulk viscosity in expansion.** Optional argument to `get_viscartif` that drops the compression-only gate.
  Caution: §10 already tried "AV switch outside compression" on the shock tube and it was worse (AV at the interface feeds the
  wave). Retest on the interface-free acoustic test; if it helps, restrict it to pure cells (e.g. VF > VFhi or < VFlo).
- **B. Keep the wave-carrying region refined** (tag on |∇p| or a wider window). Removes the AMR part only.
- **C. Velocity ramp in the IC** (analogue of §10 `Interface ramp width`). Removes the t = 0 step only; steps launched later
  by the cavity remain.
  - **Implemented 2026-11-15** (case only): `Velocity ramp width` (finest-level cells, default 0), U = u0·tanh((x_f−x0)/(w·dx_f)).
    Test input `tests/acoustic/input_L0dx4_smooth` (L0 dx 4 mm, w = 4, `interp_rhoe` on); user runs it.
- **L0 vs AMR check (2026-11-15, p0 1e5, u0 2, p_cav 1e30, Tctol 0).** User's L0 runs (`l0`, `l0rint`, `l0sm`, `l0smrint`) are dx 4 mm:
  every cell behind the head is a smooth trace mixture (1−VF ~1e-7), P = p_sat 48.30 kPa exactly; ramp/rhoe change nothing.
  L0 at dx 0.5 mm (Base nx 20480) is bit-identical (P, U, VF, |x|<0.9 m) to AMR `pcvTc0` at 150 and 300 µs: the grid-scale
  1−VF noise (1e-12..1e-5) is the 0.5 mm resolution, not AMR. P stays flat at p_sat through 300 µs in both. AMR P noise appears only
  at 450 µs (after the heads leave the ±0.5 m window); L0 0.5 mm to 450 µs (~13 min, 8 ranks) not yet run.
  (Those L0 runs were 4 mm by my error: Max level 0 without raising Base nx. Baseline now = Pelanti dx 0.2 mm.)
- **Baseline at Pelanti's dx (2026-11-15, user runs, to 100 µs, Max dt 6e-8, p_cav 1e30, Tctol 0).** `base` = L0 51200 cells;
  `amr` = Base nx 6400, 3 levels, window 0.02 m. Behind the heads: base P = 48.30 kPa flat (1378 mixed, 14 pure-liquid cells);
  amr 48.30–49.33 kPa, HP-rms 0.12 kPa, 663 pure-liquid cells. Old variant p_cav 0 (0.5 mm AMR, Tctol 50): no mixed cells,
  P 36.5–62.5 kPa (HP-rms 3.9 kPa); same run with p_cav 1e30: 48.30–49.56 kPa. **The earlier extreme noise is p_cav = 0**: pure liquid
  carries the head as an acoustic step with the ~24 % dip (0.24 × 51.7 kPa ≈ 12 kPa → 36 kPa, matches). With p_cav 1e30 the dip
  nucleates trace vapor and pTg pins P at p_sat: the dip is hidden, not removed. Exact plateau is p_sat, so the trace nucleation
  behind the heads is itself produced by the dip (hypothesis: a dip-free scheme would leave only the cavity cells mixed).
- **AMR dt bug (found in `amr` monitor/cfl):** every step right after a regrid (n = 10k+1, 153 times) reports CFLv_x up to 2.7e6,
  and `adjust_dt` cuts dt to ~1e-14 s for that step (then 4.2e-8, 5.5e-8, ...). `get_cfl` runs before `get_viscosities`/
  `add_viscartif`, and `on_remake` rebuilds visc/beta with `reset_level` (new multifab, no values): `get_cfl` reads uninitialized
  memory on the regridded level. Not fixed yet (options: setval 0 after reset_level, or compute viscosities before get_cfl).
  Verified (420-step AMR tests, input_amr): p_cav 1e30 → grid changes at 19 regrids, a spike on the step after each change;
  p_cav 0 → grid never changes, no spike. Trigger = trace vapor growing the fine region; defect = case step order
  (`amrcomp_impact_stag` recomputes viscosities right after `amr%regrid` and is not affected; other stag cases are L0).
  **FIXED** in the case: `get_viscosities` + `add_viscartif` right after `amr%regrid`. `input_amr` rerun to 100 µs: 0 spikes, dt 6e-8
  throughout. The amr liquid noise remains (519–586 pure-liquid cells, P to 51 kPa): it starts at the heads by 10 µs because the
  fine region (tagged by the trace vapor behind the head) ends only 2–5 mm ahead of it, so the head rides the C/F boundary.
  With `Refined window width : 0.4` (heads inside the fine level) amr = base bit-identical at 10/50 µs, |ΔP| 7e-3 Pa at 100 µs.
  User decision: AMR not pursued for this case (no cost gain: trace vapor refines everything behind the heads). Next: 2.B (BC).
- **D. Port `interp_rhoe`** (user request) from `~/Downloads/amrmpcomp_class.f90` (a newer staggered solver, module
  `amrmpcomp_class`, same structure as ours; ~1100 diff lines vs `amrmpcompstag`, port only this feature):
  - Field `interp_rhoe` (default .false.) at line 104; `type(amrdata) :: RHOIL,RHOIG` (line 74), initialized with
    ng = `nover_old` (398–399), finalize (477), setval/clear_level/reset_level (517/585/611).
  - Midpoint block (847–862): RHOIL/RHOIG = `midval` of old/new `get_rhoe_from_p_rho(p,rho)` per phase.
  - Bulk face fluxes (1756/1773 x, 1802/1819 y, 1848/1865 z): Q(3)/Q(4) flux = `weno_flux(U, RHOI(i-2:i+1))` instead of
    U·rhoe(WENO p, WENO rho) through the EOS; `weno_flux` defined at 2041–2050 (`weno_weight` 2165).
  - Ours: EOS-at-WENO-(p,ρ) flux at `amrmpcompstag_class.f90` ~1888–1953, midpoint block ~895–930. Ours passes species
    compositions (`yLp/yLm`, `liq_y/gas_y`); the Downloads file uses y = [1], so the port must use the midpoint composition.
  - Rationale to test: with a stiff liquid, a ρe inconsistent with the reconstructed ρ gives large pressure errors; check
    whether it changes the acoustic dip at all (the acoustic test has no species, no interface).
  - **DONE 2026-11-15**: ported as `interp_rhoe` (default off), case key `Interpolate phasic rhoe`; old/new ρe use their own
    composition (`yLo`/`yLn`). Off: L0dx4 plotfiles bit-identical to the baseline. On (`tests/acoustic/input_*_irhoe`): L0dx4
    max|ΔP| = 0.02 Pa, |ΔU| 1e-8 m/s, all dip/plateau numbers unchanged, same wall time. The convective energy flux is
    O(Mach ≈ 3e-4) here; D cannot affect the dip. L0dx05/AMR not run. Next: A.

**Scratch** (temporary, may disappear): `/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/bd87efdc-59d0-43ef-8ddf-b38ad98de224/scratchpad/`
(`diag/` instrumented build + `run0/window.csv`, `variants/*`, `acoustic/amrviz`). Case-folder copies: `tests/acoustic/`
(inputs, `plot_acoustic.py`, `acoustic_all.png`), `tests/window_dump/` (instrumented driver
`simulation_window_dump.f90`, pre-seed-normal version; `plot_window.py`; `input_run0`), `tests/{liquid_noise,head_zoom,acoustic_check}.py`
+ PNGs. Case PDFs: `window_3389_3390.pdf`, `first_instances.pdf`, `variants_compare.pdf`, `pcav_smooth.pdf`.
