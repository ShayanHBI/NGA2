# drop_vap_stag: drop-evaporation validation of `amrmpcompstag`, handoff

Updated 2026-12-11, end of session 6. The case lives in **one example, `examples/drop_vap_stag`** (session 6 merged
`droplet_vapor_stag` and `drp_b16_l1` into it; older sections below use the old folder names). **Part I** is the current
task: drop in air after Pathak & Raessi (PR) Sec. 4.1, now as a fictitious fast fluid (I.11). **Part II** is the earlier,
parked work on PR Sec. 4.3 (drop in its own vapor). Start with I.0.

# Part I: water drop in air (PR Sec. 4.1 / Tanguy 2007 Sec. 4.1)

## I.0 Start here (fresh session)

**State at the end of session 6:** the fictitious fast drop (I.11.3) runs from the reference solution at t0 = 2 µs
(I.11.6). The full 24 + 2 run (old impulsive start) matches the model (I.11.5). The user is running **32 + 3** with the
current `input` (estimated ≈ 20 h on 16 Mac Studio ranks, I.11.7). Next: I.11.8.

1. Read the repo `CLAUDE.md` (auto-loaded), then I.11 (session 6). I.2–I.10 are background (the PR 573 K design and the
   16 + 1 run); Part II is background only.
2. Run `git status`:
   - session 6 moves are staged (`git mv` of `droplet_vapor_stag` to `drop_vap_stag`, `drp_b16_l1` content moved in, old
     inputs removed); `input`, `plot_fields.py`, `plot_validation.py` are untracked; `src/simulation.f90`,
     `radial_model.py`, `water_model.py` are modified on top of the staged moves;
   - no commits unless the user asks.
3. Activate Python first: `source ~/venv/combustion/bin/activate`.
4. The Mac Studio outputs come back by copy (the user copies them into a separate folder; `ssh macstudio` needs a
   password). Ask the user where they are before post-processing.
5. The only input is `input` (32 + 3 fast case). Other variants come from copies of it with changed keys (I.11.2).

## I.1 Decisions made by the user (session 4)

- **Case:** switch from PR Sec. 4.3 to the water drop in air of PR Sec. 4.1, which is taken from Tanguy et al. 2007 Sec. 4.1.
- **Geometry:** 3D, one eighth of the domain (octant, three symmetry planes).
- **AMR:** the user asked for base 32 with 2 levels of refinement. That costs weeks (I.3.5). Confirm before building (I.7).
- **Density ratio:** X = ρ_l/ρ_g = 25 (reference 816). All other dimensionless groups match the reference (I.3).
- **Time stepping:** unchanged (explicit 3-sub-iteration midpoint). Speed comes from the parameters only.
- **dt rule (all future runs):** CFLa < 0.5 and CFLv below its stability limit for the dimensionality: CFLv ≤ 1 in 2D,
  ≤ 2/3 in 3D (derived in I.3.4, not yet tested). `Max CFL` caps the maximum of all CFLs, so set `Max dt` and choose the
  fluid so that diffusion, not acoustics, sets dt. Keep a margin: CFLv rose 25 % above its nominal value in the Sec. 4.3
  runs because of vapor-density dips (II.8b).
- **Gas species diffusion:** add it to `amrmpcompstag`. The user's instruction: *liquid–gas interfacial diffusion is not done
  in the transport step; relaxation takes care of it implicitly.* So the transport step diffuses species only within the
  gas (I.4).
- **Naming:** short names (`PR` = Pathak & Raessi, `drp` = droplet). Keep input names, run labels and folders short.

**Session 5 decisions (user):**
- Species diffusion fixed **in the stag solver only**: the `amrmpcomp_class.f90` units error (I.4) stays; the user does not
  care about the old amrmpcomp cases.
- Mixed-cell species weights: same as heat (`cond_weight`, with the `conduct_dist` weight); no `dist_share` for species.
- Grid base 16 + 1, case folder `examples/drp_b16_l1`, gas at 573 K (373 K only if the drop breaks up).
- Final `input`: real viscosities (μ_l = 1.137e-3, μ_g = 1.78e-5), cavitation off (`Cavitation pressure threshold :
  -1e30`), condensation off (`Condensation temperature tolerance : 1e30`), `Max dt : 3.55e-7`. Full run on the Mac Studio.

## I.2 Reference problem and reference model

**Problem** (Tanguy 2007 Table 1; PR Table 1 and Sec. 4.1):
- static spherical water drop, R0 = 150 µm (d0 = 300 µm), initial temperature T_d0 = 353 K;
- air at T_e = 573 K (or 373 K), p = 1 atm, Y_e = 0; initially uniform gas; PR: spherical domain d_e = 4 d0 (r_e = 4 R0),
  Dirichlet T_e, Y_e at r_e;
- gas: ρ_g = 1.226, k_g = 0.046, c_pg = 1000 (one value for the mixture), M = 29; D = 2e-5 m²/s;
- liquid: ρ_l = 1000, k_l = 0.6, c_pl = 4180, M = 18, h_lg = 2.3e6 J/kg;
- saturation: XSteam (IAPWS-IF97) p_sat(T), Raoult: X_v = p_sat/p, Y = X_v M_v/(X_v M_v + (1−X_v) M_a);
- PR model assumptions: incompressible, constant properties and densities, no pressure jump (σ and viscosity neglected).
- PR's figures: Fig. 4 (T_Γ, 373 K), Fig. 8 ((d/d0)², 373 K, to 5.5 s), Fig. 9a/b (T_Γ and (d/d0)², 573 K, to 1.85 s).
  Tanguy (2D axisymmetric, box 4R × 8R, grids 64×128 and 128×256) stops at d/d0 = 0.5.
- PDFs: PR in Zotero `IJ522HKF` (`~/Zotero/storage/DEPRYWNB/...`); Tanguy 2007 in `~/Zotero/storage/MLBMY77F/`.

**Reference model `water_model.py`** (written session 4; verified):
- PR eqs. (15)–(19) for the sphere (`m=2`) and App. A for the circle (`m=1`), liquid conduction, Y_Γ = Y_sat(T_Γ) with
  IF97 (checked: 101417.98 Pa at 373.15 K, 47414.7 Pa at 353.15 K). Departure: uniform ζ grids, not PR's adaptive grid.
- Dimensionless form: r/R0, t·α_g/R0², θ = (T − T_d0)/(T_e − T_d0). Interface: T_Γ from the heat balance (19) by
  `brentq` at each RHS call; dR/dt = Y_r/((1−Y_Γ) Le X) in scaled units.
- API: `Case(Te=..,rho_l=..,m=..)` holds the data and the groups; `Model(case,Nl,Ng).solve(t_end,nout,d2_stop)` gives `.t`,
  `.R` (R/R0), `.TG`, `.YG`, and `.y` (θ_l, θ_g, Y on the ζ grids, then R).
- **Verified** against PR by overlaying the model on 200-dpi renders of page 7 (`water_model_check.png`, all transient
  dots matched):
  - Fig. 9a frame (954,1175)–(1541,1516) px, axes t 0–2 s, T_Γ 335–350 K (ticks: 348 K at y=1221, 336 K at y=1493);
  - Fig. 9b (951,1609)–(1538,1950), t 0–2 s, (d/d0)² 0–1; Fig. 8 (204,1630)–(794,1973), t 0–6 s.
  - Numbers: 573 K: T_Γ plateau 337.87 K (paper ≈ 338), (d/d0)² = 0.089 at 1.85 s; 373 K: (d/d0)² = 0.250 at 5.49 s,
    T_Γ plateau 313.31 K.
- **Still to add (I.6):** a table writer for the outer boundary (T and Y vs r and t, plus R(t)), and the scaled run.
  Done in session 5 in the case copy `examples/drp_b16_l1/water_model.py` (I.10.2).

## I.3 Parameter design: match the groups that set the evaporation, change the rest

### I.3.1 Groups (derived from the dimensionless model)
Matched exactly: k_l/k_g = 13.04, c_pl/c_pg = 4.18, Le = α_g/D = 1.876, Ja = c_pg(T_e − T_d0)/h_lg (0.0957 at 573 K),
the Y_sat(T) curve, M_v/M_a = 18/29, r_e/R0 = 4, Y_e = 0. Changed: **X = ρ_l/ρ_g = 25**.

Why X can drop (derived): the liquid heating time and the drop life both scale with ρ_l, and the liquid Fourier number
over the life, k_l/(2 c_pl ρ_g D ln(1+B)), does not contain ρ_l. X only sets how fast the gas becomes quasi-steady
relative to the life (and the receding-surface term). The step count is proportional to X (N ∝ Fo_g ∝ X).

**Verified with the model** (573 K, time rescaled by X/816, compared with X = 816):

| X | life, sphere | max \|Δ(d/d0)²\|, sphere | T_Γ after the first 5 %, sphere | life, circle |
|---|---|---|---|---|
| 50 | −0.07 % | 0.005 | 0.15 K | −0.21 % |
| **25** | **−0.17 %** | **0.009** | **0.43 K** | −0.46 % |
| 10 | −0.56 % | 0.019 | 1.35 K | — |
| 2 | −4.3 % | 0.078 | 2.8 K | — |

The early T_Γ transient (first few % of the life) differs by a few K at X = 25. The NGA2 run must therefore be compared
with the model **at X = 25**, not with the paper's curves.

### I.3.2 Free choices (absent from the incompressible, constant-property reference)
- **Energy scale s:** multiply c_pg, c_pl, h_lg, k_g, k_l, R_v, R_a by s. This keeps α, D, Ja, Le and the time scales, and
  lowers the sound speeds as √s (pressure ∝ s). Use it to put the sound speeds just below the CFLa limit, so that heat
  diffusion sets dt.
- **Temperature shift S = +700 K:** T_model = T_real + 700 K, differences unchanged. The Clapeyron slope is matched at
  T_Γ: R_v = h_lg/(slope · T_mΓ²), with slope = d ln p_IF97/dT = 0.04481 1/K at 338 K. This makes γ_a ≈ 1.03 and
  γ_v ≈ 1.05 (fewer CFLv steps, since CFLv uses k/(ρ c_v) = γα) and keeps CS·ln T = −465 below the `get_pvsat` T**CS
  overflow (≈ 700).
- **Constant ρD and constant k in the gas:** then the quasi-steady solution does not depend on ρ_g(T) (classical result);
  the ±10 % ρ_g variation across the gas (1038–1273 K model) only affects transients. Input ρD = 1.226·2e-5 =
  2.452e-5 kg/(m·s) (not scaled by s).
- **Mach:** at the T_Γ plateau u_g ≈ 0.033 m/s, so Ma ≈ 0.003–0.005. In the first steps after the uniform start the
  resolved flux gives Ma ≈ 0.1 (estimate). Fallback: start from the model state at a small t0.
- **Thermal contraction of the SG liquid** (ρ_l ∝ (p+p∞)/T, about 1.4 % over 15 K): compare (d/d0)² from the **liquid
  mass** (mass-based diameter), which is exact for PR's constant ρ_l.
- **No break-up drivers:** the liquid is subcooled (flash at 353 K would need a 53 % pressure drop); Y_Γ ∝ 1/p reacts
  1:1 to pressure noise (no amplification); Mach small. σ = 0 as in PR (any σ must keep 2σ/R ≪ p_amb, which is tens of Pa
  here).
- Viscosity: real μ_g = 1.78e-5, μ_l = 1.137e-3 keep the Prandtl numbers (μ c_p/k is s-independent) and damp acoustics;
  the viscous CFL is below the heat CFL. Optional.

### I.3.3 Fluid (design formulas; final constants come from the fit tool, I.5)
With S = 700 K, T_film,m = 455.5 + 700 = 1155.5 K, T_mΓ = 1038 K, T_l = 1053 K:
- R_v = 47.6 s, R_a = R_v·18/29 = 29.6 s, c_pv = c_pa = 1000 s → γ_v = 1.050, γ_a = 1.030;
- s from the air sound speed: c_g² = γ_a R_a T_film,m, i.e. s = c_g²/35230;
- p_amb = ρ_g R_a T_film,m with ρ_g = 1.226;
- liquid SG: ρ_l = X ρ_g = 30.65, c_pl = 4180 s, c_l = 1.5 c_g, γ_l = 1 + c_l²/(c_pl T_l), p∞ = ρ_l c_l²/γ_l − p_amb;
  R_l/R_v = 1.55 > 1 (needed by `get_psat`);
- q_l − q_v and q'_v − q'_l: least squares of the solver's ln p_v,sat = AS + BS/T + CS ln T + DS ln(p_amb + p∞)
  (`relax_igmix_sg%get_pvsat`, liquid at p_amb) to ln(p_amb·p_IF97(T − 700)/101325) over T − 700 ∈ [334, 353] K.
  Python prototype: max error 0.43 % in p_sat (X = 50 run; DS and the fit do not depend on X beyond p∞).
- k_g = 0.046 s, k_l = 0.6 s, ρD = 2.452e-5.
- Example (2D design, X = 50, c_g = 10 m/s): s = 2.84e-3, p_amb = 119 Pa, p∞ = 1.34e4 Pa, γ_l = 1.018.
- **Session 5 departures** (built into `fluid_fit`, I.10.2): R_a = R_v·M_v/M_a with the solver's M_v = 0.0180153,
  M_a = 0.02897; h_lg is exact at the plateau T_Γ (Kirchhoff gives −2.1 % at 353 K); saturation fit max error 1.2 %.
  Energy reference **q_l = 0, q_v = (c_pl − c_pv)·T_film,m + s·h_lg** (only q_v − q_l matters): q_v = 0 made e_l < 0, the
  solver then set PL = 0 and the run blew up (verified).

### I.3.4 Time step (derived)
- CFLv = 4α dt/dx² per direction (`get_cfl`). For the 3-sub-iteration midpoint, one decay mode is multiplied by
  g(z) = 1 − z + z²/2 − z³/4, stable for z ≤ 2. The 5-point/7-point Laplacian has λ_max = 4·ndim·α/dx², so
  CFLv ≤ 2/ndim: 1 in 2D, 2/3 in 3D. Acoustic part (imaginary axis): stable up to 2. Near the interface the `conduct_dist`
  weight (≤ 2 on one face) lowers a Gershgorin bound to about 0.8 in 2D. **Not tested in a run yet.**
- Steps (diffusion-limited): N = (4/CFLv)·γ·Fo_g·(R0/dx_f)², Fo_g = α_g t_end/R0². AMR saves cells, not steps (one dt for
  all levels).
- CFLa < 0.5 requires c_max ≤ 0.5·dx_f/dt.

### I.3.5 Cost for the 3D octant (573 K, X = 25, CFLv = 0.6, to (d/d0)² = 0.25)
The octant cube must be inscribed in the r_e = 4R0 sphere (corner at r_e, faces get model values, as in Part II): side
L = 4R0/√3 = 346.4 µm = 2.31 R0.

| grid | R0/dx_f | dt | c_max (CFLa<0.5) | steps | cells (estimate) | wall time (estimate, 8 ranks) |
|---|---|---|---|---|---|---|
| base 32 + 2 (user's request) | 55.4 | 2.8e-8 s | 49 m/s | 1.6e6 | ~130k | weeks |
| base 16 + 2 / 32 + 1 | 27.7 | 1.1e-7 s | 24 m/s | 4.1e5 | ~30k / ~60k | ~2 days |
| base 16 + 1 | 13.9 | 4.5e-7 s | 12 m/s | 1.0e5 | ~10k | ~3 h |

To (d/d0)² = 0.5 the steps are about 0.62×. Reference resolutions: Tanguy R0/dx = 16 and 32; PR 11 points in the liquid.
Session-4 recommendation: base 16 + 1 for development and comparison, base 16 + 2 as the one convergence run (Mac Studio).

## I.4 Task A: gas species diffusion in `amrmpcompstag`

**Done in session 5, verified (I.10.1).** The plan below is kept for reference. The amrmpcomp units error is confirmed
(its species flux uses the conductance from `diffG` = k) and left unfixed by the user's choice.

**Spec (user):** diffusion of the gas species only between gas volumes; no liquid–gas species exchange in the transport
step (relaxation does that implicitly in mixed cells).

**Where:** `get_dQdt` in `src/amrmpsolvers/amrmpcompstag_class.f90`. The heat-conduction face fluxes are at about line
1958 (x), 2014 (y), 2070 (z): the `conduct_mixed` branch (gas on both sides, weight `cond_weight`, then `dist_share`) and
the pure-cell branch (`.not.bandx`, both cells VF < VFlo). Add the gas species flux next to the gas heat flux in both
branches, on faces where gas exists on both sides, into `pFx(...,Yg_lo:Yg_hi)`.
- Staggered layout: Q(1) VF ρ_L, Q(2) (1−VF) ρ_G, Q(3) and Q(4) phasic energies, Yl = 5 : 3+liq%ns,
  Yg = 4+liq%ns : 2+liq%ns+gas%ns (momenta are separate arrays). For pure liquid and vapor+air: Q(5) = (1−VF) ρ_G Y_v.
- Primitive Y_g exists as `fs%Yg` (`pYg`) when gas%ns > 1.

**Model to port:** `amrmpcomp_class.f90` around line 1608 (x), 1707 (y), 1806 (z): flux of species n = coefficient·ΔY_n,
plus the interdiffusion enthalpy flux fluxY·(h_n − h_ns) into the phase energy, with h_k from
`gas%get_hk_from_p_T(p,T,y,hk)` at face-averaged p, T, y.
- **Do not copy its coefficient:** it uses the heat conductance `condG` built from `diffG`, which holds the conductivity k
  (`stefan_stag` sets `diffG = kG`). So its species flux has the units of k, not ρD = k/(c_p Le). Hypothesis: a units
  error hidden by Le = 1 tests. Check before saying so to the user.
- Use a separate coefficient: ρD (kg/(m·s)), e.g. a new `amrdata` `rhoDG` filled by the case like `diffG`, or a scalar
  field. The CFLv must include D = ρD/ρ_G (`get_cfl`, the `viscmax` line, about 3725).
- With equal c_p and equal q for vapor and air, h_v = h_a and the interdiffusion enthalpy term is zero. Keep it for
  generality.
- Mixed-cell weights: open whether species use the same `cond_weight`/`conduct_dist` weight as heat (recommended, so heat
  and species are treated alike), and whether a `dist_share`-like split is needed (probably not: species live in the gas
  only).

**Verification before using it in the case** (CLAUDE.md: solver changes need evidence; prototype in scratch first):
1. pure gas, uniform T and p, a Y step or Gaussian in 1D/3D: compare with the erf/Gaussian solution; mass of each species
   conserved to round-off; T stays uniform;
2. unequal c_p or q of the species: total energy conserved;
3. CFL with D;
4. then the drop case against `water_model.py`.

## I.5 Task B: fluid fit tool
**Done in session 5:** `examples/drp_b16_l1/fluid_fit/` (I.10.2).
Write a standalone Fortran driver like `eos_check/` (build with `make MODDIR=<absolute scratch path>`, never `.mod` in
`src/thermo`) that takes the targets of I.3.3 and prints the input constants, then checks with the solver's routines:
ρ_l, ρ_g, c_l, c_g, c_p, h_lg at T_Γ, p_v,sat(p_amb, T) against p_amb·p_IF97/101325 over 334–353 K (+700), Y_Γ at the
plateau (0.1669 at 337.87 K), and a VF = 0.5 pTg relaxation with air (mass and energy conservation). Set c_g, c_l from
the chosen grid (I.3.5).

## I.6 Task C: the case
**Done in session 5:** `examples/drp_b16_l1` (I.10.3). Departure from the plan below: relaxation is
`relax_igmix_nasg_max_ent_finite` (pTg, no finite rates set, NASG with b = 0 as SG, `brhomax = 1`), not `relax_igmix_sg`.
- New case folder (name: ask, I.7), built from `droplet_vapor_stag/src/simulation.f90`: AMR tagging of the interface
  band, reference-table boundary, probes, monitors, restart.
- 3D octant cube of side 4R0/√3, symmetry (reflecting) at x, y, z = 0; outer faces: ghost Q at p_amb, T_ref(t,r) + 700 K,
  Y_ref(t,r) from the model table (time and radius interpolation as in Part II `read_reference`).
- Gas = `igmix` vapor + air (indV = 1, indA = 2), liquid SG; relaxation `relax_igmix_sg` pTg (`apply_relax_splitremix`);
  liquid and gas conduction (`conduct_mixed`, `conduct_dist`) plus species diffusion; σ = 0.
- Initial state as in the paper: liquid at T_d0 + 700 K, gas at T_e + 700 K, Y = 0, at rest, p = p_amb.
- Monitors: mass-based (d/d0)², R from the PLIC volume, T_Γ (interface cells), Y_Γ, ṁ, conservation, all CFLs every
  monitor period; compare with the model run at X = 25.
- `water_model.py` additions: table writer (T and Y on a radius grid to r_e, R(t)), and the scaled case
  (`Case(Te=573, rho_l=25*1.226)`; times are real seconds because α and D are unchanged).
- Input: short name and run label; `Max dt` from the CFLv target; output/monitor periods chosen from the life
  (X = 25, sphere: life ≈ 0.057 s to (d/d0)² = 0.1; 0.25 reached at ≈ 0.047 s; check with the model).

## I.7 Open decisions (ask the user first)
**All answered in session 5** (I.1, session 5 decisions). Item 4: uniform start kept; the start-up pulse is handled by
viscosity and cavitation off (I.10.3).
1. **Grid:** base 32 + 2 (user's request, weeks) vs base 16 + 1 (≈ 3 h) / 16 + 2 (≈ 2 days); see I.3.5.
2. **Case folder and input names** (short; e.g. a new `examples/drp_air_stag`, label `PR573`).
3. **Gas temperature:** 573 K (recommended: 3× fewer steps, larger B) or 373 K.
4. Species weights in mixed cells (I.4) and uniform start vs model-state start (I.3.2).

## I.8 Files (Part I)
Superseded by I.11.9 (session 6 file list); the table below is the session-5 state.

| file | status | role |
|---|---|---|
| `water_model.py` | new (git-ignored) | PR Sec. 3 / App. A non-isothermal model, IF97 |
| `water_model_check.png` | new | model over PR Figs. 9a, 9b, 8 |
| `plot_mesh_PR.py`, `mesh_PR.pdf/.png` | new (session 4) | Sec. 4.3 level 3 vs 4 maps (Part II.8b) |
| `mesh/lvl3`, `mesh/lvl4` | scratch runs (session 4) | Sec. 4.3 runs to 150 ns, monitors every step |
| `eos_check/` | existing | pattern for the fit tool of I.5 |
| `../drp_b16_l1/` | new (session 5, untracked) | the case: `src/simulation.f90`, `input`, `fluid_fit/`, `water_model.py`, `drp_573.ref` |
| `src/amrmpsolvers/amrmpcompstag_class.f90` | modified (session 5) | `rhoDG`, `gas_diffusion`, CFLv with D |

## I.9 Rules that matter here
- Say what will change before any code edit; edit code only after an explicit go (the species port has the user's go,
  session 4). Solver changes: scratch prototype and evidence first.
- Never edit `input` files for tests; use copies. No background runs without asking (each time). Never overwrite run
  outputs. Check for orphan `nga2` processes after crashes.
- Monitor every CFL (cfl_ monitor = x components; simulation_ "Maximum CFL" covers all directions); dt rule in I.1.
- Label claims derived / verified / hypothesis. Follow papers literally (names, equation numbers).
- Code style: 3-space indent, `real(WP)`, `.eq.`/`.ne.`, comments 1–2 lines, never delete comments.
- Update this file only when the user says so, and before the context runs out.

## I.10 Session 5 (2026-12-10): species diffusion, fluid fit, case `drp_b16_l1`

### I.10.1 Gas species diffusion in `amrmpcompstag` (verified)
- New `type(amrdata) :: rhoDG` (ρD, kg/(m·s), ncomp 1, ng 1, foextrap on non-periodic faces), handled wherever `diffG` is
  (initialize, finalize, on_init/on_coarse/on_remake setval 0, on_clear, reset_fields). The case fills it like `diffG`.
- `get_dQdt`: contained `gas_diffusion(b,n,wg,inv_d,pf)` (after `dist_share`, about line 2321). Face coefficient
  wg·½(ρD_m + ρD_n)/dx; flux of species s = coef·(Y_n − Y_m) into `Yg_lo+s−1`, plus flux·(h_s − h_ns) into Q(4), h_k from
  `gas%get_hk_from_p_T` at the face p, T, y. Returns at once when gas%ns = 1.
- Called in x/y/z (lines ≈1972/2031/2090) in the `conduct_mixed` branch when both cells have VF ≤ VFhi and T_G > 0, with
  wg = `cond_weight(1−VF_m,1−VF_n)`; and in the pure-gas branch (both VF < VFlo) with wg = 1.
- `get_cfl`: in pure-gas cells α_heat = max(α_heat, ρD/ρ_G) when gas%ns > 1.
- Tests (scratch `/private/tmp/claude-501/s/515595002371/scratchpad/ydiff`, 1D periodic pure-gas sine in Y, 64 cells,
  ~830 steps; scratch may be gone):
  - equal species: amplitude matches the discrete decay rate to 6 printed digits; species mass and energy conserved to
    1e-15; identical with `conduct_mixed` on;
  - equal R, different c_v and q: T stays uniform, energy conserved to 1e-15 (verifies the enthalpy term);
  - different R: energy drift ~1e-6 (hypothesis: acoustics from the composition-driven pressure change);
  - dt set by the CFLv that includes D (verified).

### I.10.2 Fluid fit and reference table
- `examples/drp_b16_l1/fluid_fit/fluid_fit.f90` + `Makefile` (eos_check pattern; `make MODDIR=<absolute scratch path>`).
  Keys Te, TGp, X, S, cg, clr, nx0, maxlvl, CFL, tend. Prints the input block and checks: e > 0 in both phases, a
  saturation table, a VF = 0.5 pTg relax test, the cost.
- Defaults (c_g = 6, c_l = 9 m/s): s = 1.020427e-3, p_amb = 42.8283 Pa, dt at CFLv 0.6 = 4.126e-7, CFLa 0.343,
  R0/dx_f = 13.86.
- `examples/drp_b16_l1/water_model.py`: copy of the session-4 model plus `read_input`, `solver_ysat` (the solver's
  `get_pvsat` from the input constants), `scaled_case`, `profiles`, `write_table`, CLI
  `python3 water_model.py input --table drp_573.ref`; brentq lower bracket T = 250 K (the fitted ln T curve gave NaN below).
- `drp_573.ref`: 2093 rows, nr = 201. Line 2 `nt nr R0 re X Te Td0 S`, line 3 radii, rows `t R TI+S YI T(r)+S Y(r)`.
  Model with the solver's saturation curve: (d/d0)² = 0.25 at 0.04542 s, T_Γ plateau ≈ 338.0 K.

### I.10.3 Case `examples/drp_b16_l1` and short tests
- `src/simulation.f90` from `droplet_vapor_stag`: 3D octant cube of side r_e/√3, symmetry at the low faces, outer faces
  ghost Q at p_amb with T, Y from the table (bilinear in t, r; KE omitted). Uniform start: liquid at (p_amb, T_d0 + S), dry
  air at T_e + S, at rest. `get_viscosities` fills diffL, diffG, rhoDG and a harmonic-in-VF viscosity from `Liquid
  viscosity`/`Gas viscosity` (default 0), every step after `check_state` and after regrid.
- Monitors: `simulation_` (incl. Vmax, Wmax, Yvmin/max), `drop_` (d2 mass, d2 volume, d2 ref, T_I and ref, Y_I and ref,
  mdot and ref, T/Y probes at 225 and 300 µm and ref, mixed cells, Spread/dx), `cfl_` (x, y, z for c, a, v),
  `conservation_`, `grid_`, `timing_`. Case name `drp_b<nx>_l<maxlvl>[_label]`. Restart stores dt, mL0, VL0.
- Cost: about 0.25 s per step on 8 laptop ranks, 17,920 cells.
- Tests (scratch `/private/tmp/claude-501/s/515595002371/scratchpad/drp_test`, ~200–230 steps each):
  - **inviscid, p_cav = 0:** the start-up pulse (flash relaxation of the interface cells at the uniform start) focuses at
    the centre (PL 43 → 131 Pa), then tension; the pure-liquid centre cell reaches PL < p_cav and the max-ent `nucleate`
    seeds vapor (VF 0.98, Y = 1). Pure cells do go through `relax%apply` in `apply_relax_splitremix`; only `nucleate`
    acts there (verified);
  - **inviscid, cavitation off:** no nucleation, spread 1.5–2.1, but PL from −57.9 to 125.9 Pa; late PL [36, 74];
  - **viscous (real μ), p_cav = 0:** no nucleation, PL [28.8, 78], late [41.7, 60.9], dt 3.55e-7 (viscous CFL);
  - step 233 viscous vs model: d2m 0.99262 vs 0.99211, T_I 347.6 vs 344.5 K, Y_I 0.2263 vs 0.2312 (early transient,
    T_I approaching the model).
- Agreed `input`: viscous + cavitation off + condensation off, `Max dt 3.55e-7`, `Max time 0.05`, output 2.5e-3,
  monitor 1e-4, checkpoint 5e-3. The comment above `Max dt` still says CFLv 0.6 far-field gas (now the viscous CFL sets it).

### I.10.4 Next steps
1. Get the Mac Studio outputs of the full `drp_b16_l1` run; check every CFL, Yvmax < 1, PL range, conservation.
2. Plot d2 mass/d2 volume vs d2 ref, T_I vs ref (plateau ≈ 338 K), Y_I, ṁ, probe T/Y vs ref (write a plot script in the
   case folder; d² talk plots = R(t) and T(r) only).
3. If it matches: base 16 + 2 as the convergence run (Mac Studio, ≈ 2 days estimate, I.3.5). If the drop breaks up: 373 K.
4. Open: T_I stays ~3 K above the model in the first 230 steps; check whether it converges to the plateau or is a
   resolution offset (R0/dx = 13.9).

## I.11 Session 6 (2026-12-11): one example `drop_vap_stag`, fictitious fast drop, reference start

### I.11.1 16 + 1 PR 573 K run (old `drp_b16_l1`, outputs since deleted)
- Interface-only tagging: case `my_tagger` (`fs%user_tagging`) sets SETtag on VFlo ≤ VF ≤ VFhi and CLRtag elsewhere, so
  it clears the solver's buffer band; no stencil dilation (the user's rule: tag only interfacial cells).
- 140,846 steps, 9,884 s on 8 ranks (≈ 3.9 µs per cell-step). The step count matches N = (4/CFLv)(ν_max/α_g)·Fo_end·(R0/dx)²
  (derived; 140,880 predicted). dt was diffusion-limited: CFLv 0.5–0.6, CFLa ~0.01. Mach does not enter N.
- Results: d² follows the model until R0/dx drops below ~8 cells, then the drop turns diamond-shaped (grid imprint,
  hypothesis). The T_Γ dip of PR Fig. 5a is short at X = 25 (larger liquid diffusivity in the scaled fluid). T_Γ from
  all mixed cells is biased high by unrelaxed sliver cells (VF < 1e-2).
- Conclusion with the user: keep R0/dx_f ≈ 55 and change the reference problem so a full drop life costs ~1 h (I.11.3).

### I.11.2 Merged example `examples/drop_vap_stag`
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
- 10,480 steps, 1 h 27 min on 8 laptop ranks. Aborted when the drop vanished: `[amrmpcompstag get_dQdt] the finest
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
3. Optional (not requested): clean stop when the drop vanishes; delete unused `drp_573.ref`, `PR_rho10.ref`,
   `drp_dip.ref`, `eos_check/`; `plot_drop.py`, `plot_mesh_PR.py`, `plot_mesh_study.py` read old monitor columns.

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

# Part II: PR Sec. 4.3, circular drop in its own vapor (parked)

Names in Part II predate the session-4 rename: `input_pathak_rho10` is now `input_PR_rho10`, `pathak_rho10.ref` is now
`PR_rho10.ref`, and case names start with `drp_` instead of `dropvap_` (`src/simulation.f90`, `plot_*.py`). Outputs written
before the rename (user's `amrviz/`, `monitor/`, `debug_rho10/`, Mac Studio) keep the old names. Section numbers inside
Part II refer to Part II. Its old "Start here" section was replaced by Part I.

## II.1 Goal

Validate the staggered solver `amrmpcompstag` on 2D drop evaporation against Pathak & Raessi (2018) Sec. 4.3. The
solver uses pTg split-remix relaxation plus `conduct_mixed` and `conduct_dist`; this case runs it with AMR.
Compare everything the paper reports for the circular drop:
- (d/d0)² vs t (Figs. 15 and 17);
- the profiles of Fig. 16;
- evaporation rate, velocity and regimes.

Add what the paper does not show: convergence by level, conservation, circularity and cost.

## II.2 Reference paper

A. Pathak, M. Raessi, "Steady-state and transient solutions to drop evaporation in a finite domain: Alternative
benchmarks to the d² law", *Int. J. Heat Mass Transfer* 127 (2018) 1147–1158, doi 10.1016/j.ijheatmasstransfer.2018.06.071.
Zotero key `IJ522HKF`. PDF: `~/Zotero/storage/DEPRYWNB/Pathak and Raessi - 2018 - Steady-state and transient solutions to drop evapo.pdf`.
The authors' MATLAB code is at https://github.com/patashish704/RadialEvaporation. Octave is not installed here.

- **Sec. 2 (steady state, circle).** The relations are:
  - eq. (10): ṁ = 2πρ_g D ln((1−Y_e)/(1−Y_Γ)) / ln(d_e/d);
  - eq. (12): the integrated d(t);
  - eq. (14): Y(r) = 1 − (1−Y_Γ)(r/R)^(ṁ/(2πρ_g D)).
  
  The Fig. 2 construction prescribes Y(r_P) from eq. (14) on a box inside the circle of diameter d_e.
- **Sec. 3 and Appendix A (transient radial model).** Scaling: t_d = R0²/β_d with β_d = max(α_l, α_g, D), and
  Y* = Y/Y_sat(T_d0). The body-fitted ζ is eq. (31): ζ = r*/R* in the liquid, and (r*−R*)/(r_e*−R*)+1 in the gas.
  Derivatives are eqs. (36)–(38); circle equations are (A.1)–(A.7), with (A.5) u_g* = −(ρ_l/ρ_g−1)(R*/r*) dR*/dt*.
- **Sec. 4.1–4.2 (water and n-heptane spheres in air): not feasible.** They are 3D spheres and need gas species
  diffusion, which `amrmpcompstag` lacks. They last 5.5 s (Fig. 8) and about 2 s (Fig. 9): about 2e7 3D steps at the
  diffusion limit, and about 2e9 with real water's sound speed. The heat-for-species analogy does not apply there,
  because T and Y are coupled through Y_Γ = Y_sat(T_Γ).
- **Sec. 4.3 (target): isothermal circle.**
  - d0 = 0.4 mm, d_e = 4 d0;
  - ρ_g = 1, ρ_l = 10 kg/m³ (Fig. 17 uses ρ_l/ρ_g = 100), D = 2e-3 m²/s;
  - Y_Γ = 0.667, Y_e = 0, initial Y = 0;
  - only (A.3) and (A.7) are solved.
  
  The paper says D was chosen large on purpose, "to yield a faster evaporation rate, reducing the computational time".
- **Figures.**
  - Fig. 15: (d/d0)² vs t for ratio 10.
  - Fig. 16: Y(r) at t = 1.03e-5, 6.3e-5 and 1.4e-4 s.
  - Fig. 17: ratio 100, to 1.6e-3 s.
  - Regimes: initial transient below 0.35e-4 s, steady from 0.35e-4 to 0.8e-4 s, a second transient after that;
    the drop is gone at about 1.45e-4 s.
- **Naming.** The paper names no cases. "N10", "P10" and "P100" were Claude's labels; do not use them with the user.
  Say "Pathak's case, ρ_l/ρ_g = 10" for Figs. 15–16, "ρ_l/ρ_g = 100" for Fig. 17, and "the current `input` case"
  for the N10 fluid.

## II.3 Reference model `radial_model.py` (done, verified)

- **What it solves.** (A.3) with (A.5) and (A.7) in ζ (eqs. 31, 36–38), by the method of lines:
  - second-order central differences, with a one-sided second-order derivative at P_Γ for (A.7);
  - `solve_ivp` BDF with Jacobian sparsity, rtol 1e-8;
  - β_d = D and Y_sat(T_d0) = Y_Γ (isothermal drop), so Y*_Γ = 1.
  
  Departure from the paper (marked in the code): a uniform ζ grid, not their Huang & Russell adaptive grid.
- **Command line:** `python3 radial_model.py [--rho-ratio 10] [--N 800] [--tend 1.45e-4] [--dt 2e-7] [--table FILE] [--nr 401]`.
- **Importable:** `RadialModel(rho_l,N).solve(t_end,t_eval)`, then `.t`, `.R`, `.Rs`, `.dRdt`, `.Y_of_r(k,r)` and
  `.psi_of_r(k,r)`. Also `mdot_eq10`, `Y_eq14` and `d_eq12(t,rho_l,t0,dstart)`.
- **Grid convergence: first order in N.** The cause is the step at P_Γ at t = 0. (d/d0)² at 1.03e-5 s:
  0.801449 / 0.801712 / 0.801816 / 0.801860 / 0.801880 / 0.801889 for N = 100 / 200 / 400 / 800 / 1600 / 3200.
  N = 3200 is good to about 1e-5. rtol 1e-6 to 1e-10 changes it by under 1e-7.
- **Steady limit check.** At ρ_l/ρ_g = 1e4 and late times, ṁ is within 2.5e-5 of eq. (10) and Y within 5e-6 of
  eq. (14). This residual is the size of the receding-surface term.
- **Overlay verification.** The model was drawn onto 300-dpi renders of the paper pages:
  - render with `pdftoppm -f 10 -l 11 -r 300 -png "<pdf>" <scratch>/f`;
  - axis frames were found by pixel scanning (rows and columns of dark pixels longer than half the box), in pixels:

    | figure | frame (left, top)–(right, bottom) | axes |
    |---|---|---|
    | Fig. 15 (page 10) | (264, 1125)–(1137, 1633) | t 0–1.6e-4 s, (d/d0)² 0–1 |
    | Fig. 16a | (575, 1931)–(1183, 2381) | r 0–800 µm, Y 0–0.7 |
    | Fig. 16b | (1358, 1931)–(1966, 2381) | same as 16a |
    | Fig. 16c | (575, 2517)–(1183, 2967) | same as 16a |
    | Fig. 17 (page 11) | (305, 293)–(1178, 801) | t 0–1.6e-3 s, (d/d0)² 0–1 |

  - Result: the model goes through every transient dot in Figs. 15, 16a–c and 17. Eq. (14) evaluated at the model's
    R covers the paper's red lines exactly.
  - Model radii at the Fig. 16 times: 179.1, 127.5 and 43.3 µm.
- **Finding on Fig. 15.** Its red "eq. (12)" line is not eq. (12) from t = 0, which lies far above. It is close to
  eq. (12) restarted from the transient state at about 0.27e-4 s: the paper shifted the time origin. Fig. 17's line
  is also slightly below eq. (12) from t = 0.
- **Boundary table** `pathak_rho10.ref`: `python3 radial_model.py --N 3200 --table pathak_rho10.ref`. It is 5.6 MB
  and **git-ignored**.
  - Line 1: a comment.
  - Line 2: `nt nr R0 re rho_l/rho_g psi_e D`.
  - Line 3: radii (uniform on [0, r_e], 401 points).
  - Then one row per time: `t R dR/dt psi(r_1..r_nr)` (726 rows, Δt = 2e-7 s, to 1.45e-4 s).
  - ψ = (1−Y)/(1−Y_Γ), and ψ = 1 inside the drop.
  - dR/dt at t = 0 is −3.2e3 m/s because of the step initial condition.

## II.4 Heat to species analogy (derived; used by the case)

**Species side** (Sec. 4.3):
- PDE: Y_t + u_g Y_r = D (1/r)(r Y_r)_r
- interface: dR/dt = (ρ_g D/ρ_l) Y_r|_Γ /(1−Y_Γ)
- gas velocity from (A.5).

**Heat side** (this case: drop in its own vapor, k_l = 0, liquid at T_sat):
- PDE: T_t + u_g T_r = (k/ρ_v c_p)(1/r)(r T_r)_r
- interface: ρ_l |dR/dt| h_lg = k T_r|_Γ

**Mapping.** With ψ = (1−Y)/(1−Y_Γ) on the species side and ψ = 1 + c_p(T−T_sat)/h_lg on the heat side, the two
problems are identical when:
- ρ_v = ρ_g;
- k/(ρ_v c_p) = D;
- 1 + B = 1/(1−Y_Γ), so B = 2.003;
- the gas starts at T = T_sat + ΔT (Y = 0).

**Conversion for the ρ_l/ρ_g = 10 fluid:** Y = 1 − 0.333·(1 + (T − 500 K)/2.49625 K), since h_lg/c_p = 2.49625 K.
The case's quasi-steady functions (`mdot_qs`, `T_qs`, `F_qs`/`Kd`) are eqs. (10), (14) and (12) under this map:
the left side of (12) equals 4·(F(R)−F(R0)).

**NGA2 solves the full equations everywhere** (the user asked; do not say "the drop is held at T_sat"):
- phasic masses, vapor mass, staggered mixture momentum and phasic energies with conduction in both phases;
- VF transport (PLIC);
- pTg relaxation in interface cells, which is where evaporation happens.

The liquid stays near 500 K only because it starts at T_sat with k_l = 0 and is barely compressed. Viscosity is 0
and surface tension is 0, as in Pathak, who neglects the pressure jump from both.

**Departures to state in any comparison:**
1. It validates heat conduction with phase change, not species diffusion.
2. It is compressible: ρ_v ∝ 1/T varies 1 % across the gas, pressure fluctuates about ±2 %, and the uniform start
   sends out an acoustic burst. The paper assumes constant densities and incompressible flow. At 32 + 3 levels the
   liquid pressure swings about ±10 % (5th–95th percentile) and the liquid moves at about 6 m/s (Section 8a.4).
3. The box edges get the radial model's values, because the quarter box lies inside the r_e circle.
4. The box reaches r = 0.566 mm along the axes and 0.8 mm only near the diagonal.
5. The drop surface temperature follows T_sat(p) in interface cells instead of being fixed.

## II.5 Fluid for Pathak's case (`eos_check/`, done, verified)

**Tool:** `eos_check/eos_check.f90` with its own `Makefile`. Build with
`make MODDIR=<absolute scratch path>`; never let `.mod` files land in `src/thermo`. Run `./eos_check key=value ...`.
- Keys: `Ts dT rhoV rhoL D YG gV cV cL cpL cpLr`. `cpL` sets c_p,l directly; `cpLr` sets c_p,l/c_p,v (default 1).
- zsh does not split `$args`; use `${=args}` when looping over argument sets.
- It prints:
  - the input-key constants;
  - checks against the solver's own EOS routines (ρ, c, c_p, h_lg, B, D, g_l = g_v, `get_psat`, Clapeyron, the
    noise factor, and a VF = 0.5 pTg relaxation);
  - steps per level for base 32 on the Pathak box.

**Defaults, all checks passing:**
- T_sat = 500 K, ΔT = 5 K, ρ_v = 1, ρ_l = 10, D = 2e-3, Y_Γ = 0.667;
- vapor γ = 1.0001, vapor sound speed 700 m/s, liquid 850 m/s, c_p,l = c_p,v;
- results: p_sat = 4.8995e5 Pa, R_v = 979.9, c_p,v = 9.8e6, h_lg = 2.4463e7 J/kg, k = 1.96e4 W/(m·K).
- `get_psat(T_sat)` reproduces p_sat to 2e-11. pTg relaxation conserves mass and energy to round-off.

**Design facts (verified unless marked):**
- **Heat diffusion sets dt, not sound speed.** The column `CFLv_x` is max(viscous, heat diffusion); viscosity is 0
  here. Check on the 64² run of the current `input` case: CFLv = 0.500 against acoustic 0.37, and the hand value
  4·α·dt/dx² = 0.4999 matches.
  - Diffusion limits whenever dx < 4α/c.
  - Steps = 8·γ_v·τ_end·(R0/dx_f)², with τ = D·t/R0² (derived). This is independent of c, ρ and D.
  - About 5e5 steps for 32 + 3 levels to 1.45e-4 s, for any c below 3600 m/s.

  | vapor / liquid c | steps 32+1 | 32+2 | 32+3 | Mach at 1 µs |
  |---|---|---|---|---|
  | 300 / 365 | 3.1e4 | 1.2e5 | 5.0e5 | 0.15 |
  | 700 / 850 (chosen) | 3.1e4 | 1.2e5 | 5.0e5 | 0.065 |
  | 2000 / 2430 | 8.2e4 | 1.6e5 | 5.0e5 | 0.023 |

  The user first proposed a lower sound speed to speed up the run; the table above settled it.
- **Only γ_v affects the step count through the EOS:** the CFL uses k/(ρ c_v) = γ_v·D.
- **Noise factor.** δT_Γ/ΔT = F·δp/p, with F = (1−ρ_v/ρ_l)·B·(γ_v−1)/γ_v·(T_sat/ΔT)². F = 1.80, and `get_psat`
  agrees to 4 digits. The current `input` fluid has F ≈ 1.9. The handoff's earlier example fluid (γ_v = 1.25) had
  F ≈ 3600 and was rejected.
- **c_p,l must equal c_p,v when γ_v → 1.** `get_pvsat` evaluates T**CS with CS = (c_p,v − c_p,l)/R_v, and overflows
  once |CS·ln T| nears 700. With c_p,l = 5000, `get_psat` returned 4e-15 Pa. The current `input` fluid sits at
  CS = 100 (CS·ln T ≈ 620). c_p,l = c_p,v also makes h_lg independent of T, as in Pathak.
- **`get_psat` needs R_l/R_v > 1**, i.e. c_l > c_v·sqrt(γ_l/γ_v). Chosen: 1.47.
- **Not done: Max CFL above 0.5.** Derived (not checked in code): the 3-iteration midpoint scheme has amplification
  1 − z + z²/2 − z³/4, stable for z ≤ 2, i.e. CFLv ≤ 1 in 2D. A test could cut steps up to 2×.
- **Real speed-up** would need implicit or super-time-stepped heat diffusion. That is a solver change, not done.

## II.6 Case code `src/simulation.f90`

**From session 1 (AMR, unchanged):**
- Tagging: the solver's interface band, `regrid_buffer = 10`, scaled per level to 8–10 finest cells.
- `get_viscosities()` is called after every regrid.
- Z thickness is one finest cell.
- Case name is `dropvap_nx<N>[_lvl<L>][_<Run label>]`.
- Level-aware probes; diagnostics from level-0 sums.
- Checkpoint and restart store dt and the discrete R0.
- `plic` surface mesh; `grid_` and `timing_` monitors.
- Plot scripts read AMR leaf cells.

**Session 2 additions** (runtime switches; the defaults keep the current `input` case unchanged):
- `Initial gas state : quasi-steady | uniform`. `uniform` starts the vapor at T_sat + ΔT, at rest (paper Sec. 4.3).
- `Outer boundary : quasi-steady | reference` and `Reference table : <file>`. In `reference` mode:
  - ghost Q is vapor at (p_sat, T_ref(t,r)), with T_ref = T_sat + (h_lg/c_p)(ψ−1);
  - ψ is bilinear in the table, with t clipped to the table range and linear extrapolation beyond r_e (corner ghosts);
  - kinetic energy is left out of the ghost energy: it is about 1e-9 of e, and (A.5) would carry the start-up dR/dt
    spike.
- In `reference` mode the drop monitor's "R exact" and probe temperatures come from the table, and the probe
  columns are named "... ref". `mdot qs(R)` is still eq. (10) at the measured R. Compute the transient
  ṁ' = −2πρ_l R dR/dt from the table in post-processing.
- `read_reference` dies unless the table's R0, r_e, ρ_l/ρ_v, ψ_e = 1+B_T and D match the case to 1e-6.
  So `Domain length` must equal r_e/√2 to 1e-6: it is 5.65685424949238e-4.
- **Code pitfalls hit:**
  - Fortran is case-insensitive: `T_ref` vs `t_ref` and `R_ref` vs `r_ref` clashed, so the arrays are now
    `tab_time`, `tab_rad`, `tab_Rdrop`, `tab_psi`.
  - A rewrite of `drop_bc` once dropped `p(i,j,k,2)=rhoB`. The ghosts became vacuum and the outer boundary cells
    blew up at about 5e10 m/s². Fixed: the quasi-steady path writes exactly what it wrote before.
- **Library limit, not fixed:** `amrviz` builds file names in a `str_medium` (64-character) buffer, so case names
  longer than 33 characters crash at start ("End of record", amrviz_class.f90:104). Keep `Run label` short;
  `dropvap_nx32_lvl3_pathak_rho10` is 30.

## II.7 Inputs

- **`input`** (the current case): the N10 fluid (Welch & Wilson fluid with h_lg, c_p,v and k_v ×10; see
  `../stefan_stag/eos_check`), base 32 + 1 level, Regrid 100. Session 2 deleted `AMReX blocking factor`, which
  equalled the default 8, and added `Initial gas state` and `Outer boundary`, both `quasi-steady`.
- **`input_pathak_rho10`**, Pathak's case:
  - base 32, Max level 3, Regrid nsteps 1000; finest dx = 2.21 µm, R0/dx = 90;
  - fluid from Section 5, k_l = 0, `uniform` start, `reference` boundary with `pathak_rho10.ref`;
  - probes at 0.3 and 0.45 mm;
  - Max time 1.4e-4 s (Fig. 16c);
  - output every 1e-5 s, monitors every 1e-7 s, checkpoints every 1e-5 s;
  - Run label `pathak_rho10`.
- **Why Regrid 1000.** Other examples use 10 because their interfaces move up to half a cell per step. Here, at
  32 + 3, the surface moves about 2 finest cells in the first 1000 steps (the fastest part), then under 0.2, against
  a band of 8–10 finest cells.
- **AMReX blocking factor** (the user asked): boxes must be multiples of 8, and tags are grouped into blocks of
  4 coarse cells, so refined patches come in 8×8 fine-cell blocks. 8 is the AMReX and `amrgrid` default; there is
  no reason to set it.

## II.8 Runs and results

**1-level test of Pathak's case**
- Setup: a scratch copy of `input_pathak_rho10` with Max level 1, Max time 2e-5, label `pk10test`; 4 ranks.
- 4191 steps in 236 s: 0.056 s/step with 2048 cells; dt = 4.8e-9 s, diffusion-limited as predicted.

| at t = 2e-5 s | NGA2 | reference |
|---|---|---|
| R | 167.18 µm | 168.02 µm (−0.50 %; −0.3 to −0.5 % throughout) |
| T at r = 0.30 / 0.45 mm | 501.506 / 503.161 K | 501.552 / 503.198 K |
| gas T(r) vs model, in Y | rms 0.007 at 1e-5 s, 0.006 at 2e-5 s (0.01 in Y = 0.075 K) | |

- Largest scatter: ±0.03 in Y at r = 350–480 µm at 1e-5 s, possibly at the level-0/1 boundary (not checked).
- Interface-cell TG: 499.96–500.43 K. Liquid T: 499.96–500.34 K after 1 µs, and up to 501.6 K at 0.2 µs.
- Vapor pressure: −1.6 % / +2 % of p_sat at 2e-5 s; ±15 % in the first 0.3 µs.
- Mass and energy are conserved to 1e-12.
- A 10-step check with the production name wrote plotfiles and checkpoints, and a restart worked.

**Production run (user, Mac Studio):**
- From `examples/droplet_vapor_stag`, after `make -j8`: `mpiexec -n <N> ./nga2.dp.gnu.opt.mpi.exe -i input_pathak_rho10`.
- Copy the uncommitted `src/simulation.f90`, `input_pathak_rho10` and `radial_model.py`. `pathak_rho10.ref` is
  git-ignored: copy it or regenerate it.
- Estimated cost: about 5e5 steps; roughly 4× the cells of the 1-level test, so about a day on 4 ranks (estimate).
- **Outcome:** crashed at t = 2.22671e-6 s, n = 7822, with `[amrmpcompstag get_dQdt] donor outside halo: reduce dt`
  (Section 8a).
  - No checkpoint exists, because the first is due at 1e-5 s.
  - The outputs were not downloaded. `ssh macstudio` needs a password, so Claude cannot fetch them; the user runs the
    command below. It prompts once, and it writes into a separate folder so that local files with the same names are
    not overwritten. The remote path assumes the repo is at `~/Repositories/NGA2`:

    ```bash
    cd ~/Repositories/NGA2/examples/droplet_vapor_stag && mkdir -p macstudio_rho10
    ssh macstudio 'cd Repositories/NGA2/examples/droplet_vapor_stag && tar czf - input_pathak_rho10 monitor/*_dropvap_nx32_lvl3_pathak_rho10 amrviz/dropvap_nx32_lvl3_pathak_rho10' | tar xzvf - -C macstudio_rho10
    ```

**Earlier tests of the current `input` case** (session 1, 4 ranks, to 0.2 ms):
- 64² single level, 32² + 1 and 16² + 2 levels: R/R_ex−1 of 1.2e-5, 1.9e-5 and 2.1e-5; 154, 123 and 167 s.
- Single-level mesh study to 18.5 ms (2026-11-14): R error −5.2 %, −1.8 % and −1.3 % at 16², 32² and 64². The late
  drift comes from loss of circularity driven by about ±200 Pa interface-cell pressure noise
  (`src/amrmpsolvers/staggered_port.md` §13, task 13).

## II.8a Crash of the 32 + 3 run (session 3, 2026-12-10)

**Setup.** All runs were on the laptop, 8 ranks, with `Max dt` 3e-10 and monitors every step, in `debug_rho10/`
(git-ignored scratch, 1.2 GB; layout in Section 10). A run from t = 0 reaches 1.3 µs in about 7.5 min.

### 8a.1 Time step and CFL (verified: not the cause)

- **dt** is about 2.7–3.0e-10 s, set by heat diffusion: CFLv = 0.50 every step.
  - `adjust_dt` cuts dt before the first step, so `Max dt : 1e-6` never acted. The Mac Studio run averaged 2.85e-10.
  - The user still wants `Max dt` set from the CFL-limited dt.
- **Maxima up to the crash:** CFLc 0.034, CFLa 0.12, CFLv 0.58. The logged CFL is the start-of-step estimate made
  with the previous dt.
- **What the monitors cover:** the `cfl_` monitor logs x-components only. The `simulation_` monitor's "Maximum CFL"
  and Umax cover all directions.
- **What "donor outside halo" means:** it needs a back-trace longer than 2 cells in one step, i.e. |u| ≳ 1e4 m/s or a
  NaN (`floor(NaN)` gives a garbage index). It reports a blow-up, not a dt that is too large.

### 8a.2 Restart is not bit-exact (verified)

- **The difference:** a restart differs from the uninterrupted run in the 6th digit at its first step (PGmax 5.84373e5
  vs 5.84374e5 at n = 6226). An unstable run can then crash in one and not the other.
- **What is reproducible:** two restarts from the same checkpoint agree exactly, and the plotfile frequency does not
  change the state.
- **What the checkpoint holds:** VOF/PLIC, U/V/W, Q and rhoU/V/W. The missing state is not identified.
- **Rule:** replay a crash from the checkpoint its run started from, or from t = 0.

### 8a.3 Defect found and fixed: `conduct_dist` heat into thin vapor layers (verified; the user kept the fix)

**Mechanism.** Take a face between a pure-vapor cell and a mixed cell whose gas fraction a is at least
`conduct_dist_min` = 0.01.
- The conduction weight on that face jumps from a to 1/(0.5+a), about 2.
- The old code put the whole interface heat flux into the mixed cell's vapor energy Q(4), whose heat capacity is
  proportional to a.
- The explicit vapor temperature change per step is about (CFLv/4)·(w/a)·ΔT, which is 23·ΔT at a = 0.0108 (derived).
  The update is unstable for a up to about 0.2.
- The midpoint sub-iterations then reverse the flux.

**Evidence.** The first event is at t = 4.48e-9 s, in level-3 cell (89,9) and its mirror (9,89). It was found with
temporary `DBG-GAS` instrumentation, since removed.
- **Transport stage:** gas mass came in (Q(2) 9.20e-3 → 1.11e-2), but Q(4) fell from 4.51e7 to −1.37e6 J/m³.
- **Face to the pure-vapor cell:**
  - gas mass flux F2 = +14.3 (in), energy flux F4 = −3.56e11 (out);
  - midpoint TG is 527.0 K in the mixed cell and 502.5 K in the pure cell;
  - the conduction part over ΔT gives w·k/dx = 1.74e10, so w = 1.96 = 1/(0.5 + 0.0108).
- **What follows:** in the next sub-iteration TG ≈ 5848 K, and relaxation flash-evaporates the cell (VF 0.989 →
  0.940). After that the vapor swings between 400–430 K and 505 K in every sub-iteration.
- **In the old run:** these events (PG = 0 in the monitor means vapor internal energy ≤ 0) recur from step 138. They
  cause the late violent phase (Umax 340 m/s, PGmax 1.24e6 Pa, 75 PG = 0 rows in 1.75–2.0 µs) and the local crash
  at 1.837 µs: `RELAX_BAD_GAS` (ierr = 3), Q(4) < 0 in cell (54,71).

**Fix** (`src/amrmpsolvers/amrmpcompstag_class.f90`, `get_dQdt`, uncommitted):
- **What changes:** the face fluxes are unchanged. On a distance-weighted face, the new contained `dist_share` moves
  the heat the mixed cell receives between its Q(3) and Q(4), in proportion to VF·ρ_l·c_v,l and (1−VF)·ρ_g·c_v,g.
  That is one cell temperature, which is what pTg relaxation assumes.
- **Conservation:** the exchange stays inside the cell, so total energy is conserved by construction.
- **Code:** a new contained `dist_face` is shared with `cond_weight`. `pdQdt`, `pRHOL`, `pRHOG`, `pTL` and `pTG` are
  now routine-level pointers. The fix applies to both phases.
- **Scope:** every cell it acts on has a ≥ 0.01, so with `VF relaxation band` 0.49 the cell is in the whole-cell pTg
  branch, and the relaxed state does not depend on the split.
  - With a narrower band, the liquid share would land in split-remix cells: the superheated-liquid stall of
    `staggered_port.md` §13. This is not tested.
- **Stale doc:** `staggered_port.md` §13, the `conduct_dist` bullet, still describes the old deposit into one phase.

**Results** (fixed run `debug_rho10/fix1`, t = 0 to 2.31 µs):

| | old | fixed |
|---|---|---|
| first cell with vapor energy ≤ 0 | 4.5 ns | none |
| PG = 0 monitor rows, 1.75–2.0 µs | 75 | 0 |
| Umax / PGmax, 1.75–2.0 µs | 340 m/s / 1.24e6 Pa | 63 m/s / 5.2e5 Pa |
| R/R_ex − 1 at 0.25 / 0.5 / 1.0 / 1.5 / 1.75 µs (%) | −0.010 / +0.45 / +0.18 / −0.37 / −0.46 | −0.002 / +0.44 / +0.17 / −0.37 / −0.49 |

### 8a.4 Still open: the surface breaks into vapor fingers, then relaxation returns NaN

**Break-up (verified, both runs):**
- 1200 ns: a clean staircase.
- 1300–1500 ns: notches appear.
- 1500 ns: vapor fingers 10–20 µm deep.
- 1800–2300 ns: the outer liquid has broken into strips.
- Figures: `debug_rho10/surface_breakup_zoom.png` (old run) and `debug_rho10/fix1/surface_breakup_zoom_fixed.png`
  (fixed run).

**Crash of the fixed run:**
- **When and where:** t = 2.3145e-6 s, n ≈ 7941, level-3 cell (7,82) at r ≈ 183 µm.
- **After relaxation:** VF = 0, Q(1) = Q(3) = 0, and Q(2) = Q(4) = NaN.
- **At the start of the step the cell was healthy:** VF 0.9902 (gas fraction 0.0098 < 0.01, so the split-remix
  branch), Q(2) 1.01e-2, Q(4) 4.94e7.
- **Then:** the next `get_dQdt` aborts with "donor outside halo", the Mac Studio message.
- **Not yet known:** the relaxation input of that cell was not printed.
- **To reproduce:** replay `fix1` from its 1.30025e-6 checkpoint, about 9.5 min on 8 ranks.

**Liquid pressure noise (measured in pure-liquid cells, fixed run; the old run is the same).** In Pathak's problem the
liquid is at rest at uniform pressure.

| t (ns) | PL p5–p95 (Pa) | median \|∇PL\| (Pa/m, over 4 cells) | \|u\| liquid p95 (m/s) | \|u\| mixed p95 (m/s) |
|---|---|---|---|---|
| 100 | 4.90e5–5.81e5 | 9.4e8 | 9.8 | 44 |
| 300 | 5.01e5–6.16e5 | 1.4e9 | 9.0 | 33 |
| 900 | 4.92e5–5.69e5 | 1.3e9 | 5.4 | 19 |
| 1400 | 4.59e5–5.39e5 | 1.2e9 | 5.8 | 46 |

**Hypothesis (not tested).**
- **The forcing:** the liquid pressure noise, about ±5e4 Pa, is about 100 times the recoil pressure ṁ²/ρ_v ≈ 600 Pa.
  It accelerates the 10 kg/m³ liquid at ∇p/ρ_l ≈ 1e8 m/s².
- **The instability:** with σ = 0, nothing limits Rayleigh–Taylor / Richtmyer–Meshkov growth at the grid scale. With
  A = 0.82 and k = 2π/10 µm, sqrt(A·k·g) gives one e-fold in 0.1–0.2 µs, which matches onset by about 1.3 µs
  (estimate).
- **Why physics should not do this:** conduction should damp grid-scale ripples of an evaporating front, because the
  thermal length α_g/u_g ≈ 80 µm is much longer than 10 µm (argument, not derived).
- **Suspected noise source:** evaporation switching on cell by cell as the surface crosses the VF thresholds 0.01 and
  0.99. The ±200 Pa noise of the current `input` case (`staggered_port.md` §13) is likely the same kind.

**Surface tension (the user's question; no decision yet).**
- If the instability were a numerical defect, σ would only hide it. Under the RT/RM hypothesis, a small σ is the
  missing physical regularization.
- σ = 0.01 N/m is enough for g ≈ 1e8 m/s², since it needs σ > A·g·(ρ_l+ρ_g)/k² ≈ 2.5e-3 N/m.
- It changes the benchmark negligibly: σ/R ≈ 50 Pa, and the T_sat shift is about 1e-4 K against ΔT = 5 K.
- It costs no extra steps: the capillary dt is about 2e-8 s.
- The case hard-codes `fs%sigma=0.0_WP` (`src/simulation.f90`, in `create_solver`), so a σ run needs a case key.
- Not run.

## II.8b Session 4 results (2026-12-10)
- **Runs:** base 32 + 3 and + 4 levels to 150 ns (`mesh/lvl3`, `mesh/lvl4`, 8 ranks, monitors every step),
  `Max dt` = 1.6e-10/4^(L−3). Level 3: CFL ≤ 0.422; level 4: 0.503 for 13 steps. 59–600 s.
- **CFLv dips:** the vapor pressure next to the interface dips to 0.62 p_sat (level 3) and 0.51 p_sat (level 4); CFLv ∝ 1/ρ_v
  rose about 25 % above nominal.
- **Figure** `mesh_PR.pdf`: no break-up at 150 ns; the drop rings (+30 % at the focus); extremes grow with refinement
  (Umax 268 → 288 m/s, PLmax 8.9 → 9.3e5, PGmin 3.05 → 2.50e5 Pa); R/R_ex − 1 = −0.04 % / −0.16 %.
- **Non-physical vapor heating:** pure-vapor cells up to 514.6 K (9.6 K above the hottest initial state; γ_v = 1.0001 allows
  about 0.015 K of compression heating), in axis-aligned bands where the outgoing wave crosses refined-level edges.
  Hypothesis: coarse/fine interpolation does not keep e/ρ consistent; with ΔT/T = 1 %, a 1 % error is the whole ΔT.
- **Non-dimensional numbers (derived):** ρ_l/ρ_v = 10, Ja_v = B_T = 2.0, ΔT/T = 0.01, flash number
  Φ = c_pl (dT_sat/d ln p)/h_lg = 3.6 (water at 1 atm 0.05), evaporation Mach > 1 for t < 4 ns, recoil/p_sat 4.7 at 1 ns,
  life/acoustic time 616 (μ = 0). The impulsive start in the full equations is singular, and the fluid flashes easily:
  likely the break-up drivers. Φ = B·F and F = (1−ρ_v/ρ_l)·B·(γ_v−1)/γ_v·(T/ΔT)²; `eos_check` with γ_v − 1 = 1e-6 gives
  F = 0.018 (Φ = 0.036) at no step cost (verified at EOS level, not run).
- **CFLv vs CFLa:** CFLv/CFLa = 4α/(c dx) = 4.26 predicted, 4.30 measured at level 3: set by D = 2e-3 m²/s, not a defect.
- **Step invariance:** N = (4/CFLv)·γ_v·Fo_end·(R0/dx)² with Fo_end = 7.25 fixed by the problem: no EOS change makes
  Sec. 4.3 cheaper; only resolution, CFLv up to its limit, or a solver change.

## II.9 Next steps

1. **Find the cause of the surface break-up (Section 8a.4).** Proposed; the user has not agreed to any of these yet:
   - **Discriminator:** one fixed-solver run with σ = 0.01 N/m to 2.6 µs. This needs a new case key
     `Surface tension`, default 0. If the fingers vanish, the interface is responding to the noise (RT/RM).
   - **Locate the noise source:** compare the per-step liquid pressure noise with the number of cells crossing VF 0.01
     or 0.99 per step, and measure the pressure pulse of a single crossing.
   - **Heavier liquid:** ρ_l/ρ_g = 100 (item 7) lowers ∇p/ρ_l by 10×, so the growth should slow by about 3×.
2. **NaN from relaxation in a near-pure cell (Section 8a.4).** Print the relaxation input of cell (7,82) at
   t ≈ 2.3145e-6 s in a replay of `fix1` from 1.30025e-6.
   - The replay takes about 9.5 min. That needs the user's OK for a background run, or two foreground pieces, which
     breaks bit-exactness (Section 8a.2).
   - Likely moot if item 1 removes the strips.
3. **Before relaunching on the Mac Studio:** settle `Max dt` (Section 0) and item 4.
4. **Exact output times (open; ask the user first).** The plotfiles fall every 1e-5 s, so there are none at Fig. 16's
   1.03e-5 and 6.3e-5 s. Either compare each plotfile with `radial_model.py` at its own time (exact), or port
   `land_on_frame`/`frame_reached` from `examples/field_impact_stag/src/simulation.f90` and add an output-times key.
   The second only helps runs launched after the change.
5. **Comparison script for the 3-level run** (not written; `plot_drop.py` and `plot_mesh_study.py` target the
   current `input` case):
   - (d/d0)² vs t against the model, on Fig. 15's axes and overlaid on the page (Section 3 frames);
   - the error in time;
   - T converted to Y vs r from all leaf cells at each output time against the model;
   - Fig. 16 overlays;
   - ṁ' from the table's dR/dt;
   - interface-cell T vs T_sat(p), pressure noise, circularity, conservation, cost per level.
   
   Talk figures show only R(t) and T(r) with the reference (`plot_mesh_study.py --height-cm` style). Paper figures:
   use the `paper-figure-preparation-sizing` skill.
6. **Mesh study at base 32, levels 1, 2, 3, one change per run.** About 3.1e4, 1.2e5 and 5.0e5 steps. Also a
   base-mesh check at one finest dx: base 32 + 2 levels vs base 64 + 1 level.
7. **Fig. 17, ρ_l/ρ_g = 100.**
   - Table: `python3 radial_model.py --rho-ratio 100 --tend 1.6e-3 --N 3200 --table pathak_rho100.ref`; check
     `--dt` and the file size.
   - Fluid: `./eos_check rhoL=100`; check R_l/R_v and the liquid sound speed.
   - Input with a short Run label.
   - About 10× the steps (5e6 at 32 + 3), so levels 1–2 first.
8. **Optional:** a Max CFL test above 0.5 (Section 5).
9. **Open issues carried over:**
   - interface-cell pressure noise driving loss of circularity; now also the leading suspect for the 32 + 3 break-up
     (Section 8a.4);
   - the diffusion CFL counts only pure cells (hypothesis: an effective diffusion number up to 1/(a(0.5+a)) in
     interface cells with `conduct_dist`). **Resolved in session 3:** the stiffness was real (verified, Section 8a.3)
     and is fixed by the heat-capacity split, without changing the CFL;
   - `conduct_dist` uses a 1D slab distance on oblique faces;
   - `amrcomp_impact_stag` never reads the conduction switches;
   - restart is not bit-exact: 6th digit at the first step (Section 8a.2);
   - compare only while R/dx_f ≥ 5.

## II.10 Files

| file | status | role |
|---|---|---|
| `../../src/amrmpsolvers/amrmpcompstag_class.f90` | **modified, uncommitted** (session 3) | `dist_face`, `dist_share` in `get_dQdt` (Section 8a.3) |
| `src/simulation.f90` | committed (7b5f87ba) | case: quasi-steady formulas, reference table (`T_ref`, `Rd_ref`, `read_reference`), init, BC, probes, monitors, AMR, restart |
| `input` | committed | current case (N10 fluid), base 32 + 1 level |
| `input_pathak_rho10` | committed | Pathak case ρ_l/ρ_g = 10, base 32 + 3 levels (`Max dt` 3e-10 since 2026-12-10) |
| `radial_model.py` | committed | Appendix A reference model, table writer |
| `pathak_rho10.ref` | **git-ignored** | boundary and reference table (N = 3200) |
| `eos_check/` (`eos_check.f90`, `Makefile`) | **git-ignored** | fluid fit and checks with the solver's EOS routines |
| `validation_handoff.md` | **git-ignored** | this file |
| `plot_drop.py`, `plot_mesh_study.py` | committed | current-case diagnostics and talk figure (AMR leaf cells) |
| `input_nx16/32/64`, `monitor/`, `amrviz/` | existing | 2026-11-14 single-level study; do not overwrite |
| `debug_rho10/` | **git-ignored** scratch, 1.2 GB (session 3) | crash debugging; contents below; delete when done |
| `../stefan_stag/eos_check/` | existing | origin of the N10 fluid |
| `../../src/amrmpsolvers/staggered_port.md` §13 | existing | earlier history of this case; its `conduct_dist` bullet predates Section 8a.3 |

**`debug_rho10/` contents:**
- **Executable:** `nga2.dp.gnu.opt.mpi.exe` is a link to the case executable, which is now built with the fix. The old
  behavior can no longer be replayed without reverting the fix.
- **Old solver, from t = 0 (monitors every step):**
  - `run_piece1.log` (0 to 1.2 µs) and `run_piece2.log` (restart to the 1.837 µs crash);
  - `piece2_backup/monitor/`: monitors for 0 to 1.837 µs;
  - `restart/`: checkpoints every 2e-7 s to 1.2 µs, then every 1e-7 s to 1.8 µs, plus the final checkpoints of the
    restart tests (1.80617E-06, 1.84023E-06);
  - `amrviz_pieces1to4/`: plotfiles every 2e-7 s to 1.2 µs, then every 2e-8 s to 1.82 µs, plus the restart tests;
  - `run_replay.log` and `amrviz/`: a replay from 1.2 µs to the crash, with a plotfile about every 4 steps (637 files);
  - `input_test`: the replay's settings;
  - `run_piece3.log`, `run_piece4.log`, `piece3_backup/`: the restart-exactness tests (Section 8a.2).
- **`gas0/`:** short runs from t = 0 with the debug instrumentation; they found the first event.
- **`fix1/`:** the fixed solver.
  - `run_a.log`: 0 to 1.3 µs;
  - `run_b.log`: 1.3 µs to the 2.3145 µs crash;
  - plotfiles every 1e-7 s, the checkpoint `restart/.../1.30025E-06`, monitors every step;
  - `surface_breakup_zoom_fixed.png`.
- **Figures:** `surface_breakup_zoom.png` and `vf_maps.png` (old run).
- **`scripts/`:** yt tools for the finest level, run with the venv. Plotfiles are numbered from 1, and the time is on
  line 14 of each `Header`.
  - `cell_history.py <amrviz dir> <i> <j> <half width> <t_start> <out.npz>`: patch history of one cell;
  - `vf_maps.py <out.png> <field> <plotfiles...>`: whole-domain maps;
  - `zoom_maps.py <out.png> x0 x1 y0 y1 <plotfiles...>`: VF/PL/PG maps of a window in µm;
  - `pl_stats.py <plotfiles...>`: the liquid pressure noise table of Section 8a.4.

## II.11 Rules that matter here (full list in `CLAUDE.md` and memory)

- Say what will change before any code edit. Edit code only after an explicit go.
- Never edit `input` files for tests: use a scratch copy. Update `input` only for agreed changes, and list the lines.
- Never overwrite run outputs. Run tests in scratch copies with short Run labels.
- No background runs without asking. A foreground command that passes 10 minutes is moved to the background by the
  harness: keep tests short, and stop and report if that happens. Check for orphan `nga2` processes afterwards.
- Follow papers literally (names, equation numbers); mark departures in one line.
- Label claims derived, verified or hypothesis.
- Fictitious EOS pairs are fine; never calibrate model constants by running the target simulation.
- No git commits unless asked.
- Code comments: 1–2 lines; never delete existing comments; 3-space indent; `real(WP)`; `.eq.`/`.ne.`.
- Monitor every CFL number of a run and keep dt small enough that each stays below `Max CFL`. Set `Max dt` from the
  CFL-limited dt (the user, 2026-12-10).
- The Mac Studio (`ssh macstudio`) needs a password. Give the user copy commands; do not try to connect.
- Solver changes in the repo need evidence first: good results and preserved properties.
