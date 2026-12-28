# RESUME history (older START HERE blocks, newest first)

## Superseded 2026-12-17: switch to the advisor's method (PLAN_local_rate_impl.md). Moved verbatim from RESUME.md:
## (a) START HERE of 2026-12-14 session 3, (b) the 2026-11-16 resume note. The journal-task block stayed in RESUME.md.

# >>> START HERE (2026-12-14, session 3): inversion film in examples/gas_over_liq_drop — pressure waves undecided <<<
Read: this block. Older blocks: RESUME_history.md. Paths under ~/Desktop/local_rates/ unless absolute. Terminology: say
"interfacial cell" (not cut cell), no coined labels. Session focus set by user: make the INVERSION film model work.

## Code state (uncommitted, src/amrmpsolvers/amrmpcompstag_class.f90, film_coeffs + apply_relax_splitremix)
- Inversion = two-point Blasius shape inversion: solve f'(eta1)/f'(eta1*y2/y1)=u1/u2 by bisection (U_e and x both unknown,
  x cancels: h=k theta'(0)(Pr/0.7)^(1/3) eta1/y1). Old version assumed U_e=u2 (removed). f' from blasius_fp (eta 0..6 step
  0.1, cubic Hermite; verified: eta1 recovered to <1e-5 for eta1>=0.1).
- Gas velocity points: walk from the interfacial cell along the grid direction closest to the PLIC normal (<=6 cells), take
  the first two cells that are pure gas AND have pure-gas face neighbours (gas_clear; local VF copy VFg with 7 ghosts, Uc 6
  ghosts). Reason: one-velocity solver, interfacial cells (and pure-gas cells sharing a face with them) move with the liquid
  (theta=60 deg: 2.5 m/s vs 38 m/s next cell) -> h=0 on the sides. Interface velocity = first pure-liquid cell (rows -1,-2).
  y from the PLIC plane. q>=0.99 capped; q<=y1/y2 -> eta1=0 -> h=0; fewer than 2 clean cells -> h=0.
- Liquid conduction floor h_l=max(h_l,2k_l a_I/VF) now in every film mode (was hybrid only).
- Check (restart of CPD64 from t=4 D/U, 60 steps): sides 42-72 deg now 1.1-2.6e4 W/m2 (were 0); Nu_D 6.1 -> 13 (not converged).

## Case examples/gas_over_liq_drop (untracked), user runs it himself: mpiexec -n 8 ./nga2.dp.gnu.opt.mpi.exe -i input
- Mesh E (user choice): domain 32D x 32D, drop centre 8D from inlet, base 32x32, Max level 6/7/8 = CPD 64/128/256
  (mesh PDFs i3/mesh_options/mesh_option{A,C,D,E}_cpd64.pdf). input rewritten in standard NGA2 layout (sections).
- Settings: film inversion, conduct_mixed true, conduct_dist false (user rule: neighbour fluxes into interfacial cells
  phase-to-same-phase only; all gas<->liquid exchange through relaxation), sigma 0.072, 4 D/U, checkpoint every 1 D/U.
- simulation.f90 changes: 32D domain; _nusselt monitor adds Drop dx/D, Lx/D, Ly/D (drop_shape: VF moments over uncovered
  cells of all levels, equivalent-ellipse axes) and Liquid energy per unit depth; truncate_theta on restart; key
  'Interfacial cell dump' (file *_interfacialcells_*.txt, offline_h.py updated); CTU alpha, Max steps now in input.
- Nu_D = Heat act/(pi k_g (Tinf-Tdrop)), k_g=0.023785; Heat act = all gas->liquid heat (relaxation is the only path).
  Plot: i3/post/nu_cpd.py -> nu_cpd.pdf (a: Nu_D vs tU/D per CPD, b: mean over 2-4 D/U vs CPD; CB 28.1). It reads
  i3/runs/inv_cpd*/ — repoint to the user's run folders.

## Results
- Old inversion (U_e assumed, rows incl. interfacial cells), CPD64 4 D/U (i3/runs/inv_cpd64): Nu_D mean 2-4 D/U = 7.1
  (0.25 CB). Not to be reused.
- [measured] Gas pressure waves near the drop: PG 72-135 kPa from t~0.75 D/U on (dynamic pressure 1.4 kPa), PL +-5 kPa;
  compression heats gas to 375 K -> interfacial-cell gas temperatures unreliable. Same with Film model off (not the
  inversion). Absent in session-2 hybrid run (sigma 1, conduct_dist on, 24Dx16D). Earlier "cool gas" explanation was WRONG:
  interfacial-cell gas is warmer than the BL profile predicts (median 0.65 vs 0.10 of the outer difference).

## PENDING (user decides)
1. Pressure waves: (a) find the source first, or (b) run the inversion series as is. Suspects (unproven): inlet fixes
   velocity+density+energy (reflecting), uniform initial liquid pressure vs potential-flow gas pressure (start 47-145 kPa).
   Do NOT run other film models or diagnostic variants without asking.
2. Afterwards: heat-delivery check (h x (TG-TL) uses interfacial-cell gas T), then CPD 64/128/256 figure.
# <<< end START HERE >>>

# Local thermal/chemical relaxation rates — resume note (2026-11-16, end of session)

Goal: compute the finite-rate inputs of the max-ent classes locally in each cell —
thermal rate `TRR` (ϑ, W m⁻³ K⁻¹) and chemical rate `CRR` (ν, kg s m⁻⁵) — for
`relax_igmix_max_ent_finite` / `relax_igmix_nasg_max_ent_finite`.

**Constraint from the user: NGA2 source is not modified.** Scratch work lives here; the one NGA2 addition is the
self-contained example `examples/counterflow_stag` (no `src/` changes). Implement the rate model in NGA2 only after an explicit go.

## Read first
- `local_rates.pdf` (12 pages): model, derivations, droplet-cloud test, Stefan flux, flow closure (exact counterflow +
  NGA2 counterflow runs, Sec. "Counterflow test in NGA2"), decisions. Source: `local_rates.tex`, `fig_setup.tikz`, `fig*.pdf`.
- `README.txt`: compile/rerun commands of the original drivers (droplet cloud, class runs).

## Model (decisions made 2026-11-16)
One sub-cell interface of area a_I per cell volume, a film on each side.
- ϑ = a_I h_l h_g/(h_l+h_g).
- ν = a_I j/F̂_C (secant), one scalar root for T_I: (h_l+h_g)(T − T_I) = L j(T_I).
- **Stefan mass-fraction flux** j = ρ_g k_m ln[(1−Y_v)/(1−Y_vI)], Y_vI from x_vI = p_s(p_l,T_I)/p_g; **pure vapor**:
  T_I = T_sat(p_g), j = h_Σ(T−T_I)/L. k_m = h_g/(ρ_g c_g) (Lewis 1).
- Conduction-limit films (floor): slab 3k/ℓ, inside sphere 5k/R, gas shell formula.
- **Flow films, per-phase strain** (replaces the single β_s, which fails for the gas by 4.5–10×):
  h_g = 0.57 Pr_g^−0.1 ρ_g c_g √(α_g a_g), h_l = √(2/π) ρ_l c_l √(α_l a_s), a_s = φ(K) a_l,
  K = √(μ_l/μ_g)(ρ_g/ρ_l)^{1/4}; φ(K) from the two-fluid similarity solution (1.08 at K=10 … 2.93 at K=0.3).
  In cells: a_g = ∂u_t/∂t in the **2nd row into the gas**, a_l = same in the **2nd row into the liquid**.
- Nucleated cells: a_I = (36π n₀)^{1/3} α^{2/3}, n₀ a case input.
- Split-remix: rates on the real cell, scaled by 1/vr for the reactor (whole-cell runs skip this).
- Keep M→T→C order until a dilute droplet case shows the cost (17 % at C_l/C_g ≈ 11) matters.

## Verified results
- Droplet cloud: rates within 4.6 % of a resolved reference; real class with ν per step: 0 failures, Δt/τ_C = 0.01–10.
- Stefan ν (`local_rate_mod.f90`, `stefan_nu.f90`): ν ≥ 0; → pure-vapor value to 7 digits; Fick vs Stefan 2.5–5 %;
  test B +2–3 % in ν, ≤ 0.8 % in progress; pure-vapor closed cell through the class (`class_pure.f90`): 0 failures, Δt-converged.
- Exact counterflow (`stag/counterflow.py`, `stag/sweep_K.py`): gas outer strain + Hiemenz constant ≤ 4 % for ρ_l/ρ_g ≥ 900;
  liquid interface strain + √(2/π) 1–9 % low.
- NGA2 counterflow (`examples/counterflow_stag`, 15 runs, Δx/δ_g = 0.5–8, VF₀ = 0.25/0.5/0.75, steady by t = 3.4/a_l):
  h_g from the 2nd gas row −5/+9 % (Δx ≥ δ_g; −16 % at 0.5δ_g); h_l from φ(K)·2nd liquid row −6/+18 %;
  interface-row strain unusable (0.92–4.2×). Caveat: the interface drifts −0.3…+0.5 cells toward a face in the discrete
  steady state, so row distances are approximate. Figures: `figCF1.pdf`, `figCF2.pdf` from `stag/fig_cflow.py`.

## counterflow_stag (NGA2 example)
- `python similarity.py input` writes `similarity.dat` (must match input ρ, μ); `make_input.sh label nx W cg cl VF tmax maxgrid`
  writes `input_<label>_nx<nx>_vf<VF>` (gas Mach 0.1: cg = 1.25·W, cl = cg/10); `python analyze.py` prints ratios.
- Profiles: `profile_cflow_nx*_vf*_W*.txt` (row strain, VF, exact strain per output); monitors `strain_*` and `simulation_*`.
- Cost: 512 cells, 52k steps ≈ 11 min on 4 ranks; coarse runs 1–2 min. Keep runs < 10 min foreground (no `&`, no background).

## Open
1. Go/no-go for implementing the rate model (ϑ, secant Stefan ν, conduction floor, per-phase 2nd-row strains, n₀) in NGA2.
2. Heat-side blowing factor ζ/(e^ζ−1) not included (estimated 0.3 % on j).
3. Dilute-droplet test of the M→T→C order cost.

## Paper notes
`papers/KEY.txt` maps the text extracts to papers. Sirianni & Re eqs. 24–25 (ξ typo), Pelanti 2022 eq. 84 (fit → `tauC`),
Maarek / De Rosa (erf layer, not transferable), Joubert (mobile liquid / rigid gas), Chang 2020 (We_c only).
Zotero: copy `~/Zotero/zotero.sqlite` **and** `zotero.sqlite-wal` before querying.


## Superseded 2026-12-14 (session 3): block "I3 validation ... 2 decisions pending"
Read: this block; rate_closure.tex/.pdf (theory + V1/V2, 4 pp); figures i3/figs/fig_I3_singlestep.pdf, fig_I3_dev_cpd64.pdf
(script i3/figs/make_figs.py). Older START HERE blocks: RESUME_history.md. All paths below are under ~/Desktop/local_rates/ unless absolute.

## PENDING DECISIONS (user decides at the start of the fresh chat)
1. Liquid conduction floor. film_coeffs (src/amrmpsolvers/amrmpcompstag_class.f90, select case near L3761) applies
   h_l=max(h_l,2k_l a_I/VF) only in film_hybrid; rate_closure.tex §3 puts the floor on the liquid film in every mode. In strain
   and inversion modes a resting liquid (our near-rigid drop, mu_l/mu_g=1e4) gives h_l=0, so R_T=0. Proposed fix: move
   hl=max(hl,hFl) after the select case (gas film unchanged). Blocks the strain/inversion single-step checks and series A.
3. Local heat-flux measurement. With conduct_dist, dist_share (amrmpcompstag ~L2296) splits the heat a gas face conducts into a
   mixed cell between its phases by heat capacity, so almost all of it goes straight into the liquid, bypassing the relaxation.
   Local Nu must count both paths. Options: (a, recommended) a diagnostic-only per-cell field in amrmpcompstag accumulating the
   liquid share deposited by dist_share (no effect on results, exact local q); (b) case-level liquid-enthalpy budget per theta bin
   m(c_p dT - v dp) over cells with VF>0, R-8dx<r<R+2dx (no src change; noisy at ~3 cells per 5 deg bin, needs 15 deg bins).
(Decision 2 taken: surface tension 0.072, already set in the case input; every run below used 1.0.)

## Case (examples/gas_over_liq_drop, untracked, reworked this session; Codex original in i3/codex_orig/)
User choices: rework this case (no new example); Re_D=3000; made-up fast liquid (NASG b=0: gamma 1.1, pinf 1.11e8, cv 3700 ->
rho~1000, c~350 m/s, cp 4070), mu_l/mu_g=1e4, k_l 0.6, sigma 0.072; default series strain+conduct_mixed+conduct_dist; CPD 64,
128, 256 only ("below 100 irrelevant"). Flow: D 1 mm, U 50 m/s (Ma 0.13), T_g 350, T_l 300, domain 24Dx16D, drop at 8D,
periodic y. CPD = 96*2^maxlvl/24 (Max level 4/5/6). Delta/delta99 = 0.72/0.36/0.18, so this series tests the resolved-to-
marginal end; the shock-drop's Delta/delta~4.5 would need Re~1e5 at CPD 128 (laminar front up to ~2e5) — possible later series.
Code: relax_igmix_nasg_max_ent_finite, PTrelax, R_M huge, R_C 0, relax_whole_cell=.true. (stored R_T = the cell's rate); R_T
field zeroed before every relaxation call when the film is on (stage T leaves R_T untouched where off). Keys: Film model
off|inversion|strain|hybrid (off = instantaneous T); Initial flow uniform|potential (u_pot*erf((r-R)/lambda), Bernoulli p);
Initial layer thickness; Refine band (xD, user tagger); Viscosity ratio; Liquid conductivity; Surface tension; Cut cell dump (t=0
dump, run with Max time 0); Diagnostic period. Outputs: monitor/<case>_theta.txt (36 x 5 deg bins, period averages: A, q_act,
q_pre, TL, TG, PG, n), <case>_nusselt (Heat/Nu act/pre, Area, Liquid energy). q_act = relaxation heat (dQ3+PL_after dVF)/dt
only: misses the dist_share path (decision 3).

## Results (labels)
- [verified] Single-step check, t=0, hybrid (i3/runs/t0_hybrid_cpd*, i3/offline/offline_h.py --grad-source discrete
  --normal-source solver --aI-source solver): solver R_T equals the tex formulas to 8.7e-6 in every cut cell at CPD 64/128/256
  (= table C(0) 0.49587 vs 0.495866); floor-set cells to 1e-16. Strain/inversion not yet checked (decision 1).
- [verified] Strain film inside a resolved shear layer: in liquid-corner cells (VF_l 1e-4..1e-2) row 2 lies in the layer where
  du_t/dn is 30-80x D_s; against the exact field the discrete gradient costs 8-31 % (CPD 64/128) and a <=1 deg PLIC normal error
  41 % (CPD 256). Hybrid: only 12/8/4 such cells; strain mode: every cut cell at CPD>=128 (to measure after decision 1).
- [verified] PLIC SD sums to 0.985/0.991/0.995 piD; up to 40 % low in gas-sliver cells where the interface is grid-aligned.
- [measured, preliminary] Developed hybrid CPD 64, sigma 1 (i3/runs/dev_hybrid_cpd64; 11074 steps, 24 min on 8 ranks, dt
  ~7.2e-9 set by CFLst): cut-cell gas equilibrated (T_g-T_l 3.6 K of 51 K; floor h_s~5300 W/m2K); relaxation path Nu_D 17;
  total liquid uptake (enthalpy budget, pressure corrected, t=3-4 D/U) Nu_D~39 (Churchill-Bernstein 28.1, developed 3D). Front
  15 deg bins 36, 46, 40, 33 vs BL march 54-47 (0.65-0.85, noisy); a stagnation-line flux estimate gives ~0.92. The resolved
  gas layer is thicker than Hiemenz (row 1 328 K vs ~337 K exact).
- [measured] Drop moves and flattens (sigma 1): at 4 D/U centroid +1.7 %D, front +3.8 %D, half-height +2.0 %D, ~t^2.
  Re-measure with sigma 0.072.
- [known issue] i3/post/nu_theta.py takes p0 from p_inf; Cp(stagnation)=1.13 (domain ~160 Pa above p_inf, outflow BC), so U_e=0
  near stagnation and the measured-U_e march fails. Fix: p0 = PG of the first bin.

## Costs, tools, next
Step time on 8 ranks: 0.13 s (CPD 64, 31k cells), ~0.19 s (128, 56k), ~0.35 s (256, 123k). With sigma 0.072, dt is acoustic
at 128/256: 4 D/U ~40 min (128), ~2.4 h (256: ask before a background run, arm a dt watchdog). macOS has no `timeout`; the
runner's perl alarm did not stop mpiexec (one 24-min call): kill by PID from a watchdog instead.
Tools: i3/offline/offline_h.py (--mode, --liquid-floor hybrid|all, --aI-source, --normal-source, --grad-source, --selftest
passes); i3/post/nu_theta.py (march from estimators/bl.py; verified Hiemenz 0.9917(Pr/0.7)^0.4, potential-flow separation
104.1-104.4 deg vs Terrill 104.45); i3/figs/make_figs.py.
NEXT: (1) decisions 1 and 3; (2) if approved: floor fix + diagnostic, rebuild, t=0 checks for strain/inversion (--liquid-floor
all); (3) series A strain+dist at CPD 64/128/256 with sigma 0.072, plus hybrid CPD 64 rerun; nu_theta.py with p0 fixed;
(4) series B (hybrid+dist, inversion+dist, strain+mixed, instantaneous T) at CPD 128; (5) I3 section in rate_closure.tex.
Workers this session: 2 driver-dev (case, offline/post scripts), 1 runner. Session ended at ~220k tokens.

## Superseded 2026-12-14 (session 2)
# >>> START HERE (2026-12-14): film model for R_T, R_C — implemented, validation next <<<
Fresh chat from here. First step: show the user the I3 design (rate_closure.tex, last section) and wait for approval.
Theory + verification: rate_closure.tex/.pdf (read first, 4 pp). Scratch tests: estimators/ (P2, V1-A/B in Python;
fortran/ drivers V1-C drv_local_rates.f90, V2 drv_film.f90, logs film_v2.log). Literature extracts: ~/Desktop/lit_extracts/
(Churchill1977_8VEQL3LB.md, Grosso2025_FULWDAIM.md).
User decisions: three gas-film modes kept as input options (inversion = user's Blasius wall-model idea, strain, hybrid =
max(strain, floor 2k/l)); R_M instantaneous; no interface-age (unsteady) correction for now; R_C=0 where J and Phi_C differ in
sign (option a, "keep an eye on it": counter nC_clip in monitor). Open user decision: turn on conduct_mixed+conduct_dist in the
shock-drop case with strain default (V1-B: strain+conduct_dist within 4-11 % at all Delta/delta; hybrid+dist overshoots 26 %).
Code (UNCOMMITTED, branch thermo, "implement" given 2026-12-12):
- src/thermo/relax_igmix_max_ent_finite_class.f90: fields hAl,hAg (film conductances a_I*h, <0 = off), nC_clip; film_on,
  film_evap (Stefan J, T_I by bisection, final J from the energy balance at the lower bracket end: finite at the boiling
  limit); film branches in apply (nucleation only if hAg>0), stage_kind, finite_step (R_T series, R_C=J/Phi_C or 0).
- src/amrmpsolvers/amrmpcompstag_class.f90: film_off/inversion/strain/hybrid constants, fields film_model, film_mu_l,
  film_mu_g, nC_clip (summed in get_info); apply_relax_splitremix(dt,time,R_C,R_T): cell-centred velocity Uc (ng=3),
  internal film_coeffs (PLIC normal oriented by barycentres, rows along the dominant grid direction, D_s and Howarth c from
  the surface strain tensor at row 2, Blasius inversion rows 1-2, liquid sqrt(2/pi) film with phi(K), floors), hAl,hAg/vr in
  the split-remix reactor; R_T optional field loaded/stored like R_C.
Verified: V2 film checks (J vs independent solve 1e-11, heat/mass at step start 0.5 RKdt, film-off output identical to before);
eos_relax maxent/finite pass (test_pelanti_ref 7.6e-6 FAIL is pre-existing, class relax_igmix_nasg_finite untouched);
amrcomp_impact_stag builds (scratch copy). NOT yet run in any AMReX case.
NEXT (I3): new example examples/film_cyl_stag (2D liquid cylinder, low-Mach crossflow, model pT = C off):
(1) single-step check with imposed potential flow: h_cell(theta) vs the offline strain estimator (law P) across CPD;
(2) developed runs at 2-3 CPD vs Frossling local Nu and Churchill-Bernstein (lower bound). Input keys to add: Film model,
Film mu_l/mu_g, Conduct mixed/dist. Case design (Re_D, viscosity/We to hold the shape) to agree with the user first.
Workers: the Sonnet driver-dev hit the weekly usage limit on 2026-12-13 mid-V2; the lead finished V2 (film_v2.log). Context
note: the 2026-12-12/13 session ended at ~330k tokens; keep the next one lean (read this block + rate_closure.pdf only).
# <<< end START HERE >>>


