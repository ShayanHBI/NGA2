# Staggered solver port (`amrmpcomp`) — handoff

Renamed 2026-12-22: the staggered solver is now `amrmpcomp` (was `amrmpcompstag`; the collocated `amrmpcomp` is removed) and the examples lost their `_stag` suffix (`counterflow_stag` is now `amrcomp_counterflow`). Existing outputs were renamed the same way (no `_stag_`).

Started 2026-11-12. Read this first in a new chat; it covers everything since the request to port Chase's staggered solver.
§10–§12 were added later on 2026-11-12 (pressure wiggles and IC ramp, pTg diagnosis, evaporation-front validation).
§13 (2026-11-13): validation scope and the ordered task list. **Resume from "RESUME HERE" at the end of §13.**
§14 (2026-11-14): dodecane shock tube pTg against Pelanti 2022 / Saurel 2008 / Sirianni & Re 2026 (EOS fix, noise, p_cav, mesh study).
§15 (2026-11-15/16): water cavitation tube `examples/cav_tube`; pure-liquid noise = solver acoustics; 1 m tube to 3 ms with wall band + non-reflecting ends. **For cav_tube, resume from "RESUME HERE (end of 2026-11-16 session)" in §15.**


> **History:** every earlier section (numbering unchanged) is in `staggered_port_history.md`, a verbatim copy of this file as of 2026-12-12. Read it by section (grep the heading) only when a block below cites it.

## 15. Water cavitation tube `examples/cav_tube` (2026-11-14/15)

### RESUME HERE (end of 2026-11-16 session) — start the new chat from this block
**State.** The 1 m tube (Pelanti geometry) runs to 3 ms with pTg. Done: `input_small` crash diagnosed, wall liquid band and
non-reflecting ends added (case only, no `src/` change), 3 ms run, Fig. 4 comparison, vapor budget.

**Inputs in `examples/cav_tube/`.**
- `input` (user's working copy) = 1 m, 5000 cells (dx 0.2 mm), x0 0.5, Max time 3e-3, output 1e-4, checkpoint 1e-3, pTg, whole-cell,
  seed normals, p_cav 1e30, Tstol 0, Tctol 0, Max dt 6e-8, `Wall liquid fold : .true.`, `Wall liquid band : 15`,
  `Non-reflecting ends : .true.`, `Run label` empty → output `amrviz/cavtube_relax_pTg` (the 3 ms run below).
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

Viz copied to `amrviz/cavtube_relax_pTg_{foldoff,foldon,nrends}` (each with `input_used`).

**3 ms run (user, `input`, 8 ranks).** dt 6e-8 throughout, 0 unrelaxed cells; ends at 1.967 m/s after 0.319 ms, P 47.2–48.3 kPa;
`WallFold dm` 3.1e-16 kg at 3 ms, linear. Cavity: 70 cells with α_v > 0.5 (4 exactly pure, hence the low "Gas cells" probe);
trace vapor elsewhere 0.0024 mm. Centre P 47.3 kPa: the liquid next to the cavity is cooled by evaporation to 352.4 K, p_sat(352.4 K) ≈ 47.2 kPa.

**Fig. 4** (`cav_tube_pTg_nr_fig4.pdf`, also `_fig5`): qualitative only. Ours: waves left at 0.319 ms, p = p_sat everywhere,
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
Earlier: `interp_rhoe` (amrmpcomp, opt-in), `Velocity ramp width`, viscosities after `amr%regrid`.
Scratch (temporary, session 28201e64): `bc_diag/` (instrumented build, `bcdump_00[45]`), `fold_test/{off,on,nr}` (short-tube
inputs, `prof.py`), `budget/make_budget2.py` (budget PDF), `vapor_budget_1m.py` (`tests/vapor_budget.py` pointed at the 1 m run).

