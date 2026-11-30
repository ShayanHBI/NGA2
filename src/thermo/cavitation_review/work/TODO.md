# Cavitation-onset model: to-do list (goal: the model completed = theory + implementation + verification + validation)

Status keys: [ ] open, [~] in progress, [x] done, [-] dropped (reason).

## NEXT (fresh chat after 2026-11-28): FINAL MODEL = repo CNT p_cav(T) + pTg, lambda per liquid (pcav_model.pdf); read the top HANDOFF block
- [x] Sembian (lambda 0.22): cloud position at 228 and 456 cells/D, none at Ma 1.75; Field gelatine (lambda 2.175): vapour only at the focus at frame j; T dependence vs Herbert/Vlaisavljevich
- [ ] cavitation_review.tex to the final model
- [ ] repo inputs to the model keys (user OK needed)
- [ ] decide on the uncommitted NAGM / ke_dual repo changes
- [-] nuclei/growth/inertia prototype: shelved by the user (too complex)

## Older NEXT block (2026-11-27 night): read the "HANDOFF 2026-11-27 (night)" block; the user reviews the decisions made while AFK
- [x] 2026-11-27 night (user AFK, asked to decide and complete): bubble inertia (shared wall velocity, RP of the population) + inertial collapse + radii consistency; count rule (acoustic free-gas counts, central 1e7, band 1e6-1e8); B9 RP verification; B8/B4 rerun with one method; B10 2D property check; tex v8
- [ ] user review of the decisions; open: coherent-cloud overshoot of the spall pulse (A/dW 1.1-1.4 vs ~1), test 5 low

## Previous NEXT block (2026-11-27 evening)
1. [x] Gas-nuclei branch: Blake activation of a spectrum + s_max history + cohort moments at R_c (scratch prototype; tex Sec. 11, B6 verified 0D)
2. [x] Growth-limited relief (user approved, scratch): dispersed void w + bubbly_liquid EOS, frozen-exponential limiter, hand-over at 0.1, instantaneous collapse (tex Sec. 11.6, B7 verified vs independent 1D model, grid 0.3-1.1 %)
3. [~] 1D validation: Kedrinskii 2005 Table 6.2 (B8): form validated (duration dependence at N_g=1e7-1e8), magnitude not a priori (count unknown); spall with growth relief +0..3.3 MPa, gas nuclei inert in spall (B4)
   - [x] decision (made while user AFK, to be reviewed): count rule, tex Sec. 11.9
   - [x] json P_s method reproduced (spall_ps.py); spall table redone with one method (gate/quasi-steady/final)
4. [ ] Growth relief + bubbly wrapper into field_impact_stag and sembian_column_stag (scratch; they have NAGM+gas+ke_dual keys only); no long runs without asking; Sembian needs HPC resolution
5. [ ] Repo move: only when the user says the model is shown to work (user 2026-11-27: "don't move to repo")
6. [ ] Final tex (model section exists: Sec. 11; benchmarks B6-B8); commit only when the user says
7. [-] Reordered max-ent stages (T, C instantaneous + finite M): not needed for the current relief; still deferred
8. [-] Kiyama 2016 (silicone oil: out of scope); Sobral 2024 (no piston data, out of scope)

## Agreed scope (2026-11-26)
- Water under shock / drop-impact loading. Oils out of scope. Sobral 2024 column out of scope (not simulated).
- A minimal validation set: ideally one quantitative case that covers activation, relief and resolution.

## Steps
1. [x] V2 verification at 866 cells/D: 0.988 (w0=1 mm) and 0.973 (w0=0.5 mm) of the exact gain; tex table filled, recompiled (L4 entry corrected 0.980->0.979). Both runs finished at 18 us (focal minima unchanged); final monitors and run.log in data/verification/v2/L5_monitors; plotfiles (3.9 GB each) still only in scratch v2run.
2. [x] Read the Zotero pass-5 papers; literature_notes.md + tex updated (2026-11-26).
3. [x] Step 2 proposal (tex §10.1). Decisions: spall_stag yes; Sobral and oils out.
4. [~] spall_stag case (examples/spall_stag, untracked): built, Bogach test 2 at 4/2/1 um with lambda=1.
   - [~] Fix blocker: RELAX_BAD_GAS in the opening spall cavity. Cause (verified, evidence in data/validation/spall/cavity_crash_evidence): cell_ke uses face densities averaged over neighbours, so a vapour cell between liquid carries a KE share ~30x (median) to 3e4x its own 0.5u^2; the kinetic-energy defect of the liquid-dominated face CVs goes half to the vapour cell and by mass share to the vapour (1/rho_v amplification). Uniform translation is exact (gap test passes).
     - [x] Scratch prototype (2026-11-26, evidence data/validation/spall/ke_fix_prototype): mass weights FAIL (face CV emptied of liquid in one step, both cells vapour, ierr=3 at 4 um in 3/3 runs). Dual-face attribution (each face CV's residual split into its two normal dual-face contributions, each to the cell holding that dual face) WORKS: 4/2/1 um run to 2/2/0.5 us; E conserved 1.2e-12; W(t) unchanged before the cavity; gap residual 14 -> 1e-6 J/kg; water-air Riemann unchanged; no cost change in 1D. Large remaining vapour residual events are all positive (upwind dissipation of a departing liquid sliver, max TG ~590 K at 4 um, 393 K at 1 um).
     - [-] Dual-face fix in the repo: declined by the user (2026-11-26: do not change the flow solver).
     - [x] Repo change approved by the user: skip_bad_relax (split-remix leaves a cell unrelaxed on RELAX_BAD_LIQUID/BAD_GAS) + key 'Skip bad relaxation' in spall_stag (input set .true.), monitor columns 'Relax skipped'. Result: 2 um runs to 2 us (8 skips, dW 38.4); 4 um still dies at 442 ns on RELAX_DEGENERATE (both phases +1.46e7 J/kg, the hot partner of a skipped cold cell).
     - [x] 2026-11-26 user: skip switch reverted (solver file restored from git; spall case key, counters and input lines removed).
     - [x] 2026-11-26 user: fix spall in the scratchpad, flow-solver changes allowed there only. Scratch solver nga2ke (KE attribution : 2): 4 um 4/4 realizations to 2 us (dW 34.4-35.0 m/s); 2 um to 2 us; 1 um to 2 us (approved background run, done).
     - [-] Case-only fixes tested and rejected: 5 and 8 sub-iterations (die at 327-355 ns, worse); frame moving at 375 m/s (dies at 1.06 us in the deep cavitation zone, u_lab ~200 m/s). Spall needs a flow-solver change; parked (2026-11-26).
   - [x] 2026-11-26 scratch grid study, KE attribution 2, lambda=1 (evidence data/validation/spall/grid_study_lambda1; scripts spall_calib.py, spall_queue.py): pulses calibrated at 4 um (W0 within 0.2%, fine-grid slope ~4% steeper than target); free surface and front on 4 um faces. All 20 runs to t_m+100 ns, no relaxation failure; 1 um test 2 also to 2 us (cavity 697 cells, vapour 283-294 K).
     dW [m/s] 4/2/1/0.5 um -> Ps_ac [MPa] at 0.5 um vs exp: test 2 34.9/38.9/40.4/40.7 -> 30.5 vs 42.0; test 3 36.1/38.9/39.5/40.6 -> 30.5 vs 41.0; test 5 23.9/28.5/31.7/33.9 (NOT converged) -> 25.5 vs 46; test 6 48.2/44.9/42.5/42.2 -> 31.7 vs 44; test 7 45.9/43.8/42.8/42.0 -> 31.5 vs 39. Simulated true tension cap -29.5..-30.0 MPa in all tests (CNT lambda=1 p_cav -29.6 MPa).
     Result: lambda=1 underpredicts by 20-30 % (tests 2,3,6,7); weak rate dependence in both sim and exp. lambda~1.25 (tension ~ lambda^1.5) is a derived estimate, untested.
   - [x] 2026-11-26 lambda=1.25, test 2, 1 um (runs/lam125_t2_dx1): dW 57.83 m/s -> Ps_ac 43.4 MPa vs exp 56+-2 (42.0 MPa); true tension cap -42.2 MPa (lambda^1.5 estimate -41.4). Single test, single grid; lambda=1.25 is a one-point fit, not a validation.
   - [ ] Test 8 (amplitude, expected failure); test 5 at 0.25 um or its slow convergence explained.
5. [x] Read new Zotero papers (Coulombel thesis, Lin 2025, P. Lamas 2023 TIP4P/2005 cavitation line, Shen 2025, Gdansk 2006 presentation); check Coulombel & Denner 2026 and the thesis for Sobral-derived data; add what matters to the notes and tex.
6. [~] Validation experiment: recommended Bogach & Utkin 2000 spall (only in-scope quantitative onset data); acoustic (Herbert/Davitt) is the calibration of Psi, not a validation; Sembian = application. Update tex §10.1 after user agrees.
   - 2026-11-26: spall parked in the repo (needs a flow-solver change the user declined); being fixed in the scratchpad (item 4). Field, Dear & Ogren 1989 Fig. 5: the user runs the mesh study on the supercomputer later, 1024 cells/D expected converged (tex §11 spec); nothing to run locally now.
7. [x] Step 3 theory, 2026-11-26: tex new Sec. "Activation and relief: theory" (sec:theory, after the plan); drivers D1-D3 in data/step3 (build.sh, outputs *.txt).
   - D1: CNT J0, B recovered from get_p_cav at two Vtau = direct formula; steepness m=2ln(J0 Vtau)=105 (all T, lambda). Herbert xi = m; Herbert type-I form (Gamma0=n0 kT/h, his eq. 15) gives m=49.6, matches measured xi 43-48.
   - Count functional: converges iff a*m<d; Sembian a=0.45-0.65 -> intrinsic population needs a converged peak; gas nuclei marginal (m=3) or fail (m=5.2). Statistics remove Vtau, not the mesh dependence.
   - D2: prefactors settled: 0.353 = const Rdot to 10 % relief, 0.760 = const Rdot full, 1.065 = Rdot(current s) full; RP inertia 1.05/1.10 t_r for 90/100 %; viscous start-up 1.0-1.2 ns at 30 MPa.
   - D3: NAG moments close exactly (1e-13 vs cohorts); s_max analytic within 0.8 %. Bogach at acoustic calibration: CNT 33-34, type-I 35-39 MPa vs 39-46 (instantaneous 1D: 30.5-31.7). lambda fit with NAG 1.167 (vs 1.25 instantaneous). Finite population n0 needed for Stan ns (111-171 MPa vs 137-152). Sosikov 0.7 C rate dependence not reproduced.
   - Framework: relief = finite M with lambda_M=4 pi M2 sqrt(2/(3 rho_l |F_M|)); needs T, C instantaneous at fixed volumes before/with a finite M (reverse of M->T->C). Design question for step 8.
   - 2026-11-27 user decisions: (1) activation law = Herbert type-I (finite sites, Gamma0=n0 kT/h); (2) calibration: asked which fits the model criteria (answer: acoustic, spall stays the validation); (3) reordered stages (T, C instantaneous at fixed V, finite M): deferred to a dedicated session; (4) user wants the exact code changes shown (KE fix diff in data/validation/spall/ke_fix_prototype/solver_vs_HEAD_2026-11-27.diff).
   - D3d (data/step3/nag_herbert.*): type-I calibrated on Herbert's own data (Vtau=1e-20 m^3 s, Sigma=1/2, P_cav=-24+-2 MPa, m=39.4): Bogach 26-31 MPa vs 39-46 (about -35 %); Stan rates 101-170 MPa vs 137-152.
   - 2026-11-27 user: no model constant may be tuned by running the simulation; per-problem choices only like EOS selection (water data). lambda=1.25 spall fits are therefore not a model.
   - 2026-11-27 scratch: CAV_NAG = class table of the 0D NAG peak tension vs (T, edot) (matches integration within 0.25 %, D4), edot = cell div u. Test 2, 1 um, lambda=1 a priori: dW 33.4 (25.0 MPa), tension cap -22..-24 MPa = static-limit threshold. FAILED: tension plateaus have div u ~ 0, the threshold needs the loading history. Next: transported nuclei moments (history) -> flow-solver change.
   - [x] 2026-11-27 NAGM prototype (scratch; tex sec:th_nagm; data/validation/spall/nagm_prototype incl. diffs): nuclei moments as 4 passive liquid species, gate (4pi/3)M3>=s/(mK), a priori lambda=1 + Herbert n0. Spall Ps 39.6/36.9/25.7/42.7/40.5 vs 42/41/46/44/39 (tests 2/3/5/6/7, 2 um); test 2 1 um 39.5. E, mass 2e-12; W(t) unchanged before cavitation (0.07 m/s). Test 5 pull-back not grid converged (as with CNT). Cost 1.6x.
   - [x] 2026-11-27 moved to the repo (user approved): amrmpcompstag ke_dual (normal + edge dual faces, Ex/Ey/Ez corrections) and nag_hist; relax_igmix_sg nag_coef/nag_rate (T table); material%add_species; spall_stag NAGM + 'Kinetic-energy dual faces' keys; spall_stag input synced (NAGM, dual faces, calibrated test 2, 2 um).
     Verified: 2D identity (field_impact_stag, round-off), 2D fields on/off within 0.16 % max; repo vs prototype 1D bit-identical to activation. Benchmarks with repo build in tex sec:bench (schematic, setup, W(t), x-t, P_s table, 0D curve). Test 5 low and sensitive (30.5 vs 46 MPa).
     Open: NAGM keys only in spall_stag (not field/sembian/amrcomp cases); C/F AMR interfaces of the dual-face fluxes not tested beyond the 2D field run; commit when the user says.
8. [ ] Design of the model implementation (activation + relief in the relaxation classes, input keys); approval; implement; verify in standalone drivers.
9. [ ] Validate on the chosen case(s) (spall), then Sembian with the full model.
10. [ ] Step 4 (on "go"): HPC mesh-study diagnostics of tex §11.
11. [ ] Final tex: model section with properties, validity, V&V results; HANDOFF.md update when asked.
