# Cavitation-onset paper — working handoff (started 2026-11-28)

START HERE in a new session. Then read `LITERATURE.md` (detailed literature review) and `paper.tex`.
Older material (`../HANDOFF.md`, `../cavitation_review.tex`, `../pcav_model.tex`) is history: use it for data and run locations, NOT for structure or conclusions.

## Task (user, 2026-11-28)
One journal-style paper (JCP / IJMF / JFM / PoF style) with two cavitation-onset models for NGA2, tested on cheap benchmarks with both models:
- Abstract written LAST.
- Intro: (1) cavitation physics and experiments with their relations/correlations; (2) modelling/CFD incl. drop studies with naive onset criteria; (3) gap and contributions.
- Methods: Model 1 (threshold, CNT p_cav(T)) and Model 2 (transported nuclei population): derivation, assumptions, validity, inputs, outputs, citations.
- Results: benchmarks with both models; mesh study with pT relaxation BEFORE any cavitation run; no fitting on under-resolved grids; honest limitations.

## Decisions given by the user (2026-11-28)
- Background runs allowed this session: <=10 cores, <=6 h per run. Check for orphaned `nga2` processes after a crash.
- lambda (Model 1): a priori from independent threshold data of the water class; benchmarks are predictions. For unknown liquids (Field gel, Sembian water): only the lambda range implied on CONVERGED grids, labelled "inverse".
- Model 2 code: scratch prototype; port to repo (uncommitted, runtime key default off) only at the end if conservation / no-change-when-inactive / cost are shown. Leave the existing uncommitted repo changes (NAGM, ke_dual, add_species) alone.
- Target water for production drop runs: lab water (deionised/distilled, air-equilibrated).
- Point the user insisted on: a pointwise threshold is grid independent; the earlier "lambda valid >=228 cells/D" came from an unconverged focal tension. Never fit lambda on an unconverged tension field.

## Names (my choice; user may rename)
- Model 1: kinetic cavitation-threshold model (KCT): p_cav(T) from CNT with De Andrade's Psi(T), one constant lambda, instantaneous pTg after onset.
- Model 2: transported nuclei-population model (TNP): intrinsic nuclei (Herbert type-I sites + homogeneous branch) + free gas nuclei (Blake activation of a spectrum, peak-tension history), inertial growth (common wall velocity, population Rayleigh–Plesset), growth-limited relief through a dispersed void (bubbly-liquid EOS), hand-over to pTg at void 0.1.

## Benchmark plan (cheap first)
| ID | Case | Type | Both models? | Data |
|---|---|---|---|---|
| B0a | p_cav(T), 0–90 C | 0D | yes (M2 slow limit = M1) | Herbert 2006, Vlaisavljevich 2016, Briggs 1950 — check which data De Andrade fitted Psi to (independence) |
| B0b | constant strain-rate ramp, peak tension vs rate | 0D | yes | Bogach 2000 (us), Stan 2016 (ns) |
| B1 | smoothed cavitation tube (two-sided expansion with tanh velocity, physical loading rate) | 1D verification | yes | none: grid convergence, conservation |
| B2 | planar spall, Bogach tests 2,3,5,6,7 | 1D | yes | Bogach Table 1 |
| B3 | free-surface pulses, Kedrinskii Table 6.2 | 1D | yes | thresholds vs duration |
| B4 | Field 1989 drop on wall (12 % gelatine, 110 m/s), planar 2D | 2D | yes, after pT mesh study | frames i, j; gelatine threshold a priori from Maxwell 2013 (-27 to -28 MPa) |
| B5 | Sembian 2016 column | 2D | discussion only | focal tension not converged at <=456 cells/D (existing data), needs ~1e4 cells/D |

## Run status (update as runs finish)
- Field pT mesh study (Model 1 build + scratch-only PLMIN/TPLMIN plotfile fields): `runs/field/pT_L{2,3,4}` (128/256/512 cells/D, Max time 11 us). First launch used the repo input's `Max dt 2e-9` (caps dt far below CFL; L4 ~15 h) -> killed; relaunched 2026-11-28 ~11:35 with `Max dt 1e-7` (CFL 0.5, dt ~ dx, as the old p study). Use the same numerics for all Field cavitation runs.
- Kedrinskii 1D (`runs/ked`): Model 2 final (with `Bubble kinetic energy : .true.`) at N_g=1e7, T=2.9/4/6 us x 8 amplitudes; pT no-cavitation runs (P=1, 6.5 MPa) for the Model 1 inverse. Old Model 2 scans (no micro-inertia) for 1e6-1e9: `../work/data/validation/kedrinskii/inertia_2026-11-27/scans/scanZ.txt`.
- Spall 1D (`runs/spall`): test 2 off/keb: micro-inertia energy changes nothing measurable (P_s 41.5 both; A/dW 1.37 vs 1.38). Reason: pressure of a liquid depends on e only through Gamma*E_b ~0.3 MPa. Kept on as the energy-consistent form. The spall-pulse overshoot/ringing is the coherent single-wall-velocity cloud mode -> stated limitation.
- Old p-relaxation Field monitors (L2-L4): `../work/monitors/`.

## Model 2 change made in this session
- `bubbly_liquid_class.f90`: optional micro-inertia energy E_b=2*pi*rho_l*(M3+G3)*U^2 per mass is subtracted from e in all (rho,e) calls and added in the inverse calls (Gavrilyuk & Saurel 2002); key `Bubble kinetic energy` (default .false.), indices passed at initialize (iM3=4, iG3=9 if gas nuclei, iU=ns-1). Wired in spall_stag, field_impact_stag, sembian_column_stag (scratch). Copies in `bin/m2_src/`.

## Writing status
- `LITERATURE.md` (merged page-checked review) and `refs.bib` (93 entries) done.
- `sec_intro.tex`: delegated to a writing agent (check it exists / review it).
- `sec_methods.tex`, `sec_results.tex`, `sec_conclusions.tex`: placeholders.

## Code / builds
- Model 1 Field exe + source: `bin/field_m1.exe`, `bin/field_m1_src/` (repo code; case adds PLMIN/TPLMIN).
- Model 2 tree (scratch, may be wiped): `<scratchpad>/nga2m` = repo src + `../work/data/prototype_nga2g` + `prototype_nga2h` overlays (identical to the 27 Nov prototype). Rebuild: copy repo src/tools + 3 cases, rsync the two overlays in that order, `make -j10 NGA_HOME=<tree>`.

## Literature
- Agents wrote `lit/notes_physics.md` and `lit/notes_modelling.md`; merged into `LITERATURE.md`. PDF index: `lit/pdf_index.tsv`; extracted texts `lit/text/`.

## Status 2026-11-28 ~11:50
- Vtau for both models = 8.65e-17 m3 s (De Andrade V0*tN; lambda=1 reproduces their fit, -28.65 MPa at 20 C). Old runs used 2.4e-18.
- A-priori lambda (Maxwell 2013): distilled 0.96-0.99, tap 0.94-0.95, gelatin 0.95-1.02. Used: spall 0.96, Field gel 0.97 (band 0.95-1.02).
- Written: sec_intro.tex (agent, reviewed), sec_methods.tex (models + numerics), sec_results.tex 4.1 (0D) and 4.5 (Sembian non-convergence). Fig figs/fig_0d.pdf (scripts/fig_0d.py from scripts/0d/*.txt).
- Prepared, not yet launched: runs/field/{KCT,TNP}_L{3,4} (pTg; KCT lambda 0.97; TNP intrinsic only, growth+inertia+micro-inertia). Launch after the pT mesh study; check that CFL dt (Max dt 1e-7) is stable with pTg.
- Prepared, not yet launched: runs/spall/{KCT,TNP}_t{2,3,5,6,7}_lam0.96, t2 lam 0.94/0.99, t2 dx4/dx1 grid study. Analysis: scripts/spall_ps.py (analyze, pulse).
- Kedrinskii analysis: ../work/data/validation/kedrinskii/ked_analyzeG.py <prefix> (phi thresholds); pT runs give min p_l for the KCT inverse.
- Field analysis: scripts/field_pmin.py (first threshold crossings from monitor/impact; PLMIN fields in plotfiles).
- CPU: M2 Max, 8 performance + 4 efficiency cores: keep total ranks <= 8-10 or jobs slow to E-core speed.
- 11:50: background queues (scripts/queue.sh A-D) chain: A pT_L3 -> KCT_L3 -> TNP_L3; B TNP_L2 -> KCT_L2; C pT_L4 -> KCT_L4 -> TNP_L4; D (after 30 Kedrinskii runs) all spall dirs. Each finished run has run.log ending 'finalized' (+ 'done' file). If a session restarts, check which dirs lack 'done' and relaunch with the same command lines.
- Field Model 2 exe now writes liquid species to plotfiles: Yl_nagM0..M3, Yl_nagSmax, Yl_bubVoid, Yl_bubVel (scaled: M_k = Yl*RHOL/sc_k, sc=[1e-20,1e-12,1e-4,1]; void alpha = RHOL*Yl_bubVoid/1000; U = 100*Yl_bubVel).
- pT 128 cells/D result: min PL -101.1 MPa at 9.58 us (axis, y=6.2 mm); first p<-26 MPa at ~6.3 us off-axis (|x|~4.3, y~5.1-6 mm); region PLMIN<-26 MPa: 0.6 / 3.6 / 11.4 / 14.7 mm2 at 6.72 / 7.72 / 8.72 / 9.72 us (scripts/field_map.py).
- 12:00 BUG FOUND + FIXED (Model 2, scratch): the solver clips liquid mass fractions to [0,1] (transport face reconstruction l.2294, EOS composition l.1371, primitive Yl l.1460 of amrmpcompstag). The wall velocity was stored as y=U/100 -> U capped at 100 m/s and all negative (collapse) values clipped to 0 in transport/EOS. First 2D TNP run (TNP_L2_clipU_failed) blew up at 9.52 us (Umax=Inf) with 958 cells near void 0.1 and |U|max=100 exactly. Fix: U stored as two non-negative species bubVel (U+) and bubVelN (U-), cu=1000 m/s (solver nag_history qu/qn, void_to_vf, bliq iU/iUn, cases add ['bubVoid','bubVel ','bubVelN'], iw=ns-3). All earlier TNP 1D results (27 Nov prototype and today's spall off/keb test) carried this clipping (U>100 m/s at 40 MPa spall tensions!). All TNP runs are being redone with the fixed exe (bin/spall_m2.exe, bin/field_m2.exe rebuilt 12:00).
- Kedrinskii queue restarted (pT first, then M2) with the fixed exe; TNP_L2 rerun then KCT_L2 (one background chain).
- 12:15 SECOND 2D failure (TNP_L2_ringing_failed, after the clipping fix): blow-up at 9.61 us at the focus; plotfile shows cell-to-cell checkerboard (U sign flips, M0 jumps decades, PL +-30 MPa). Cause: fixed-volume reactor = undamped oscillator, omega_c^2=4 pi K (M2+G2)^2/(rho (M3+G3)), period ~25 ns ~ CFL dt. Fix (model part, in methods): if K*4pi(M2+G2)*max(|U|,v)*dt > s (relief faster than the step) -> void_to_vf + p_cav=huge -> instantaneous pTg relief (KCT limit). bin/*_m2.exe now = switch version (also *_m2_fast.exe). Spall t2 with switch: Ps 40.6 unchanged; spall pulse A/dW 1.36 -> 0.72, ring 50 -> 15 m/s (measured ~1, no ringing). Kedrinskii M2 runs done before 12:15 (16 dirs) used the no-switch exe: rerun them as M2s_* to show equivalence.
- 14:40 Writing: sec_results has 4.1 0D, 4.2 spall (final), 4.3 Kedrinskii (N 1e6/1e8 bands pending: red tbd), 4.4 Field (512-cell model runs pending: red tbd), 4.5 Sembian. Figures: figs/fig_0d, fig_spall, fig_ked, fig_field (scripts/fig_*.py; fig_field.py arg 4 = model level, rerun with 4 when KCT_L4/TNP_L4 finish). Still to write: conclusions (sec_conclusions.tex), abstract (last), a short "cost" paragraph, and the discussion of what to use for lab-water drop runs.
- Field pT converged: focal -101.1/-111.5/-116.1 (Richardson ~-120), t(-90) 9.37/9.31/9.31, t(-25) 6.24/5.32/5.09 us, area<-26 at frame i 11.4/11.8/11.8 mm2; max tension before frame i 59/63/65 MPa.
- Spall grid t2: TNP 39.0/40.6/39.9 (4/2/1 um), KCT 23.9/26.1/27.6.
- 14:25 queue C replaced: after pT_L4 'finalized', KCT_L4 and TNP_L4 run in parallel on 5 ranks each (one background job). sec_conclusions.tex drafted (update numbers if L4 model runs change them).
- 15:00 Repo port: diff ready at bin/m2_src/tnp_scratch_vs_repo.diff (TNP-only; repo-vs-scratch spall difference = run-to-run RNG nondeterminism, verified by a repeat run). Plan: apply at the end (after L4 runs), build repo cases, rerun spall KCT/TNP t2 for regression.
- 15:25 REPO PORT DONE (uncommitted, thermo branch): applied bin/m2_src/tnp_scratch_vs_repo.diff to the repo working tree (amrmpcompstag_class.f90, relax_igmix_sg_class.f90, thermo/Make.package, new thermo/bubbly_liquid_class.f90, examples spall_stag / field_impact_stag / sembian_column_stag simulation.f90). Backup of the pre-port files: bin/repo_backup_pre_tnp/ (copy back to revert; delete src/thermo/bubbly_liquid_class.f90 and its Make.package line). Inputs not edited; all new keys default off (Cavitation model : NAGM + Cavitation relief : growth + Bubble inertia + Bubble collapse : inertial + Bubble kinetic energy; Gas nuclei density/exponent/min radius/max radius). field_impact_stag also writes PLMIN/TPLMIN and the liquid species to plotfiles.
- Repo build check: spall_stag, field_impact_stag, sembian_column_stag, amrcomp_impact_stag compile against the repo; no .mod in src. Regression spall t2: repo exe = scratch exe (KCT 26.1, TNP 40.6 MPa; PLmin identical).
- 17:00 Field L4: KCT_L4 analysed (cavity volume converged 0.223/0.237/0.247 mm2 at frame i, see results_log "Field L4"); TNP_L4 aborted at 6.12 us (singular inertial collapse of empty-cavity populations, likely) -> TNP Field converged only L2-L3 (9 % volume). Text, caption, conclusions updated; fig_field.py: args `runs/field img out 4 3` (KCT level, TNP level), hole-filled drop mask. Abstract written. Paper compiles, 48 pp, no tbd, no undefined refs. Open: bounded collapse closure for TNP (gas content / acoustic radiation).
