# Relaxation framework: file map
- HISTORY.md (summary of the work, limits, settled points, facts for reruns), HISTORY_detail.md (session records; "history" below means this file), backups/handoffs_retired/ (old handoffs, evaluation, restructure plan).
All paths in ~/Repositories/NGA2/src/thermo/relaxation_framework/.
- main.tex (elsarticle, \input of sections), notation.tex (macros: \Fhat \Ftil \xl \xtl \muh \Kc \Sc; add
  macros here only), ref.bib, main.pdf (last build).
- sections/: nomenclature, intro, transport, thermo, stiffness, maxent, coupled, algorithm, verification, thermal_rate, app_nasg,
  coupled_faces, chemical_rate, vapor_faces, validation, app_nucleation, app_phase (drafts, all \input); gas_flow, conclusions.
- notation_table.md: Table A = coupled-note symbols, Table B = old max-ent symbols → coupled equivalent. Where it
  differs from the decisions below, the decisions win.
- Literature extracts: ~/Desktop/lit_extracts/<Author><Year>_<id>.md. backups/: copies before each session.
- drivers/ (coupled scheme + verification logs; drivers/coupled_faces = session 7 driver, build in a scratch dir), CODE_NOTES.md (code facts), C1_LABEL_MAP.md (old→new tex labels, for repo pointers).
- drivers/thermal_rate/, chemical_rate/, vapor_faces/ (one-cell step with C on: vfc_f90/): contents in history, last block.
- drivers/stefan/ (s23, s25): chk_crossing_columns.py, chk_crossing_mass.py, results_smoke.txt, noII.patch, trace_subit.patch, chk_y_uniformity.py, stefan_ref.py, ref_inertia.py (s29, reference with T_sat(p_I)), chk_inertia_coupled.py (s30, the same with the liquid momentum solved together, against the runs).
- drivers/interfacial_faces/ (s24): patch, network tests, test_response.f90, chk_y.py; list in history, last block.
- drivers/drop_vap/oned_eos/ (s28): 1D drop with EOS density (one.py, results .npz; link drp_fast.ref there first). eos_ref.py (s29) writes the EOS-density reference. drivers/stream_drop/: wb.py (wet bulb, Sh), mk.py (first inputs), shape.py, layer_sensitivity.py (s29).
- drivers/nonlocal_M/chk_M.py (s17, M with the faces); sections/nonlocal_mechanical_relaxation.tex = the user's note on non-local M (not \input).
- refs/: heat_flux_note.pdf (advisor's note, the ONLY source from him) + advisor_note_extract.md; refs/old_film_closure/
  (local_rates_old, rate_closure tex/pdf: our failed film closures, phi(K) table cited in amrmpcomp l.3741).
  refs/local_rates/: sources and notes of the former folder ~/Desktop/local_rates that existed nowhere else (superseded: two-film rates, stag/ = script of the phi(K) table, estimators, lr_*.tex, i3/ = scripts, case source and inputs of the old film runs, no run output). Paths inside these notes are the old ones.
- s30: drivers/profile_shape/ (prof.py exact layers, coarse.py, coarse2.py coarse 1D mesh, RESULTS.md); drivers/gas_velocity/ (vel.py, vf.py stored fields, slow.py 1D, RESULTS.md); drivers/gas_supply/ (supply.py options A, B, C, exchange.py option C in detail; import the profile_shape scripts); design/gas_supply.{tex,pdf} (design note).
- s31: drivers/gas_supply/oblique/ (2D test of option C on a mesh oblique to the interface: SPEC.md, oblique.py, diag.py, diag2.py, xcheck1d.py, RESULTS.md).
- s31: design/modeled_face_flux.{tex,pdf} (derivation); drivers/gas_supply/oblique/value.py (its checks); drivers/gas_supply/modflux/ (2D test: SPEC.md, modflux.py, diagsplit.py, fitdiag.py, RESULTS.md; imports ../oblique).
- s31: drivers/gas_supply/dropfit/ (outer-flow fit on the stored stream drops and on a sphere: SPEC.md, dropfit.py, conduct.py, RESULTS.md; writes cache/). modflux/fitdiag.py and diagsplit.py need modflux/nscache/, written by the first run of modflux.py; run them in a scratch copy of drivers/gas_supply/.
- s32: design/missing_flow.{tex,pdf} (missing flow from the solver's own fluxes, exact in 3D; replaces the erf estimate, eq. (7) of modeled_face_flux); drivers/gas_supply/missflow/ (SPEC.md, missflow.py, results.txt, RESULTS.md; run in a scratch copy of drivers/gas_supply/).
- s32: drivers/gas_supply/newcases/ (the one 2D test on new cases: SPEC.md with the rule, newcases.py, oldfull.py, RESULTS.md; run in a scratch copy of drivers/gas_supply/).
- s32: design/low_gas.{tex,pdf}, drivers/gas_supply/lowgas/ (cells that pass more gas than they hold); design/PROTOTYPE_SPEC.md (gas supply step in a scratch copy of the solver: decisions, stages, tests).
- s32: drivers/gas_supply/tools/ (gas_supply_tools.f90 and its checks: stage 1 of the prototype).
- s32: drivers/gas_supply/excess/ (profile conduction, correction of the new-case test); drivers/gas_supply/solver_copy/ (changed solver files of the prototype, not in the repository).
- s33: design/bounded_value.{tex,pdf}, drivers/gas_supply/bounded/ (face value that stays in the range of the gas: SPEC.md, bval.py, test_profile.py, test_twopoint.py, RESULTS.md); drivers/gas_supply/lowgas/lowgas_rule3.py, rule3.log (end value on all outflow faces).
- s37: drivers/chemical_rate/lev/ (tab_cr_mod with the Leveque profile), drivers/profile_shape/leveque_check.py, drivers/gas_supply/solver_copy/runs/still_flat/ (still drop), backups/session37_tex.
- s38: drivers/impact_3d/ (gas supply step in the 3D impact case: patch against the ported tree, inputs, monitors, RESULTS.md with the plan for the negative Y_v), backups/session38_tex. s36: drivers/{hot_plane,impact_coupled,merged_solver} (ported in s38).
- s40: drivers/evap_1d/ (case 1: derivation and results RESULTS.md, evap_ref.f90 + evap_check.f90, design.py, case/ source and inputs, runs/ monitors and profiles, errors.py). Old handoff: backups/session40.
- s46, s47: drivers/coupled/repo_class/ (verification drivers on the repository class: build.sh, drv_verif, drv_coupled_proto with T1 to T8, drv_ent, make_verif_figs.py, logs/); drivers/drop_vap/d2_x30/ (drop at density ratio 30: RESULTS.md, inputs, references, coarse-run monitors); backups/session47.
