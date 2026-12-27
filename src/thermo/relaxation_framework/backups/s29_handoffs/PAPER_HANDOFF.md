# Relaxation framework document — HANDOFF

Rule: update before a session's context runs out; finished-session detail goes to PAPER_HANDOFF_history.md
(read by section, on demand). Last updated 2026-12-23.

## START HERE (2026-12-23, after session 28)
**CHAT RULE (user, 2026-12-22): never write long reports in the chat. At most 10 lines per message, no tables; details go in files, the chat gives result, path, next step.**
Goal (user, option 2, unchanged): one coupled finite-rate NON-LOCAL step for heat and mass. It is in the code (uncommitted), with the fix of the faces between interfacial cells (II faces), and runs in examples/stefan, drop_vap and gas_over_liq_drop.
Working mode: no commits. The user runs the cases; tests only as short foreground runs in a scratch copy.

### Stefan runs (to 5 ms, t0 = 0.826 ms)
- Position error against the rho_v*T constant reference: nx16 +0.31 %, nx128 +0.26 % at 5 ms. nx32 only to 1.5 ms, nx64 not run.
- NO GRID CONVERGENCE: at 1.5 ms +0.54, +0.52, +0.50 % (nx 16, 32, 128), orders about 0. The common error builds up mostly in the first 1 ms, then fades: a start-up error, CAUSE NOT FOUND.
- Weak test of resolution: the profile is almost linear (Ja 0.1).

### d^2 drop, examples/drop_vap: 16+2 DONE (session 28)
- drp_b16_l2 ran to complete vaporization (t 222.27 us, step 5648) and stopped at the next regrid, before Max time: correct. A last frame is now written at that exit (frame 24).
- d2.pdf, d^2 against the constant-density reference: at most +0.021, late by 7.6 / 3.7 / 2.2 % in time at d^2 0.5 / 0.1 / 0.01. T_I within 0.4 K.
- Against the 1D model with the EOS density (drivers/drop_vap/oned_eos/): within 0.5 % in time for d^2 0.7 to 0.02. Not yet drawn in d2.pdf.
- The PLIC area stays about 18 % low (0.80 to 0.87) for nearly the whole run, so the match does NOT validate the area. Traced, no fix: AREA_LOSS.md.
- `Relaxation type : pTg` = old local relaxation: give it a `Run label` or it overwrites the coupled run.
- One grid only. Max dt per grid and costs: history, "Moved 2026-12-23 (session 28)".
- Restart pitfall: checkpoint 2.22350E-04 has only level 0 and cannot be restarted; use 2.00003E-04.

### Drop in a stream, examples/gas_over_liq_drop, `_cfm` cases: MODELED LAYER, IN PROGRESS (session 28)
- Purpose (user): validate the modeled layer, run resolved AND modeled. Sh against Ranz-Marshall. Setup, start-up fix, numbers: that folder's validation_handoff.md, START HERE.
- Re 1000 modeled, done to 20 D/U: 25 cells/D within 2.5 % of Ranz-Marshall after 4 D/U (Sh 18.5 to 17.7, reference 18.0); 10 cells/D 10 to 14 % low. 0 failed cells.
- NOT YET SHOWN that the model helps: no resolved run exists.

### Next steps
1. User runs input_Re1000_cpd10_res_cfm (about 25 min), then _cpd25_res_cfm (about 3.5 h). Plot with plot_Sh.py, all cases together.
2. Then Re 100 (cpd 25) and Re 10^4 (cpd 10), resolved and modeled; inputs are ready.
3. drop_vap: 24+2 (est. 4.5 h) for a second grid; EOS-density curve in d2.pdf (offered, no answer); new variable-density reference table as a new file, keep drp_fast.ref (it also sets the start and outer boundary); fix of the lost area (needs the user's go).
4. Stefan nx32 (to 5 ms) and nx64 by the user, then `python -I plot_stefan.py`. Open: start-up error, cell crossing (tracing offered, no answer yet).
5. r_C or r_T large, and C off (not done).
6. Merge interfacial_faces.tex into the document (user's go), and correct cf_dQ, cf_Hrec, vf_dm, vfc_rec there.

### Open: cell crossing (interface moves to the next cell)
- nx128: 62 crossings to 5 ms. All 496 failed cells come in 14 short bursts, each while a column has more than one mixed cell, within 0.03 dx of a cell face. VF spread in y 0.018 at 5 ms. (Failed = the coupled step returned the cell unchanged.)
- The columns separate at a crossing, and evaporated mass dips 8 to 9 % at the first one, mostly recovered in 10 to 15 us; also in the pre-patch code. Judge whole curves.
- Checks: drivers/stefan/chk_crossing_columns.py <run dir> <t start>; chk_crossing_mass.py (edit the folders in the script). Numbers: history, "Moved 2026-12-22 (evening)".

### examples/stefan (details: history, "Moved 2026-12-22 (night)")
- One `input`, edited by the user per grid (Max dt: 16 8e-8, 32 4e-8, 64 2e-8, 128 7.5e-9). A rerun of a grid overwrites its outputs. Restart not tested there. Rebuild first (`Monitor period` removed from stefan, drop_vap and amrcomp_counterflow: monitors every step).
- KEEP `Cavitation pressure threshold` and `Condensation temperature tolerance` (-1e30, 1e30; user: the case must not nucleate). Same in drop_vap.

### The II-face fix in short (interfacial_faces.pdf; details in history, "Moved 2026-12-22 (session 25)")
- Each interfacial cell first steps with its II faces closed; heat of an II face = H*(T^cl of the receiver - T' of the owner). Vapor faces the same.
- Use N_sub 1. The uncoupled heat step keeps the old II faces. Still drop cpd 10 checked to t* 0.3 only.
- Pitfall: the input file path is cut at 64 characters. More pitfalls: history, "Moved 2026-12-22 (evening)".

### Settled (do not reopen)
- V6 stiffness (choice of the chemical force, steady state, small-step limit); temperature rows, Fourier face laws, B_v Fick in Y_v. C off: closed forms (cf_closed2, vf_sol).
- (s18) C on: implicit cell step, gas by its EOS at the end state, liquid linearized with its END mass, one scalar unknown m_g' (vfc_comp, vfc_heat, vfc_vol, vfc_root).
- (s17) M STAYS LOCAL and instantaneous. Complete condensation = stop at m_g = 0 (vfc_cond to vfc_condlim).
- (s19) Complete evaporation = stop at m_l = 0 (vfc_evap to vfc_evapT); the pure gas is ALWAYS accepted. A sub-step that loses a phase ends the sequence; the one-phase rest covers the WHOLE step.
- (s19) B_v symbols, owners of the gas faces (smaller C_v,g), one h^B per cell, harmonic mean of rho_g D_v.
- (s20) Receiver with C on: vfc_reccap plus lower bound m_g,min' (vfc_rec, vfc_recsub); acts as a smaller Upsilon_C. Cells in the range vfc_condlim receive no vapor faces.
- (s20) Upsilon_C from one scalar equation for mdot_I at the plane (cr_FCm to cr_UC). sbar_v - s_l must be the tex definition (h_v - mu_v)/T_g - s_l.
- (s21, user "go") Small-force limit of Upsilon_C with R_v T_I; refused complete condensation: N_sub doubled, at most 16 times the input, then failure; vfc_condlim as a sharp test V_g^0/V <= (p_l^0-p_j)/K_s,l.

### FOR THE USER TO DECIDE (later)
- Start from dry hot gas: s_v frozen at the seeded state makes the first steps evaporate too little (history, same block, item 2).

### Open (later): full list in history, "Moved 2026-12-22 (evening)"
T_g bound of a vapor receiver; extreme states without an accepted step; cr_block first order in T_g - T_l (hot-gas impact); Stefan flow with air; root uniqueness; vf_sol in double precision (needed for the C-off runs); eos_relax `make coupled` (e) FAIL; document clean-up items.

## Files (all in ~/Desktop/relaxation_framework/)
- main.tex (elsarticle, \input of sections), notation.tex (macros: \Fhat \Ftil \xl \xtl \muh \Kc \Sc; add
  macros here only), ref.bib, main.pdf (last build).
- sections/: nomenclature, intro, transport, thermo, stiffness, maxent, coupled, algorithm, verification, thermal_rate, app_nasg,
  coupled_faces, chemical_rate, vapor_faces, app_nucleation, app_phase, app_rates (drafts, all \input); conclusions (stub).
  RESTRUCTURE_PLAN.md (session 4 map), backups/.
- notation_table.md: Table A = coupled-note symbols, Table B = old max-ent symbols → coupled equivalent. Where it
  differs from the decisions below, the decisions win.
- Literature extracts: ~/Desktop/lit_extracts/<Author><Year>_<id>.md.
- drivers/ (coupled scheme + verification logs; drivers/coupled_faces = session 7 driver, build in a scratch dir), CODE_NOTES.md (code facts), C1_LABEL_MAP.md (old→new tex labels, for repo pointers).
- drivers/thermal_rate/, chemical_rate/, vapor_faces/ (one-cell step with C on: vfc_f90/): contents in history, last block.
- drivers/stefan/ (s23, s25): chk_crossing_columns.py, chk_crossing_mass.py, results_smoke.txt, noII.patch, trace_subit.patch, chk_y_uniformity.py, stefan_ref.py.
- drivers/interfacial_faces/ (s24): patch, network tests, test_response.f90, chk_y.py; list in history, last block.
- drivers/drop_vap/oned_eos/ (s28): 1D drop with EOS density (one.py, results .npz; link drp_fast.ref there first). drivers/stream_drop/ (s28): wb.py (wet bulb, Sh), mk.py (first inputs), shape.py.
- drivers/nonlocal_M/chk_M.py (s17, M with the faces); sections/nonlocal_mechanical_relaxation.tex = the user's note on non-local M (not \input).
- refs/: heat_flux_note.pdf (advisor's note, the ONLY source from him) + advisor_note_extract.md; refs/old_film_closure/
  (local_rates_old, rate_closure tex/pdf: our failed film closures, phi(K) table cited in amrmpcomp l.3741).

## Notation rules (user)
- 2026-12-18: Chase's notation wins (map: history, START HERE block retired 2026-12-18 (session 5)), except rates r_M,r_T,r_C (user; was 𝓡_*), E_k specific total energy, U
  internal energy; θ/μ̂_I gone with d_C=[−v_l,−e_l,−1].
- Otherwise coupled_finite_rate.tex notation: bold F̂ (never Φ), μ̂ (never g), x̃_l with dx_l = D dx̃_l, F̃ = C F̂,
  matrix R, stiffness 𝒦 (3×3), Schur 𝒮, differences liquid minus gas.
- No new symbols without the user; every new symbol must be defined accurately in the tex where it first appears.
  Rejected symbols: φ (clashes with mixture ϕ), Z (clashes with Z_k, impedance), η (B3; user chose r_k for rates 2026-12-18). W confirmed (B2b).

## Standing decisions
- Detail (B1 to B4, S14 to S20): history, "Moved 2026-12-22 (session 21)". In short: coupled unsplit scheme; exponential step for C off, implicit cell step for C on (S16);
  finite M uses a start-state p_I, never p*; N_sub equal sub-steps, input, default 1.

## Working method
- Agent ladder: ~/.claude/CLAUDE.md.
- Build in a scratch copy, never in the folder: cp -R ~/Desktop/relaxation_framework <scratch>/build; pdflatex → bibtex →
  pdflatex ×2; grep main.log for 'undefined' and '^!', main.blg for errors; copy main.pdf back.
- Citing needs an extract plus a check of the quoted sentence in the PDF; Zotero helper and fetching papers: history, last block.
- No repo edits unless the user says so, no commits; do not edit the AIAA SciTech paper. Doc/handoff updates only when the user says.
