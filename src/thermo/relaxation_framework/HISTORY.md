# Relaxation framework: history of the work
Started 2026-12-15, finished 2026-12-27 (47 sessions). The result is main.pdf (211 pages) and the code in NGA2, branch thermo. There is no handoff any more: nothing is running and no task is open. Details of every session, verbatim: HISTORY_detail.md (225 KB, read by section). File map: FILES.md. Code facts: CODE_NOTES.md.

## Result
- One coupled finite-rate step for volume, heat and mass (M, T, C), derived from the entropy maximum, for any liquid equation of state and a gas of vapor and air; a leading set of the transfers may be instantaneous. Class `relax_igmix_max_ent_finite` and its NASG subclass.
- The step is non-local for heat and vapor: conduction and diffusion across the faces of an interfacial cell are inside it. M is local and instantaneous.
- Rates from the interface geometry (resolved) or from a laminar Leveque layer (modeled); gas supply step and profile conduction for meshes that do not resolve the layer.
- Runs in examples/stefan, stefan_cond_liq, evap_1d, drop_vap, gas_over_liq_drop, and in amrcomp_impact with `Heat step : coupled` (the default there is still `local`).

## Course of the work
| Date | What |
|---|---|
| 12-15 to 12-16 | Introduction and review table; governing equations, max-ent, coupled step, algorithm, single-cell verification, appendices |
| 12-17 | Older documents consolidated into this one; coupled step put into the finite class |
| 12-18 | Rewrite on the governing equations and notation of Lee et al. ("Chase's paper"); transferred mass at the liquid state, d_C = [-v_l, -e_l, -1], force mu_l\|g - mu_v |
| 12-21 | Thermal rate (advisor's method); face conduction inside the coupled step; chemical rate; modeled diffusion layer |
| 12-22 | Vapor faces; implicit cell step with C on; faces between interfacial cells; heat and mass step in NGA2; collocated solver removed by the user |
| 12-23 to 12-24 | Stefan problem, evaporating drop in still air, drop in a stream; committed by the user (9bd543f0) |
| 12-24 to 12-26 | Low Sherwood number at 10 cells/D traced to the gas supply; option C failed, face values from the layer profile accepted at Re 0, 100 and 1000; port into the repository; impact case in 2D and a short 3D run; negative Y_v fixed |
| 12-26 to 12-27 | Plane evaporation and condensation, Stefan problem with a conducting liquid, drop in a hot stream, drop at density ratio 30; verification repeated with the repository class; last consistency pass |
| 12-27 | Review of the rate closures moved from the appendix app_rates into the introduction (Table tab_closures); app_rates removed, old text in backups/session48; sources of ~/Desktop/local_rates archived in refs/local_rates |

## Known limits (all stated in the document unless marked)
- One frozen step far from equilibrium can lower the entropy (2 of 1616 one-step tests); two sub-steps remove it.
- Drop at density ratio 30: 4 to 6 % too fast at 18 cells per radius. Two meshes indicate a first-order mesh error; not confirmed. A finer run was dropped by the user as too expensive (2026-12-27): do not propose it again.
- Hot stream at Re 1000: Nusselt number 20 % high; the layer thickness has no vapor outflow (derived factor 0.896, not in the code).
- The interface area of a receding drop is 13 to 20 % too small (drivers/drop_vap/AREA_LOSS.md); traced, no fix.
- Re 10^4: one mesh only. Nu/Sh = 1.16 in the modeled run, 1.05 to 1.06 in the correlations; cause unknown [notes only].
- Impact in 3D: 15 steps only, no reference exists.
- Starting from dry hot gas, the first steps evaporate too little [notes only].
- Stefan problem: offset of up to 0.7 um not explained; bursts of failed cells when the interface crosses a face on 128 cells [notes only].
- examples/eos_relax `make coupled`, check (e), reports FAIL. Not a defect: the test asks for order 0.9 at N_sub 16 to 32, where case 3 passes from second to first order. With N_sub up to 1024 its order is 1.00 (checked 2026-12-27).
- Not done, future work: weak-shock drop (Goossens et al. not in Zotero), more than 25 cells/D at Re 1000, condensation in a stream.

## Settled, do not reopen
Stiffness V6; Fourier and Fick (in Y_v) face laws; C off = closed forms, C on = implicit cell step with one unknown m_g'; M local and instantaneous; a finite M uses a start-state p_I, never p*; complete condensation stops at m_g = 0, complete evaporation at m_l = 0; owner of a gas face = smaller C_v,g; receiver cap with C on plus m_g,min'; Upsilon_C from one scalar equation at the plane; N_sub equal sub-steps, input, default 1; curved layer left out. Scope: the resolved mode is not expected to work on a mesh that does not resolve the layer, nor the modeled mode at very high Re on a coarse mesh.

## Rules of the document (user)
- The conventional reference is always shown; a modified one comes on top of it. No numbers or curves of the advisor; citing his method is fine.
- Notation of Lee et al., except the rates r_M, r_T, r_C, E_k specific total energy, U internal energy. No new symbol without a definition where it first appears; phi, Z and eta were rejected.
- Citing needs an extract and a check of the quoted sentence in the PDF.
- Build in a scratch copy, then copy main.pdf back.

## Facts for rerunning the cases
- Monitors have 6 digits: never difference mean liquid temperature, liquid energy or p_I from them; use the field outputs. The monitored Y_v is clamped to [0,1]; negative Y_v shows only in Q.
- Keep `Cavitation pressure threshold` -1e30 and `Condensation temperature tolerance` 1e30 in stefan and drop_vap: these cases must not nucleate.
- Use a `Run label` for variants, or a run overwrites the outputs of the base case. In amrcomp_impact the coupled and local runs share a case name: change the `Cells per diameter` label.
- stefan: Max dt 8e-8, 4e-8, 2e-8, 7.5e-9 for nx 16, 32, 64, 128. nx 32 stops at 1.5 ms without fields and nx 64 was not run: plot with `16 128`.
- drop_vap: drp_X30.ref and drp_fast.ref are not in git; the command for the first is in input_X30, for the second in examples/drop_vap/validation_notes.md. Checkpoint 2.22350E-04 cannot be restarted.
- 1D cases with an open liquid end need the matching pressure there (drivers/evap_1d/RESULTS.md, Section 7).
- The input file path is cut at 64 characters.
