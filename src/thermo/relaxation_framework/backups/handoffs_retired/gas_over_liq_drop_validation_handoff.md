# gas_over_liq_drop: validation handoff
Rule: update START HERE (<= 10 KB) at the end of a session; finished detail goes to validation_handoff_history.md (newest first, read by section).
Overall plan and recommendations: ~/Desktop/relaxation_framework/PAPER_HANDOFF.md, START HERE. Results are in Section 13 of its main.pdf.

## START HERE (2026-12-24, evening): evaporating drop in a stream (`_cfm`), resolved and modeled layer
Goal (user): validate the MODELED layer with evaporation, resolved and modeled runs of the same case. Conventional references (Ranz-Marshall, Whitaker; exact Nu for the still drop) are always shown; anything else comes on top. No advisor results in the tex.

### Results (all to 20.3 D/U, 0 failed cells; Sh over 12-14 tU/D, Nu from the energy balance over 8.1-16.3 tU/D)
| run | Sh | R-M | Whitaker | Nu | R-M | Whitaker |
|---|---|---|---|---|---|---|
| Re100_cpd25_res_cfm | 6.64 | -6.0 % | +5.1 % | 7.06 | -3.6 % | +7.2 % |
| Re100_cpd10_res_cfm | 6.11 | -13.5 % | -3.3 % | 6.49 | -11.4 % | -1.4 % |
| Re1000_cpd25_mod_cfm | 18.16 | +0.9 % | +5.6 % | 19.53 | +3.6 % | +7.5 % |
| Re1000_cpd10_mod_cfm | 16.12 | -10.5 % | -6.3 % | 17.70 | -6.1 % | -2.6 % |
| Re1000_cpd10_res_cfm | 13.39 | -25.6 % | -22.1 % | 14.59 | -22.6 % | -19.7 % |
| Re10000_cpd10_mod_cfm | 52.27 | -0.6 % | -8.8 % | 60.86 | +10.1 % | 0.0 % |
| Re10000_cpd10_res_cfm | 28.09 | -46.6 % | -51.0 % | 34.30 | -37.9 % | -43.6 % |
- Modeled against resolved at 10 cells/D: Sh +20 % (Re 1000), +86 % (Re 10^4). Estimate was +13 and +75 %.
- `_heatstep`, last two columns: fallback fraction (0 at Re 10^4 in every step) and mean 2 d_g/ell (3.5 at Re 10^4, about 1.2 at Re 1000 from a 200-step test; the stored Re 1000 modeled runs predate the columns).
- Not converged with the mesh: at Re 1000 the 10-cell modeled run is 11 % below the 25-cell one. With the modeled layer Sh still falls slowly at the end.
- OPEN: Nu/Sh = 1.16 at Re 10^4 modeled (correlations 1.05 to 1.06). The 10 cells/D drops first drift slightly upstream, cause unknown.

### Next
1. Gas supply of the interfacial cells (the gas next to the drop is too slow at 10 cells/D), option C, then the Leveque profile: PAPER_HANDOFF.md, START HERE, "NOW".
2. Then an own reference at Re 1000 with 50 cells/D or more, and Re 10^4 modeled at 25 cells/D. Re1000_cpd25_res_cfm (3.5 h, only 3 % signal) has low priority.

### Setup
- `Heat rate : resolved|modeled` sets the heat AND the vapor layer, gas side only, interfacial cells only. If the flow fit fails, the cell uses the resolved distance.
- Air 373.15 K, D 1 mm, Mach 0.15, We 1, Pr 0.7, Sc 0.6, quarter domain, drop at its wet bulb (299.83 / 299.95 / 300.00 K for Re 100 / 1000 / 10^4). Water of Le Metayer & Saurel 2016 with pinf lowered to 3.54e8 (sound speed 854 m/s; density and p_sat kept).
- Max dt: cpd10 5e-8 (7000 steps), cpd25 1.8e-8 modeled, 1.97e-8 for Re100 resolved. Max time 3.5e-4 = 20.3 D/U.
- With the mass step on, do not use the monitor columns Ts, Nu Ts, Nu exch (Ts leaves out the latent heat); plot_Sh.py takes Nu from the energy balance. `TL mean` is written to 0.001 K, as large as the warming of the drop: take the warming from the field outputs (done in plot_Sh.py and plot_NuRe.py). `_massstep` values are for the quarter (x4). Check `Drop dx/D` and `Drop Lx/D` before trusting a Sh.
- Input file name = input_<case name>. Faces of cells that hold liquid start at rest (3D); the heat-only runs used the old start, in which the liquid moved, and drifted 0.2 D.

### Heat only (`_cf`, coupled step, before the II-face fix): done
- Still drop: mean Nu error over t* 0.1-2: -2.24 % (10 cells/D), -0.16 % (25); implicit heat step -2.56 and -0.48 %. plot_still.py -> still.pdf.
- Stream, 25 cells/D, over 1.6-2.0e-4 s: Re 100 resolved Nu 7.36 (R-M 7.33, Whitaker 6.59); Re 1000 modeled, net of viscous heating, 18.01 (18.85, 18.17).
- Open, parked: first-order time error and the -3 % left at 10 cells/D as dt -> 0; Re 10^4 and 10^5; fixed-tau and instantaneous comparisons.
- plot_Nu.py and overlay/ (contain the advisor's curves, not for the tex), VALIDATION_PLAN.md and SPEC_V0.md (plan of the heat-only cases): kept for reference.

### Tools and pitfalls
- plot_Sh.py <all _cfm cases> -> Sh.pdf (one row per Re; the field is that of the first case given for each Re), plot_NuRe.py -> NuRe.pdf (all finished runs), plot_still.py. Sh_Re100.pdf is an older single-Re figure, superseded by Sh.pdf. Other scripts (overlay/, outlet and profile checks) and restart/watchdog recipes: history, "Moved 2026-12-24", Tools.
- mpiexec with 8 ranks, one job at a time. Restarted or test runs go in their own folder.
