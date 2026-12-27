# Evaluation of the framework and the three validation cases (2026-12-23)

Basis: main.pdf (Sections 1, 9 to 13 read in part, not every derivation re-derived), the code of the plane conductances, and the monitors
of the runs on disk. No solver run was made. Labels: [checked] = recomputed here from the monitors or the code; [doc] = taken from the
document or a handoff; [estimate] = simple 1D argument; [hypothesis] = not tested.

## Verdict
The formulation is sound and is the strong part. The resolved mode is close to validated. The modeled mode is not validated: no
resolved/modeled pair exists, and the one good modeled result (Re 1000, 25 cells/D) hardly depends on the model. The framework is not yet
usable for the Mach 5 impact, because the heat and mass block is linearized in T_g - T_l and the impact case still uses split-remix.

## 1. Framework

Strong:
- One plane with both conductances, the kinetics and the latent heat gives a full 2x2 T-C block with a symmetric positive semi-definite CR
  (Section 11). The heat and mass coupling is derived, not added, and the second law holds for any conductances >= 0 (up to the
  linearizations stated in Section 12).
- The non-local step addresses a real defect: exchange split from conduction lost 22 to 99 % of the heat [doc]. Transfers conserve exactly.
- Rates come from geometry and flow, with no relaxation time to choose.
- The code of d_eff, 1/ell and the vapor layer (Sc in place of Pr) agrees with eqs. 180, 183, 240, 241 [checked].
- 0 failed cells in the four evaporating stream runs and the drop_vap run [checked].

Weak:
1. Hot gas. The block is first order in T_g - T_l. Against the nonlinear plane the mass flux is 4 % low at 300/340 K, 41 % at 350/600 K,
   73 % at 350/900 K [doc, Section 11.4]. The gas behind a Mach 5.12 shock in 300 K air is near 1800 K (constant gamma). This blocks the target application.
2. Exponential profile. It raises the flux of the interfacial cell by 21 to 27 % near 2 d_g/ell = 1 [doc, Section 11.6], which is the range of
   Re 1000 at 10 cells/D (mean 0.9 [estimate]). A profile fitted to the similarity solutions would remove it.
3. The model acts only inside the interfacial cell. If the layer is thinner than a cell, the convection that feeds that cell and the
   gradients in the next gas cells stay under-resolved.
4. No Stefan-flow (blowing) effect on the layer thicknesses. Harmless in the stream cases (B about 0.02), not for strong evaporation.
5. The mechanical transfer stays local and instantaneous: a stated limitation, acceptable if the paper says so.

## 2. Stefan problem: the start-up error is explained for the most part
The offset from the rho_v*T reference is the same on all grids: +2.89, +2.81, +2.70 um at 1.5 ms (nx 16, 32, 128) and +3.00, +2.53 um
at 5 ms (nx 16, 128) [checked]. So it is not a discretization error, and "order 0" compares grids with a reference that lacks some physics.

Missing physics: LIQUID INERTIA. The interface slows down as t^-1/2, so the liquid column decelerates and the interface pressure falls below
the outlet pressure by rho_l*L*|dU/dt|, about 20 Pa at the start. With dT_sat/dp = T dv/h_lg = 0.0097 K/Pa this lowers T_sat by up to
0.2 K, 4 % of the 5 K superheat, and the heat flux rises. It fades within about 2 ms, as observed.

| offset, um | 1.0 ms | 1.5 ms | 2.0 ms | 5.0 ms |
|---|---|---|---|---|
| run, nx 128 | 0.99 | 2.70 | 3.04 | 2.53 |
| predicted with the interface pressure of the run | 0.82 | 2.29 | 2.47 | 1.65 |
| predicted with p0 + rho_l L dU/dt | 1.85 | 3.40 | 3.78 | 3.22 |

The pressure of the run explains about 85 % at 1.5 ms and 65 % at 5 ms. The analytic pressure overshoots, because the run needs about
0.15 ms to build up the pressure drop. The rest, 0.4 to 0.9 um (below 0.1 % of delta), is open. Script: drivers/stefan/ref_inertia.py.
- Action: put T_sat(p_I) in the reference of plot_stefan.py, then measure the order. nx 16 and 128 differ by only 0.05 % at 5 ms.
- Limits of the case: pure vapor and k_l = 0, so it tests the gas conduction and the moving plane, not the T-C coupling or the diffusion.

## 3. Evaporating drop, drop_vap
- Confirmed: against the 1D model with the EOS density, the time to reach d^2 = 0.7 to 0.02 is within 0.55 % (-1.7 % at 0.85) [checked].
- Not yet a validation:
  - one grid only;
  - the PLIC area is about 18 % low and enters every plane conductance. The match says the gas layer controls the rate, not that the
    interface exchange is right. With a layer thinner than a cell (the modeled regime) the lost area would enter almost directly [hypothesis];
  - part of the early agreement is a time-step error: half the step gives less evaporation [doc, AREA_LOSS.md];
  - density ratio 1.5, gamma about 1.001. No case has strong interface regression at a real density ratio: Stefan has 40 in 1D, and the
    stream drops lose 0.036 % of their mass.

## 4. Drop in a stream, gas_over_liq_drop
The two Re 100 resolved runs finished today and are not yet in the handoff. Sh is for 12-14 tU/D; Nu is from the energy balance
(latent heat plus liquid heating) over 8-16 tU/D [checked].

| run | Sh | against Ranz-Marshall | Nu | against Ranz-Marshall |
|---|---|---|---|---|
| Re 100, 25 cells/D, resolved | 6.64 | -6.0 % | 7.05 | -3.8 % |
| Re 100, 10 cells/D, resolved | 6.11 | -13.5 % | 6.50 | -11.3 % |
| Re 1000, 25 cells/D, modeled | 18.16 | +0.9 % | 18.99 | +0.8 % |
| Re 1000, 10 cells/D, modeled | 16.12 | -10.5 % | 17.76 | -5.8 % |

- Correlations disagree by about as much as the errors. Sh at Re 100: Ranz-Marshall 7.06, Clift 6.61, Whitaker 6.31. At Re 1000: 18.0 and
  17.2 (Whitaker). A match within 3 % with one of them is not evidence.
- Re 100 is not grid converged: extrapolated Sh 6.7 (second order) to 7.0 (first order).
- How much the model can change the total flux [estimate, uniform layer D/Sh, drivers/stream_drop/layer_sensitivity.py]:
  Re 100: 0 % (25 cells/D), 2 % (10). Re 1000: 3 % (25), 13 % (10). Re 10^4: 17 % (25), 75 % (10).
  So Re 1000 at 25 cells/D and both Re 100 grids cannot test the model. Re 1000 and above all Re 10^4 at 10 cells/D can.
- At 10 cells/D the modeled Re 1000 run is 11 % below its 25 cells/D run, and the resolved Re 100 run 8 % below its own. A similar loss
  with and without the model suggests a cause outside the interfacial cell (weak point 3) [hypothesis].
- Not known: how often the flow fit falls back to the resolved distance, and why the drop first drifts upstream.

## 5. What to do, in this order
1. Commit. About 2000 changed lines, including the whole coupled C step, exist only in the working tree.
2. Three runs, about 25 min each: Re1000_cpd10_res_cfm, Re10000_cpd10_res_cfm, Re10000_cpd10_mod_cfm. Record the fallback fraction and the
   mean 2 d_g/ell in them. These decide whether the modeled mode works. Re1000_cpd25_res_cfm (3.5 h, 3 % signal) comes after, and
   Re100_cpd25_mod_cfm only shows that the model switches off.
3. One own reference at Re 1000 (50 cells/D or more, resolved, on the Mac Studio), so that errors are not judged by correlations.
4. Stefan: reference with T_sat(p_I), then nx 32 and 64 to 5 ms and the order.
5. drop_vap: 24+2, against the EOS-density model. Then decide on the lost area; I would fix it before the modeled mode is used at strong evaporation.
6. Hot gas: replace the linearized plane by the nonlinear one (T_I, mdot_I and both heats from one scalar solve, rates as secants), and
   check that CR stays symmetric positive semi-definite. Test: the 350/600 and 350/900 K states of film.py.
7. A case with strong regression at a real density ratio, then the port of the non-local step to amrcomp_impact.
8. If item 2 leaves an error above about 5 % at 10 cells/D: first the similarity profile, then the convection into the interfacial cell.

## 6. Document
- 174 pages: too much for one paper. Natural split: (A) entropy-based coupled finite-rate relaxation, Sections 2 to 8, verified on single
  cells; (B) non-local heat and mass exchange with resolved and modeled layers, Sections 9 to 12 with the three cases. B needs items 2 to 5.
- Sections 10 and 12 still say "Nothing in this section is implemented". Section 9.8 gives the heat-only validation as the present state.
- The conclusions are a stub, and interfacial_faces.tex, which describes what the code does now, is not merged.
- The novelty claims against the literature were not checked here.
