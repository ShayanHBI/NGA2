# drop_vap: drop-evaporation validation, handoff
Overall plan and recommendations: ~/Desktop/relaxation_framework/PAPER_HANDOFF.md, START HERE. Results are in Section 13.3 of its main.pdf. Older work (PR 573 K, 24+2 and 32+3 with pTg, drop in its own vapor, input keys I.11.2, reference start I.11.6): validation_handoff_history.md, by section.

## START HERE (2026-12-24)
Drop in air after Pathak & Raessi 2018 (Sec. 3 model, sphere), as a fictitious fast fluid, with the coupled non-local heat and mass step (`Relaxation type : coupled`).

### References (user's rule: the conventional one is always shown, modified ones come on top)
- drp_fast.ref: conventional, constant gas density. It also sets the start state and the outer boundary. Never replace it.
- drp_fast_eos.npz: same model with rho_g(p,T,Y_v), drawn dashed on top by plot_d2.py. Made by ~/Desktop/relaxation_framework/drivers/drop_vap/oned_eos/eos_ref.py (4 s). Ignored by git.

### Result: drp_b16_l2 (37 cells per initial radius), complete vaporization, 0 failed cells
Time to d^2 = 0.7 / 0.5 / 0.1 / 0.02: +7.7 / +7.6 / +3.7 / +2.5 % against the conventional reference, -0.5 / -0.2 / +0.1 / +0.2 % against the EOS density. T_I within 0.3 K of both.
Limits: one grid; the PLIC area is 13 to 20 % low (traced, no fix, ~/Desktop/relaxation_framework/drivers/drop_vap/AREA_LOSS.md); half the time step evaporates 4 % less in the first 0.35 us; density ratio only 1.5.

### Next
1. 24+2: Base nx 24, Max dt 1.55e-8, est. 4.5 h on 8 ranks. Then python -I plot_d2.py drp_b16_l2 drp_b24_l2.
2. Decide on the lost area (needs the user's go).

### Pitfalls
- One `input` (16+2, Max dt 3.9e-8). `Relaxation type : pTg` = old local relaxation: set a `Run label` or it overwrites the coupled run.
- Checkpoint 2.22350E-04 has only level 0 and cannot be restarted; use 2.00003E-04.
- Keep `Cavitation pressure threshold` -1e30 and `Condensation temperature tolerance` 1e30 (no nucleation).
- cellar/ (ignored by git) holds the old scripts, references and the pTg outputs; its plot scripts need `input` and the reference table next to them.
- Mac Studio outputs come back by copy into a separate folder (ssh needs a password).

### Fictitious fast drop (design, verified with `fluid_fit`)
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


### Files
src/simulation.f90; input; plot_d2.py -> d2.pdf; water_model.py (conventional model, writes drp_fast.ref); fluid_fit/ (fluid design driver, `make MODDIR=<absolute scratch path>`).
