# Code notes for the relaxation classes (NGA2, branch thermo)

Facts about the code that the tex does not state. Theory and equations: main.pdf. Class overview: NGA2 CLAUDE.md
(relaxation table). Collected 2026-12-17 from max_ent_open_items.md and finite_rate_framework/HANDOFF_history.md;
each item checked against the code on that date unless marked "not re-checked".

## relax_igmix_max_ent_inst (src/thermo/relax_igmix_max_ent_inst_class.f90)
- Mass direction: the class iterates with d_C = [−v_l, −e_l, −1] (`get_dir`), not the doc's [0, −μ̂_I, −1]; same end
  state (maxent.tex, sec_transfer).
- `pI_mode`: pI_liquid, pI_gas, pI_mean, pI_impedance, pI_end (default, p_I = p*, NR_stage_pI_end). Only the mechanical
  stage uses it; a finite mechanical step uses the impedance p_I when pI_end is set. pT and pTg do not depend on p_I.
- Tolerances: FM_tol = FT_tol = FC_tol = 1e-10, relative to p, T and R_v·T, floored at round-off; itmax = 50 per stage
  (RELAX_FAILED when reached), itmax_half = 60 halvings.
- pTg calls `require_unclamped`: dies unless the NASG liquid has brhomax ≥ 1. The doc uses plain NASG (no clamp).
- `liq_v_from_p_T`: liquid v(p,T); used by the chemical path and the condensation seed.
- Air mass under -ffast-math: `ma = max(Q(2) − Q(iV), 0)` and `mv = min(Q(iV), Q(2))`; a reassociated difference can go
  negative otherwise.
- `liq_state` / `gas_state` are split out of `get_state`; ierr codes RELAX_OK … RELAX_VACUUM_VAPOR are in
  thermorelax_class.f90.

## NASG subclasses
- The NASG closed forms (nasg_relax_M, nasg_relax_MT, nasg_admissible, nasg_liq_state) are module procedures in
  relax_igmix_nasg_max_ent_inst_class.f90, shared with relax_igmix_nasg_max_ent_finite.
- The brhomax clamp is still in the library: nasg_class.f90 default brhomax = 0.9, used by relax_igmix_nasg(_finite) and
  relax_igmix_sg. The max-ent classes see the clamped EOS unless the case sets brhomax ≥ 1 (amrcomp_impact sets 1e10).

## relax_igmix_max_ent_finite and the solver hook
- amrmpcomp `apply_relax_splitremix(dt,time,R_C,R_T,tau_T,film_diag)`: per-cell amrdata fields R_C, R_T, tau_T are
  loaded into the relaxation object before each cell and stored back after it.
- Without the field, the object keeps the previous cell's R_C/R_T (constant input unless tau_T/tauC > 0 wrote a value).
  A cell with tauC > 0 that never reaches a finite C step stores back its previous value (looks huge in plots).
  Reported 2026-12-13 for the older class; not re-checked against the rewritten class.

## Fortran pitfalls met in these classes
- `call this%parent%proc()` passes the parent component: type-bound calls inside `proc` then resolve to the parent type,
  not the extension.
- Fortran is case-insensitive: a2 and A2 are the same variable.

## Drivers (drivers/ here)
- coupled/: drv_coupled (prototype vs repo class), drv_verif (verification v1–v4), drv_coupled_proto + prototype class
  relax_igmix_max_ent_coupled_class.f90, expm_ref.py; build_*.sh use ../eos stubs and $HOME/Repositories/NGA2/src.
- logs/: make_verif_figs.py reads its logs from its own folder and writes fig_*.pdf (copied into figures/).
- Build state 2026-12-17: only drv_coupled builds. drv_verif and drv_coupled_proto fail because the prototype extends the
  rewritten repo finite class (film_on removed). The numbers of verification.tex are in the logs; rerunning them needs
  drv_verif ported to relax_igmix_max_ent_finite.
