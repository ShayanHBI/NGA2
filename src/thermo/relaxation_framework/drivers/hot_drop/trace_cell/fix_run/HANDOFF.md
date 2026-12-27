# HANDOFF, case 3 (drop in a hot stream): DONE, 2026-12-27 (session 45)
In the NGA2 working tree with the user's word, uncommitted: fix_only.patch (gas_supply.f90, relax_igmix_max_ent_finite_class.f90) and ../../mu_gas.patch (gas_over_liq_drop). In the tex: Section sec_val_hot, sec_gf_small, sec_vf_props paragraph on conservation.
- Build and 20 steps against the full runs: all physical columns equal, only round-off residuals and the donor-cell count (2 of 840) differ.
- Regression with the patches: evap_1d and stefan_cond_liq, nx64, full time: end displacement and mass within 1.5e-4 of the stored runs. Cold drop before/after: Re 100 (25 cells, 167 steps) equal; Re 1000 (10 cells, 640 steps) equal but T_g min 277 -> 295 K. impact_3d input_T, 15 steps: evaporated mass equal to 1e-5. stefan and drop_vap not rerun (drop_vap builds).
- Results, setup, step lists: ../../RESULTS.md, full/. Nothing left to do here.
