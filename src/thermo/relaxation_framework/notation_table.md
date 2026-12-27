# Notation of the relaxation framework (updated 2026-12-18)
Authoritative: sections/nomenclature.tex (printed in the paper) and notation.tex (macros). Chase's notation (Lee2026,
~/Desktop/Chase_Solver_Paper) wins; user choices: rates r_M,r_T,r_C. The comparison of the two pre-merge documents
(coupled_finite_rate.tex vs relaxation_ent_max.tex) is retired; its old symbols appear only in the "Old" column.

## Table A. Symbols
| LaTeX | Meaning | Where | Old |
|---|---|---|---|
| `\alpha_k`, `\alpha` | volume fraction; `\alpha\equiv\alpha_l` | governing | same |
| `\chi_k,\delta_k,\bm n_k,\bm u_I` | indicator, interface Dirac, normal out of k, interface velocity | governing | new (Lee) |
| `\overline{a},\kbar{a},\ktilde{a},\kptilde{a},\Ibar{a}` | volume-, k-, Favre k-, surface-filtered | governing, notation.tex | new (Lee) |
| `a^I_k` | mass-flux-weighted interface average (`aI_def`) | governing | new |
| `\rho_k,\bm u,\bm u_k,p_k,T_k,\bm\tau_k,\bm q_k` | phase fields | governing | `\bm\tau_k` stress; `\tau_i` time is NOT used |
| `e_k,E_k,h_k,g_k,s_k,v_k` | specific internal, total energy (E_k=e_k+½\|u\|²), enthalpy, Gibbs, entropy, volume | governing, thermo | `E_k` was script-E; `g` was also `\mu` |
| `\mathcal R^c_k` | mass received by k by phase change | governing | `\dot m_l` (to liquid) |
| `\mathcal V^c_k,\mathcal V^{sf}_k` | volume change by phase change; sub-filter departure | governing | `\dot V_l` |
| `\mathcal E^c_k,\mathcal E^s_k,\mathcal E^q_k,\mathcal E^{sf}_k` | energy by phase change, stresses, heat, sub-filter | governing | heat to liquid -> `\mathcal E^q_l` |
| `\bm{\mathcal M}^c_k,\bm{\mathcal M}^s_k,\bm{\mathcal M}^{sf}_k` | momentum terms | governing | momentum source `\mathcal P` -> `\mathcal M^{sf}` |
| `p_I,p_j,p^*,\sigma,\kappa` | liquid interface pressure `p_l^I`; `\sigma\kappa`; end pressure `p_l=p_g+p_j`; tension; curvature | governing, maxent | `\kappa_c` -> `\kappa` |
| `Y_k,Y_v,\bm d_v,x_v` | phase mass fraction; vapor mass fraction in gas; diffusive flux; mole fraction | governing, linear | `Z_k` -> `Y_k` |
| `V,V_k,U_k,m_k,m_v,m_a,A` | cell volume; phase volume, internal energy, mass; vapor, air mass; interface area | governing | extensive `E_l` -> `U_l` |
| `\bm x_l=[V_l,U_l,m_l]^T` | liquid state | governing | `[V_l,E_l,m_l]` |
| `\tilde{\bm x}_l=[\tilde V_l,\tilde U_l,\tilde m_l]^T` | transfer coordinates; `\dot{\tilde V}_l=V\mathcal V^{sf}_l`, `\dot{\tilde U}_l=-V\mathcal E^q_l`, `\dot{\tilde m}_l=-V\mathcal R^c_l` | governing `xt_terms` | `\mathcal V,\mathcal Q,\mathcal M` |
| `\bm D=[\bm d_M,\bm d_T,\bm d_C]` | `\dot{\bm x}_l=\bm D\dot{\tilde{\bm x}}_l`; `\bm d_C=[-v_l,-e_l,-1]^T`; `\det\bm D=1` | governing `vec_sys` | old `\bm d_C=[0,-\hat\mu_I,-1]^T` (still in algorithm, verification, code) |
| `\hat\mu_k,\hat\mu_{l|g}` | chemical potential per unit mass; `e_l+(p_g+p_j)v_l-T_gs_l` | thermo | unhatted `\mu`; `\hat\mu_I` removed |
| `\bm y_k` | `\partial S_k/\partial\bm x_k=[p_k/T_k,1/T_k,-\hat\mu_k/T_k]^T` | thermo | same |
| `\bm A` | `d\bm x_g=-\bm A\,d\bm x_l`, `[[1,0,0],[p_j,1,0],[0,0,1]]` | thermo `F_sigma` | same |
| `\bm F`, `\tilde{\bm F}=\bm D^T\bm F` | entropy force; conjugate force | thermo | same |
| `\hat{\bm F}=[p_l-p_g-p_j,\,T_l-T_g,\,\hat\mu_{l|g}-\hat\mu_v]^T` | thermodynamic force; `\hat F_M,\hat F_T,\hat F_C` | thermo | `\hat F_C=\hat\mu_l-\hat\mu_v` |
| `\bm C=\mathrm{diag}(1/T_M,1/(T_lT_g),1/T_g)`, `w_M,T_M` | `\tilde{\bm F}=\bm C\hat{\bm F}`; `p_l-p_I=w_M\hat F_M` | thermo | old `1/T_C` with `\theta` removed |
| `\bm R=\mathrm{diag}(r_M,r_T,r_C)` | rates, `\dot{\tilde{\bm x}}_l=\bm R\hat{\bm F}` | thermo `rate_law` | `\mathcal R_M,\mathcal R_T,\mathcal R_C` |
| `\tau_i` | relaxation time `1/(r_i\mathcal K_{ii})` | coupled | same |
| `\bm K_k,\bm K,\tilde{\bm K}` | `-\partial\bm y_k/\partial\bm x_k`; `\bm K_l+\bm A^T\bm K_g\bm A`; `\bm D^T\bm K\bm D` | linear | same |
| `\bm z_k,\bm G_k,\bm L` | intensive `[p,T,\hat\mu]`, `\partial\bm z_k/\partial\bm y_k`, `\hat{\bm F}=\bm L\Delta\bm z` | linear | `\bm\Phi` removed |
| `\bm{\mathcal K}`, `\bm{\mathcal K}^F` | `-(\partial\hat{\bm F}/\partial\bm x_l)\bm D`; extra term of the `\bm d_C` variation | linear | `-\hat{\bm J}\bm B` |
| `\mathcal K'_{ab},\hat F'_a,\mathcal S_T,\mathcal S_C,\hat F''_C` | Schur eliminations M, then T | linear | `\hat J'`, `\hat J''` |
| `\mathcal I,\mathcal F,\bm{\mathcal S}` | instantaneous / finite sets; Schur complement on `\mathcal F` | coupled | same |
| `\omega_i,\bm U,\bm\Omega,\bm P_i,\bm W,\varphi_1` | eigenvalues of `\bm{\mathcal K}\bm R`, eigenvectors, projectors, `\Delta t` average of the exponential, series | coupled | same |
| `\partial_M,\partial_T,\partial_C` | derivative along `\bm d_b` | linear | same |
| `\Gamma,c_v,C_{v,k},K_s` | Gruneisen, specific heat, heat capacity `mc_v`, isentropic bulk modulus | linear | same |
| `\bar v_v,\bar s_v,R_i,M_i,e_v` | vapor partial-pressure volume, entropy; gas constant, molar mass; vapor energy | linear, thermo | same |
| `\Pi,\Theta,\Delta v,\Delta s` | p, T change per unit mass received; `v_l-\bar v_v`, `s_l-\bar s_v` | maxent | same |
| `\delta,y,R_l,R_g` | mechanical-step volume, `p^*-p_j`, residuals | maxent | same |
| NASG, nucleation, phase-variable symbols | | app_nasg, app_nucleation, app_phase | `\eta` only for Pelanti-Shyue `q_k` in app_nasg |

## Clashes resolved
- `E_k` specific total energy (Chase); extensive internal energy is `U_k`.
- `Z_k` mass fraction -> `Y_k`; `Z_k=\rho_kc_k` impedance only in `p_I` closures (impedance).
- `\mathcal R` rates -> `r_M,r_T,r_C`; `\mathcal R^c_k` is mass transfer; `R_i` gas constant; `R_l,R_g` residuals (maxent only).
- `\mu_k` dynamic viscosity not used (Chase's conductivity `K_k` not used either: clashes with stiffness).
- `\mu_I`, `\theta`, `1/T_C` removed with the Chase closure.

## Open (2026-12-18)
1. algorithm.tex, verification.tex (l.45, 299, 358) and app_phase still use old `\bm d_C=[0,-\mu_I,-1]^T`, `\mu_I=\mu_l`.
2. `\mathcal K_{CC}` dilute-vapor entry `R_vT_g(1-x_v)/m_v` vs the matrix entry name `\mathcal K_{CC}`; `\mathcal K_T` thermal stiffness vs `K_{T,k}` isothermal bulk modulus (app_phase).
3. `A` area vs `\bm A` matrix; `b` NASG co-volume vs quadratic coefficients; `\sigma` tension vs seed state in app_nucleation.
4. Code (relax_igmix_max_ent_finite) keeps `\bm d_C=[0,-\mu_l,-1]^T`: change only on the user's word.
