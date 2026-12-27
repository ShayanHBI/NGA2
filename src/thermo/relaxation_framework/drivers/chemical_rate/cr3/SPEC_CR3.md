# SPEC_CR3 — modeled (sub-grid) heat and vapour layers: resolved similarity flows vs one coarse interfacial cell

Python (source ~/venv/combustion/bin/activate). Work ONLY in /private/tmp/claude-501/s/128606802586/scratchpad/cr3.
Read-only sources (import by sys.path, do not edit or write there):
- /Users/shayanhbi/Desktop/relaxation_framework/drivers/thermal_rate/s1_checks/s1_checks.py (lines 1-20: solve_bvp
  similarity solver, Hiemenz c=1 / Homann c=2; K_ax = theta'(0)/sqrt(2)); copy the solver function, do not import the
  module (it runs its checks at import).
- /Users/shayanhbi/Desktop/relaxation_framework/drivers/chemical_rate/SPEC_CR1.md (sections 1 and 3: constants, p_sat,
  secant conductances g_D, g_K) and cr2c/cr2ccore.py (block_tl: the rate block under test; lines 1-10).
Report numbers only; do not judge which variant is better.

## 1. Model (same simplifications in reference and coarse cell; print them in the output header)
Steady, constant properties, constant air density, dilute vapour (Fick on rho_v with constant rho_g, equivalent to Fick
on Y_v), no Stefan flow (wall-normal velocity 0 at the plane), no interdiffusion enthalpy flux, constant latent heat L.
Constants as SPEC_CR1 sec. 1: rho_a=1.177, c_pa=1005, k_g=0.026, D=2.5e-5, R_v=461.5, L=2.44e6, p_sat(T)=p0 exp(L/R_v
(1/T0-1/T)), p0=3537, T0=300, rho_sat=p_sat/(R_v T), k_l=0.6. New: mu_g=1.85e-5 Pa s, nu=mu_g/rho_a.
Pr=mu_g c_pa/k_g, Sc=nu/D (print both; expect ~0.715 and ~0.629).
Kinetics: mdot = beta (p_sat(T_I) - rho_vI R_v T_I)/sqrt(2 pi R_v T_I), beta=2 eps/(2-eps), eps=1 (eps=0.04 in run K).

## 2. Similarity solutions (unit outer difference, Theta(0)=0, Theta(inf)=1)
- Stagnation (c=1 planar, c=2 axisymmetric): f'''+c f f''+1-f'^2=0, Theta''+c P f Theta'=0, P=Pr (heat) or Sc (vapour),
  as in s1_checks.solve. Outer flow strain B (planar u=Bx; axisymmetric u_r=B r); surface divergence a=B (planar),
  a=2B (axisymmetric). Physical y = eta sqrt(nu/B). Take a=1e3 1/s.
- Flat plate (Blasius): f'''+f f''/2=0, f(0)=f'(0)=0, f'(inf)=1; Theta''+P f Theta'/2=0; y = eta sqrt(nu x/U), at
  x=L_p=1 mm, U chosen so that the thermal layer ell (below) equals the stagnation-case ell within 10 % (report U).
- Domain eta in [0,14] (stagnation), [0,20] (Blasius); check against [0,28]/[0,40] (report max rel change of Theta'(0)).
- Exact coefficient per geometry: K(P) = dTheta/dy(0) / sqrt(a/nu) (stagnation; a as defined) and
  K(P) = dTheta/dy(0) x/(Re_x^{1/2}) ... i.e. report Theta'(0) in each geometry's own eta.
- Layer thickness for the model, two options:
    FIT:   1/ell = c_F P^{n_F} sqrt(a/nu)   with (c_F,n_F) = (0.5707,0.3945) planar, (0.5392,0.3825) axisymmetric;
           1/ell = 0.332 P^{1/3} sqrt(U/(nu x))  flat plate.
    EXACT: 1/ell = dTheta/dy(0) of the similarity solution for that P (so the thin-layer limit is exact).
  ell_T uses P=Pr, ell_v uses P=Sc.

## 3. Reference (resolved) plane problem
Unknowns T_I, rho_vI. Liquid side as in the plane model: uniform T_l, conductance A_l = k_l/d_l, d_l = d_g (below).
Gas: T(y)=T_I+(T_inf-T_I) Theta_Pr(y), rho_v(y)=rho_vI+(rho_vinf-rho_vI) Theta_Sc(y).
  q_g = k_g (T_inf-T_I) Theta_Pr'(0)   (heat the gas gives to the plane; ' = d/dy physical)
  mdot = D (rho_vI - rho_vinf) Theta_Sc'(0)        (evaporation > 0)
  mdot = kinetic law of sec. 1
  A_l (T_l - T_I) + q_g = L mdot                    (plane energy)
Solve: eliminate rho_vI from diffusion=kinetics (linear in rho_vI), scalar brentq in T_I on
[min(T_l,T_inf)-30, max(T_l,T_inf)+30], xtol 1e-13. Report residuals of all three plane equations (acceptance 2).
Reference fluxes: q_ref = A_l (T_l - T_I) (heat given by the liquid), mdot_ref.

## 4. Coarse interfacial cell
Gas part of the cell = layer 0<=y<=2 d_g. Cell gas state: T_g = mean of T(y) over [0,2 d_g], rho_v = mean of rho_v(y)
(quad, epsrel 1e-12). Liquid T_l as in sec. 3. Forces at the cell state: F_T=T_l-T_g, F_C=R_v T_g ln(p_sat(T_g)/p_v),
p_v=rho_v R_v T_g. Fluxes from block_tl(Tl,Tg,F_T,F_C,a,b,g) of cr2ccore (returns q, mdot) with
  a = k_l/d_l, b = k_g/d_Teff, g: 1/g = 1/g_D + 1/g_K, g_D = D (rho_sat(T_g)-rho_v)/(d_veff F_C) (linear form when
  |F_C|<1e-8 R_v T_g as SPEC_CR1), g_K as SPEC_CR1.
Variants:
  RES       d_Teff = d_veff = d_g
  MOD       d_Teff = ell_T G(2 d_g/ell_T), d_veff = ell_v G(2 d_g/ell_v), G(x)=1-(1-exp(-x))/x (use -expm1 for small x),
            ell from FIT
  MOD-EXACT as MOD, ell from EXACT
  MOD-PR    as MOD but ell_v = ell_T (vapour layer with Pr, i.e. Sc ignored)
Sweep 2 d_g/ell_T in {0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30} (ell_T from FIT of that geometry).

## 5. Cases (T_l, T_inf, rho_vinf)
  A evaporation into dry gas:   300, 300, 0
  B hot dry gas:                300, 350, 0
  C condensation:               290, 310, 0.9 rho_sat(310)
  D near equilibrium (linear):  300, 300.5, 0.99 rho_sat(300)
  K = case A with eps=0.04 (MOD only)
Geometries: planar stagnation, axisymmetric stagnation, flat plate.

## 6. Outputs (results_cr3.txt; plus cr3_table.csv with one row per geometry/case/variant/ratio)
- Header: model simplifications, Pr, Sc, Theta'(0) per geometry for Pr and Sc (eta units), the domain check.
- Table per geometry and case: ratio, d_Teff/d_g, d_veff/d_g, rel err of q and of mdot for RES, MOD, MOD-EXACT, MOD-PR
  (err = model/ref - 1).
- Shape test, no plane coupling: for each geometry, P in {Pr, Sc} and each ratio, the profile's own effective distance
  d_ref = (mean of Theta over [0,2d_g]) / Theta'(0)  vs ell_EXACT G(2 d_g/ell_EXACT); report d_model/d_ref - 1.

## 7. Acceptance checks (PASS/FAIL with numbers)
1. Similarity: planar K(0.7) = 0.4958 and axisymmetric K(0.7) = 0.4704 within 1e-3 (K as in s1_checks: theta'(0),
   and theta'(0)/sqrt(2) axisymmetric); Blasius f''(0)=0.33206 within 1e-4; domain change < 1e-6.
2. Reference plane residuals < 1e-10 relative (each equation scaled by its largest term).
3. Debug run with Sc forced equal to Pr: d_veff = d_Teff to 1e-14 and MOD = MOD-PR exactly.
4. RES variant at ratio 0.01 vs a direct call of cr2ccore.closure for mode "TL" is not required; instead check
   block_tl against the SPEC_CR1 FULL formulas re-typed by you with T_l latent (Lam = T_l L/T_g):
   q = [a(b + Lam g L/T_g) F_T + a Lam g F_C]/N, mdot = [a g (L/T_g) F_T + g (a+b) F_C]/N, N = a + b + Lam g L/T_g;
   agreement 1e-13 at 100 random states.
5. Shape test limits, every geometry and P: |d_model/d_ref - 1| < 1e-2 at ratio 0.01, and at large ratio the error
   decays as 1/ratio: (err*ratio) at ratio 30 equals (err*ratio) at ratio 10 within 15 %. Also report, per geometry
   and P, delta_star*Theta'(0) with delta_star = integral of (1-Theta) dy (the large-ratio limit predicts
   err*ratio -> delta_star*Theta'(0) - 1).
Do not tune anything to pass a check; if one fails, report it with numbers and stop.
Return: <= 25 lines: the acceptance results, then for case A and case D of each geometry the rel err of q and mdot at
ratios 0.1, 1, 10 for RES, MOD, MOD-EXACT, MOD-PR, and the shape-test max error over ratios per geometry and P.
