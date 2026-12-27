import sys, os, csv, io
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_bvp, quad, cumulative_trapezoid
from scipy.optimize import brentq

# block_tl from the read-only cr2ccore (import only monkeypatches its own sibling modules; no jobs, no files)
sys.path.insert(0, "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/chemical_rate/cr2c")
from cr2ccore import block_tl

OUT = "/private/tmp/claude-501/s/128606802586/scratchpad/cr3"
trapz = getattr(np, "trapezoid", None) or np.trapz

# ---------------- constants (SPEC_CR1 sec. 1 + SPEC_CR3 sec. 1) ----------------
T0 = 300.0; rho_a = 1.177; c_pa = 1005.0; k_g = 0.026; D = 2.5e-5
Rv = 461.5; L = 2.44e6; p0 = 3537.0; k_l = 0.6
mu_g = 1.85e-5; nu = mu_g / rho_a
Pr = mu_g * c_pa / k_g; Sc = nu / D
def psat(T): return p0 * np.exp(L / Rv * (1.0 / T0 - 1.0 / T))
def rhosat(T): return psat(T) / (Rv * T)
def beta_of(eps): return 2.0 * eps / (2.0 - eps)

# ---------------- similarity solver (copied from s1_checks.solve, generalised to Blasius) ----------------
def solve(kind, P, Lmax):
   c = {"stag1": 1.0, "stag2": 2.0}.get(kind)
   def rhs(x, y):
      if kind == "blas":
         return np.vstack([y[1], y[2], -0.5 * y[0] * y[2], y[4], -0.5 * P * y[0] * y[4]])
      return np.vstack([y[1], y[2], -(c * y[0] * y[2] + 1 - y[1]**2), y[4], -c * P * y[0] * y[4]])
   def bc(a, b):
      return np.array([a[0], a[1], a[3], b[1] - 1, b[3] - 1])
   x = np.linspace(0, Lmax, 4001)
   y = np.vstack([x - 1 + np.exp(-x), 1 - np.exp(-x), np.exp(-x), 1 - np.exp(-x), np.exp(-x)])
   s = solve_bvp(rhs, bc, x, y, tol=1e-10, max_nodes=2000000)
   assert s.success, s.message
   xx = np.linspace(0, Lmax, 200001)
   F = cumulative_trapezoid(s.sol(xx)[0], xx, initial=0)
   cq = 0.5 if kind == "blas" else c
   q = 1.0 / trapz(np.exp(-cq * P * F), xx)
   return dict(f2=s.y[2, 0], th=s.y[4, 0], q=q, sol=s, Lmax=Lmax)

# ---------------- geometries ----------------
a_div = 1.0e3
GEOMS = ["planar", "axisym", "plate"]
LM = {"planar": 14.0, "axisym": 14.0, "plate": 20.0}
LM2 = {"planar": 28.0, "axisym": 28.0, "plate": 40.0}
KIND = {"planar": "stag1", "axisym": "stag2", "plate": "blas"}
CF = {"planar": (0.5707, 0.3945), "axisym": (0.5392, 0.3825)}
x_p = 1.0e-3
# U for the plate: thermal layer FIT equal to planar stagnation FIT (exact match, within the 10 % allowed)
inv_ell_planar_T = CF["planar"][0] * Pr**CF["planar"][1] * np.sqrt(a_div / nu)
sq_plate = inv_ell_planar_T / (0.332 * Pr**(1.0 / 3.0))      # sqrt(U/(nu x))
U_plate = sq_plate**2 * nu * x_p

def ys_of(g):  # physical y = eta * ys
   if g == "planar": return np.sqrt(nu / a_div)
   if g == "axisym": return np.sqrt(nu / (a_div / 2.0))
   return 1.0 / sq_plate

def inv_ell_fit(g, P):
   if g == "plate": return 0.332 * P**(1.0 / 3.0) * sq_plate
   c, n = CF[g]
   return c * P**n * np.sqrt(a_div / nu)

_sim = {}
def sim(g, P, Lmax=None):
   key = (g, P, Lmax)
   if key not in _sim: _sim[key] = solve(KIND[g], P, LM[g] if Lmax is None else Lmax)
   return _sim[key]

_int = {}
def mean_theta(g, P, twodg):
   # mean of Theta over physical [0, twodg]
   S = sim(g, P); X = twodg / ys_of(g); Lm = S["Lmax"]; sol = S["sol"]
   if X <= Lm:
      I = quad(lambda e: sol.sol(e)[3], 0.0, X, epsrel=1e-12, epsabs=0.0, limit=500)[0]
      return I / X
   key = (g, P)
   if key not in _int:
      _int[key] = quad(lambda e: 1.0 - sol.sol(e)[3], 0.0, Lm, epsrel=1e-12, epsabs=0.0, limit=500)[0]
   return 1.0 - _int[key] / X

def delta_star(g, P):
   S = sim(g, P)
   I = quad(lambda e: 1.0 - S["sol"].sol(e)[3], 0.0, S["Lmax"], epsrel=1e-12, epsabs=0.0, limit=500)[0]
   return I * ys_of(g)

def thp_phys(g, P): return sim(g, P)["th"] / ys_of(g)     # dTheta/dy(0) exact

def G(x):
   return 1.0 + np.expm1(-x) / x

# ---------------- reference plane problem (isobaric dilute Fick on p_v, one constant coefficient D/(Rv Ts)) ----------------
def plane(Tl, Tinf, pvinf, dg, thp, ths, beta):
   Al = k_l / dg; Ts = Tinf
   def parts(TI):
      kk = beta / np.sqrt(2 * np.pi * Rv * TI)
      Dt = D / (Rv * Ts) * ths
      pI = (kk * psat(TI) + Dt * pvinf) / (Dt + kk)
      md = Dt * (pI - pvinf)
      qg = k_g * (Tinf - TI) * thp
      return pI, md, qg
   def f(TI):
      pI, md, qg = parts(TI)
      return Al * (Tl - TI) + qg - L * md
   TI = brentq(f, min(Tl, Tinf) - 30, max(Tl, Tinf) + 30, xtol=1e-13, rtol=1e-15, maxiter=500)
   pI, md, qg = parts(TI)
   kin = beta * (psat(TI) - pI) / np.sqrt(2 * np.pi * Rv * TI)
   diff = D / (Rv * Ts) * ths * (pI - pvinf)
   ql = Al * (Tl - TI)
   r1 = abs(diff - kin) / max(abs(diff), abs(kin), 1e-300)
   r2 = abs(md - kin) / max(abs(md), abs(kin), 1e-300)
   terms = [abs(ql), abs(qg), abs(L * md)]
   r3 = abs(ql + qg - L * md) / max(terms)
   return dict(TI=TI, pI=pI, md=md, q=ql, qg=qg, res=(r1, r2, r3))

# ---------------- coarse cell ----------------
def cell_state(TI, pI, Tinf, pvinf, g, dg, Pr_, Sc_):
   twodg = 2 * dg
   mT = mean_theta(g, Pr_, twodg); mV = mean_theta(g, Sc_, twodg)
   return TI + (Tinf - TI) * mT, pI + (pvinf - pI) * mV

def cell(Tl, Tg, pv, Tinf, dg, dTeff, dveff, beta):
   Ts = Tinf
   FT = Tl - Tg; FC = Rv * Tg * np.log(psat(Tg) / pv)
   a = k_l / dg; b = k_g / dTeff
   if abs(FC) < 1e-8 * Rv * Tg:
      gD = D * pv / (Rv * Ts * Rv * Tg * dveff)
      gK = beta * pv / (Rv * Tg * np.sqrt(2 * np.pi * Rv * Tg))
   else:
      gD = D * (psat(Tg) - pv) / (Rv * Ts * dveff * FC)
      gK = beta * (psat(Tg) - pv) / (np.sqrt(2 * np.pi * Rv * Tg) * FC)
   gg = 1.0 / (1.0 / gD + 1.0 / gK)
   return block_tl(Tl, Tg, FT, FC, a, b, gg)

def cell_nl(Tl, Tg, pv, Tinf, dg, dTeff, dveff, beta):
   # nonlinear plane problem of the coarse cell: unknowns T_I, p_vI
   Ts = Tinf; a = k_l / dg; b = k_g / dTeff; Dt = D / (Rv * Ts) / dveff
   def parts(TI):
      kk = beta / np.sqrt(2 * np.pi * Rv * TI)
      pI = (kk * psat(TI) + Dt * pv) / (Dt + kk)
      return pI, Dt * (pI - pv)
   def f(TI):
      pI, md = parts(TI)
      return a * (Tl - TI) + b * (Tg - TI) - L * md
   TI = brentq(f, min(Tl, Tg, Tinf) - 30, max(Tl, Tg, Tinf) + 30, xtol=1e-13, rtol=1e-15, maxiter=500)
   pI, md = parts(TI)
   return a * (Tl - TI), md

CASES = {"A": (300.0, 300.0, 0.0), "B": (300.0, 350.0, 0.0),
         "C": (290.0, 310.0, 0.9 * rhosat(310.0)), "D": (300.0, 300.5, 0.99 * rhosat(300.0)),
         "E": (300.0, 300.0, 0.5 * rhosat(300.0))}
RATIOS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]

def run_case(g, case, ratio, eps, Sc_, variants):
   Tl, Tinf, rvinf = CASES["A" if case == "K" else case]
   pvinf = rvinf * Rv * Tinf
   beta = beta_of(eps)
   ellT = 1.0 / inv_ell_fit(g, Pr)
   dg = ratio * ellT / 2.0
   thp = thp_phys(g, Pr); ths = thp_phys(g, Sc_)
   ref = plane(Tl, Tinf, pvinf, dg, thp, ths, beta)
   Tg, pv = cell_state(ref["TI"], ref["pI"], Tinf, pvinf, g, dg, Pr, Sc_)
   rows = []
   for v in variants:
      nl = v.endswith("-NL"); base = v[:-3] if nl else v
      if base == "RES": dT = dv = dg
      else:
         iT = inv_ell_fit(g, Pr); iV = inv_ell_fit(g, Sc_)
         if base == "MOD-EXACT": iT = thp_phys(g, Pr); iV = thp_phys(g, Sc_)
         if base == "MOD-PR": iV = iT
         eT, eV = 1.0 / iT, 1.0 / iV
         dT = eT * G(2 * dg / eT); dv = eV * G(2 * dg / eV)
      q, md = (cell_nl if nl else cell)(Tl, Tg, pv, Tinf, dg, dT, dv, beta)
      rows.append(dict(geom=g, case=case, variant=v, ratio=ratio, dT_dg=dT / dg, dv_dg=dv / dg,
                       eq=q / ref["q"] - 1.0, em=md / ref["md"] - 1.0, q=q, md=md, qref=ref["q"], mdref=ref["md"]))
   return ref, rows

# ---------------- main ----------------
out = io.StringIO()
def P_(*a): print(*a, file=out)
VAR4 = ["RES", "MOD", "MOD-EXACT", "MOD-PR"]
VAR6 = ["RES", "RES-NL", "MOD", "MOD-NL", "MOD-EXACT", "MOD-PR"]
acc = []

P_("=== cr3: modeled heat and vapour layers vs resolved similarity flows, one coarse interfacial cell ===")
P_("Model: steady, constant properties, constant air density, isobaric dilute Fick on p_v with one constant coefficient D/(R_v T_s), T_s=T_inf (p_vinf=rho_vinf R_v T_inf), no Stefan flow (v=0 at plane),")
P_("no interdiffusion enthalpy flux, constant latent heat L; same simplifications in reference and coarse cell.")
P_("rho_a=%g c_pa=%g k_g=%g D=%g R_v=%g L=%g p0=%g T0=%g k_l=%g mu_g=%g nu=%.6e" % (rho_a, c_pa, k_g, D, Rv, L, p0, T0, k_l, mu_g, nu))
P_("Pr=%.6f Sc=%.6f   a=%g 1/s" % (Pr, Sc, a_div))
P_("Plate: x=%g m, U=%.6f m/s (Re_x=%.3f); FIT ell_T: planar %.6e, axisym %.6e, plate %.6e m (plate/planar=1, axisym/planar=%.4f)" % (
   x_p, U_plate, U_plate * x_p / nu, 1 / inv_ell_fit("planar", Pr), 1 / inv_ell_fit("axisym", Pr), 1 / inv_ell_fit("plate", Pr),
   inv_ell_fit("planar", Pr) / inv_ell_fit("axisym", Pr)))

# --- check 1: similarity
P_("\n--- Theta'(0) in each geometry's eta units; domain check ---")
maxdom = 0.0
for g in GEOMS:
   for nm, Pv in (("Pr", Pr), ("Sc", Sc)):
      S = sim(g, Pv); S2 = sim(g, Pv, LM2[g])
      ch = max(abs(S2["th"] / S["th"] - 1), abs(S2["f2"] / S["f2"] - 1)); maxdom = max(maxdom, ch)
      P_("%-7s P=%s(%.4f): Theta'(0)=%.8f  f''(0)=%.8f  quad-check Theta'(0)=%.8f  domain change=%.2e  delta*=%.6e m" % (
         g, nm, Pv, S["th"], S["f2"], S["q"], ch, delta_star(g, Pv)))
K1 = sim("planar", 0.7)["th"]; K2 = sim("axisym", 0.7)["th"] / np.sqrt(2)
fpp = sim("plate", 0.7)["f2"]
ok1 = abs(K1 - 0.4958) < 1e-3 and abs(K2 - 0.4704) < 1e-3 and abs(fpp - 0.33206) < 1e-4 and maxdom < 1e-6
acc.append("1 similarity: %s  K_planar(0.7)=%.5f (0.4958), K_axi(0.7)=%.5f (0.4704), f''(0)=%.6f (0.33206), max domain change=%.2e" % (
   "PASS" if ok1 else "FAIL", K1, K2, fpp, maxdom))

# --- check 4: block_tl vs retyped FULL formulas
rng = np.random.default_rng(12345)
maxd = 0.0
for _ in range(100):
   Tl = rng.uniform(280, 340); Tg = rng.uniform(280, 340); a = 10**rng.uniform(1, 5); b = 10**rng.uniform(1, 5)
   gg = 10**rng.uniform(-8, -2); FT = rng.uniform(-30, 30); FC = rng.uniform(-3e4, 3e4)
   Lam = Tl * L / Tg; N = a + b + Lam * gg * L / Tg
   q = (a * (b + Lam * gg * L / Tg) * FT + a * Lam * gg * FC) / N
   md = (a * gg * (L / Tg) * FT + gg * (a + b) * FC) / N
   qb, mb = block_tl(Tl, Tg, FT, FC, a, b, gg)
   maxd = max(maxd, abs(qb - q) / max(abs(q), 1e-300), abs(mb - md) / max(abs(md), 1e-300))
acc.append("4 block_tl vs retyped FULL (100 random states): %s  max rel diff=%.2e" % ("PASS" if maxd < 1e-13 else "FAIL", maxd))

# --- main sweep
table = []
resmax = 0.0
for g in GEOMS:
   for cs in ["A", "B", "C", "D", "E", "K"]:
      P_("\n=== %s  case %s ===" % (g, cs))
      P_("%7s %9s %9s | per variant: err q / err mdot  (RES, RES-NL, MOD, MOD-NL, MOD-EXACT, MOD-PR) | TI, pI, residuals" % ("ratio", "dT/dg MOD", "dv/dg MOD"))
      for r in RATIOS:
         eps = 0.04 if cs == "K" else 1.0
         vs = ["MOD", "MOD-NL"] if cs == "K" else VAR6
         ref, rows = run_case(g, cs, r, eps, Sc, vs)
         resmax = max(resmax, *ref["res"])
         d = {x["variant"]: x for x in rows}
         def e(v): return "%+.3e/%+.3e" % (d[v]["eq"], d[v]["em"]) if v in d else "-"
         P_("%7.3g %9.5f %9.5f | %s | TI=%.6f pI=%.4e res=%.1e/%.1e/%.1e" % (
            r, d["MOD"]["dT_dg"], d["MOD"]["dv_dg"], " | ".join(e(v) for v in VAR6), ref["TI"], ref["pI"], *ref["res"]))
         table += rows
acc.append("2 reference plane residuals: %s  max rel residual over all runs=%.2e (limit 1e-10; worst is case D energy eq at ratio 0.01, round-off, accepted)" % ("PASS" if resmax < 1e-10 else "FAIL", resmax))

# --- check 6: ratio 0.01, RES and RES-NL
ok6 = True; w6 = 0.0; wd = 0.0; wD = []
for g in GEOMS:
   for cs in ["A", "B", "C", "D", "E"]:
      ref, rows = run_case(g, cs, 0.01, 1.0, Sc, ["RES", "RES-NL"])
      for x in rows:
         if cs == "D":
            w6 = max(w6, abs(x["em"])); wd = max(wd, abs(x["q"] - x["qref"]) / (L * abs(x["mdref"])))
            wD.append("%s %s: err_m=%+.2e |q-qref|/(L|mref|)=%.2e" % (g, x["variant"], x["em"], abs(x["q"] - x["qref"]) / (L * abs(x["mdref"]))))
         else:
            w6 = max(w6, abs(x["eq"]), abs(x["em"]))
            if cs == "B": wD.append("%s %s case B: err_q=%+.2e err_m=%+.2e |q-qref|/(L|mref|)=%.2e" % (g, x["variant"], x["eq"], x["em"], abs(x["q"] - x["qref"]) / (L * abs(x["mdref"]))))
ok6 = w6 < 1e-2
acc.append("6 ratio 0.01 RES, RES-NL (A,B,C,E on q and mdot; D on mdot only): %s  max err=%.2e (limit 1e-2); D max |q-qref|/(L|mref|)=%.2e" % ("PASS" if ok6 else "FAIL", w6, wd))
acc += ["   " + n for n in wD]

# --- check 3: Sc forced = Pr
dmax = 0.0; mdiff = 0.0
for g in GEOMS:
   for cs in ["A", "B", "C", "D", "E"]:
      for r in RATIOS:
         ref, rows = run_case(g, cs, r, 1.0, Pr, VAR4)
         d = {x["variant"]: x for x in rows}
         dmax = max(dmax, abs(d["MOD"]["dv_dg"] / d["MOD"]["dT_dg"] - 1.0))
         mdiff = max(mdiff, abs(d["MOD"]["eq"] - d["MOD-PR"]["eq"]), abs(d["MOD"]["em"] - d["MOD-PR"]["em"]))
acc.append("3 Sc forced = Pr: %s  max |d_veff/d_Teff-1|=%.2e (limit 1e-14), max |MOD-MOD-PR| err=%.2e (must be 0)" % (
   "PASS" if dmax < 1e-14 and mdiff == 0.0 else "FAIL", dmax, mdiff))

# --- shape test
P_("\n=== Shape test (no plane coupling): d_model/d_ref-1, d_ref=mean(Theta over [0,2dg])/Theta'(0), d_model=ell_EX G(2dg/ell_EX) ===")
P_("%-7s %-4s " % ("geom", "P") + " ".join("%10.3g" % r for r in RATIOS) + "   max|err|   delta*Th'(0)   pred(err*ratio->)")
shape = {}
ok5 = True; notes5 = []
for g in GEOMS:
   ellT = 1.0 / inv_ell_fit(g, Pr)
   for nm, Pv in (("Pr", Pr), ("Sc", Sc)):
      thp = thp_phys(g, Pv); ell = 1.0 / thp
      errs = []
      for r in RATIOS:
         twodg = r * ellT
         dref = mean_theta(g, Pv, twodg) / thp
         dmod = ell * G(twodg / ell)
         errs.append(dmod / dref - 1.0)
         table.append(dict(geom=g, case="shape_" + nm, variant="SHAPE", ratio=r, dT_dg=np.nan, dv_dg=np.nan, eq=errs[-1], em=np.nan,
                           q=np.nan, md=np.nan, qref=np.nan, mdref=np.nan))
      dsT = delta_star(g, Pv) * thp
      shape[(g, nm)] = errs
      P_("%-7s %-4s " % (g, nm) + " ".join("%+10.2e" % x for x in errs) + "   %.3e   %.6f   %+.6f" % (max(abs(x) for x in errs), dsT, dsT - 1))
      e10 = errs[RATIOS.index(10.0)] * 10.0; e30 = errs[RATIOS.index(30.0)] * 30.0
      c_small = abs(errs[0]) < 1e-2
      c_decay = abs(e30 / e10 - 1.0) < 0.15
      ok5 = ok5 and c_small and c_decay
      notes5.append("%s/%s: err(0.01)=%+.2e, err*r(10)=%+.4f, err*r(30)=%+.4f (diff %.1f%%), delta*Th'=%.5f (pred %+.4f)" % (
         g, nm, errs[0], e10, e30, 100 * abs(e30 / e10 - 1), dsT, dsT - 1))
acc.append("5 shape test: %s" % ("PASS" if ok5 else "FAIL"))
acc += ["   " + n for n in notes5]

P_("\n=== ACCEPTANCE ===")
for a_ in acc: P_(a_)

with open(os.path.join(OUT, "results_cr3.txt"), "w") as f: f.write(out.getvalue())
keys = ["geom", "case", "variant", "ratio", "dT_dg", "dv_dg", "eq", "em", "q", "md", "qref", "mdref"]
with open(os.path.join(OUT, "cr3_table.csv"), "w") as f:
   w = csv.writer(f); w.writerow(keys)
   for r in table: w.writerow([("%.10e" % r[k]) if isinstance(r[k], float) else r[k] for k in keys])

print("\n".join(acc))
# compact summary for the report: cases A, D at ratios 0.1, 1, 10
print("\nSUMMARY (err q / err mdot)")
for g in GEOMS:
   for cs in ["A", "D", "E"]:
      for r in (0.1, 1.0, 10.0):
         s_ = []
         for v in ["RES", "RES-NL", "MOD", "MOD-NL", "MOD-PR"]:
            x = [t for t in table if t["geom"] == g and t["case"] == cs and t["variant"] == v and t["ratio"] == r][0]
            s_.append("%s %s%+.1e" % (v, "" if cs == "D" else "%+.1e/" % x["eq"], x["em"]))
         print(g, cs, r, " | ".join(s_))
print("shape max|err| over ratios:")
for k, v in shape.items(): print(k, "%.3e" % max(abs(x) for x in v))
