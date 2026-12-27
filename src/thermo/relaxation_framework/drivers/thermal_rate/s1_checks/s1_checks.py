import numpy as np, mpmath as mp, sympy as sp
from scipy.integrate import solve_bvp, quad
from scipy.special import erf, expm1

def solve(c, Pr, L):
    def rhs(x, y):
        return np.vstack([y[1], y[2], -(c*y[0]*y[2] + 1 - y[1]**2), y[4], -c*Pr*y[0]*y[4]])
    def bc(a, b):
        return np.array([a[0], a[1], a[3], b[1]-1, b[3]-1])
    x = np.linspace(0, L, 4001)
    y = np.vstack([x-1+np.exp(-x), 1-np.exp(-x), np.exp(-x), 1-np.exp(-x), np.exp(-x)])
    s = solve_bvp(rhs, bc, x, y, tol=1e-10, max_nodes=2000000)
    assert s.success, s.message
    # quadrature cross-check theta'(0)=1/int exp(-c Pr F)
    xx = np.linspace(0, L, 200001)
    from scipy.integrate import cumulative_trapezoid
    F = cumulative_trapezoid(s.sol(xx)[0], xx, initial=0)
    g = np.exp(-c*Pr*F)
    q = 1/np.trapz(g, xx)
    return s.y[2, 0], s.y[4, 0], q

out = []
P = lambda *a: out.append(" ".join(str(x) for x in a))
L1, L2 = 14.0, 28.0
P("=== CHECK A ===")
for name, c in (("Hiemenz", 1), ("Homann", 2)):
    fpp, _, _ = solve(c, 0.7, L1)
    P(f"{name} f''(0) = {fpp:.6f}  (L=28: {solve(c,0.7,L2)[0]:.6f})")
Kpl = lambda Pr, L=L1: solve(1, Pr, L)[1]
Kax = lambda Pr, L=L1: solve(2, Pr, L)[1]/np.sqrt(2)
mpl = lambda Pr: 0.5707*Pr**0.3945
max_ = lambda Pr: 0.5392*Pr**0.3825
P("Table 1 (L=14; maxdiff vs L=28 and vs quadrature formula in last cols)")
P("Pr   K_pl      model_pl   relerr_pl   K_ax      model_ax   relerr_ax   |dL_pl| |dL_ax| |dQ_pl| |dQ_ax|")
for Pr in (0.5, 0.6, 0.7, 0.8, 1.0, 2.0, 5.0):
    r1 = solve(1, Pr, L1); r2 = solve(1, Pr, L2)
    a1 = solve(2, Pr, L1); a2 = solve(2, Pr, L2)
    kp, ka = r1[1], a1[1]/np.sqrt(2)
    P(f"{Pr:<4} {kp:.6f} {mpl(Pr):.6f} {(mpl(Pr)-kp)/kp:+.3e}  {ka:.6f} {max_(Pr):.6f} {(max_(Pr)-ka)/ka:+.3e}  "
      f"{abs(r2[1]-r1[1])/kp:.1e} {abs(a2[1]-a1[1])/a1[1]:.1e} {abs(r1[2]-r1[1])/kp:.1e} {abs(a1[2]-a1[1])/a1[1]:.1e}")
    if Pr == 0.7:
        accA = (abs(kp-0.4958)/0.4958 <= 1e-3, abs(ka-0.4704)/0.4704 <= 1e-3, kp, ka)
P("Fits C*Pr^m (log-space LSQ)")
P("range           geometry   C        m")
for lab, prs in (("[0.6,1.0] 11pt", np.linspace(0.6, 1.0, 11)), ("[0.5,5] 20log", np.logspace(np.log10(0.5), np.log10(5), 20))):
    for geo, fn in (("planar", Kpl), ("axisym", Kax)):
        K = np.array([fn(p) for p in prs])
        m, lc = np.polyfit(np.log(prs), np.log(K), 1)
        P(f"{lab:<15} {geo:<9} {np.exp(lc):.4f}  {m:.4f}")
P(f"Acceptance A: K_pl(0.7)={accA[2]:.5f} (0.4958) {'PASS' if accA[0] else 'FAIL'}; K_ax(0.7)={accA[3]:.5f} (0.4704) {'PASS' if accA[1] else 'FAIL'}")

# ---------------- CHECK B
P("\n=== CHECK B === (delta=1, lambda=1, dT=1, T_I=0)")
P("2d/delta   d_eff/delta (quad)   delta*g(x)        relerr")
okB = True
for x in (1e-3, 0.1, 1, 3, 10, 100):
    d = x/2
    Tg = quad(lambda y: -expm1(-y), 0, x, epsabs=0, epsrel=1e-13, limit=500)[0]/x
    deff = Tg/1.0
    mp.mp.dps = 50
    xm = mp.mpf(x); gx = 1-(1-mp.e**(-xm))/xm
    err = abs(deff-float(gx))/float(gx)
    okB &= err <= 1e-10
    P(f"{x:<9g} {deff:.15e} {float(gx):.15e} {err:.2e}")
mp.mp.dps = 60
g = lambda x: 1-(1-mp.e**(-x))/x
P(f"limit d_eff/d at 2d/delta=1e-8: {float(g(mp.mpf('1e-8'))*2/mp.mpf('1e-8')):.12f}")
P(f"limit d_eff/delta at 2d/delta=1e8: {float(g(mp.mpf('1e8'))):.12f}")
P(f"Acceptance B: {'PASS' if okB else 'FAIL'}")

# ---------------- CHECK C
P("\n=== CHECK C ===")
eta, ep, s1, s2, k, A, k1, k2, A11, A22, U1, U2, A12, A21 = sp.symbols("eta etap s1 s2 kappa A kappa1 kappa2 A11 A22 U1 U2 A12 A21", real=True)
f = sp.Function("f")
# C1
h = 1 + k*eta
un = -A/h*sp.Integral(f(ep)/(1+k*ep), (ep, 0, eta))
u1 = (U1 + A*s1)*f(eta)/h
div2 = (sp.diff(u1, s1) + sp.diff(h*un, eta))/h
r1 = sp.simplify(div2.doit())
P("C1 2D residual:", r1)
# C2
h1 = 1 + k1*eta; h2 = 1 + k2*eta; km = (k1+k2)/2; hm = 1+km*eta
u1 = (U1 + A11*s1 + A12*s2)*f(eta)/hm
u2 = (U2 + A21*s1 + A22*s2)*f(eta)/hm
# derive: d(h1 h2 un)/deta = -(d(h2 u1)/ds1 + d(h1 u2)/ds2)
rhsP = sp.simplify(-(sp.diff(h2*u1, s1) + sp.diff(h1*u2, s2)))
unE = sp.Integral(rhsP.subs(eta, ep), (ep, 0, eta))/(h1*h2)
P("C2 derived integrand d(h1h2 un)/deta =", rhsP)
P("C2 u_n^E =", unE)
div3 = (sp.diff(h2*u1, s1) + sp.diff(h1*u2, s2) + sp.diff(h1*h2*unE, eta))/(h1*h2)
r2 = sp.simplify(div3)
P("C2 3D residual:", r2)
expected = -(1/(h1*h2))*sp.Integral((h2*A11 + h1*A22)*f(ep)/(1+km*ep), (ep, 0, eta))
# integrand equality check (inner h1,h2 depend on eta in sympy's rhsP; compare with expected integrand)
integ_exp = -(h2*A11 + h1*A22)*f(eta)/hm
P("C2 integrand - expected form:", sp.simplify(rhsP - integ_exp))
accC12 = (r1 == 0 and r2 == 0)

# C3
fn = lambda x: erf(x/2)
def uE(k1v, k2v, kt, A11v, A22v, e):
    I = quad(lambda t: ((1+k2v*t)*A11v + (1+k1v*t)*A22v)*fn(t)/(1+kt*t), 0, e, epsabs=1e-14, epsrel=1e-13)[0]
    return -I/((1+k1v*e)*(1+k2v*e))
def uM(k1v, k2v, trA, e):
    km_ = (k1v+k2v)/2
    return -trA/(1+km_*e)**2*quad(fn, 0, e, epsabs=1e-14, epsrel=1e-13)[0]
def uP(k1v, k2v, trA, e):
    ks = k1v+k2v
    return -trA/(1+ks*e)*quad(lambda t: fn(t)/(1+ks*t), 0, e, epsabs=1e-14, epsrel=1e-13)[0]
etas = [0.5, 1, 1.5, 2, 2.5]
P("Table 2: max_eta |u^X - u^exact|/max|u^exact|")
P("(k1,k2)    A            M_vs_E       P_vs_E_P     P_vs_E(km tangential)")
okM = True
for k1v, k2v in ((0.05, 0.05), (0.1, 0.1), (0.2, 0.2), (0.1, 0), (0.2, 0)):
    for (a11, a22) in ((1, 1), (1, 0), (1, -0.5)):
        tr = a11+a22
        km_ = (k1v+k2v)/2; ks = k1v+k2v
        E = np.array([uE(k1v, k2v, km_, a11, a22, e) for e in etas])
        EP = np.array([uE(k1v, k2v, ks, a11, a22, e) for e in etas])
        M = np.array([uM(k1v, k2v, tr, e) for e in etas])
        Pp = np.array([uP(k1v, k2v, tr, e) for e in etas])
        eM = np.max(abs(M-E))/np.max(abs(E)); eP = np.max(abs(Pp-EP))/np.max(abs(EP)); ePE = np.max(abs(Pp-E))/np.max(abs(E))
        if k1v == k2v: okM &= eM <= 1e-12
        P(f"({k1v},{k2v:<4}) diag({a11},{a22:<4}) {eM:.3e}   {eP:.3e}   {ePE:.3e}")
P(f"Acceptance C: C1 residual 0: {'PASS' if r1==0 else 'FAIL'}; C2 residual 0: {'PASS' if r2==0 else 'FAIL'}; M exact for k1=k2 (<=1e-12): {'PASS' if okM else 'FAIL'}")
open("/private/tmp/claude-501/s/292740284218/scratchpad/s1_checks/results.txt", "w").write("\n".join(out))
print("\n".join(out))
