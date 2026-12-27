"""Shape of the modeled layer: mean-value function G(x) of the profile over 0..x (x=2 d_g/ell, ell the exact conduction length, unit slope at the plane), d_eff=ell*G.
Exact similarity profiles (planar and axisymmetric stagnation point, flat plate) against the exponential, the error function and the Leveque profile. Usage: python -I prof.py"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import erf, gamma, gammainc
S = np.sqrt(np.pi)/2; C = gamma(4/3)**3
G_exp = lambda x: 1+np.expm1(-x)/x
G_erf = lambda x: erf(S*x)+np.expm1(-(S*x)**2)/(np.sqrt(np.pi)*S*x)
# Leveque: theta(x)=int_0^x exp(-C s^3) ds; mean = theta(x)-(1/x) int_0^x s exp(-C s^3) ds
G_lev = lambda x: gammainc(1/3, C*x**3)-gamma(2/3)*gammainc(2/3, C*x**3)/(3*C**(2/3)*x)
FLOW = {"planar": (1.0, 1.0, 1.1, 1.4), "axisym": (2.0, 1.0, 1.2, 1.5), "plate": (0.5, 0.0, 0.2, 0.5)}


def exact(flow, Pr):
    """F'''+m F F''+b(1-F'^2)=0, theta''+m Pr F theta'=0. Returns x, int_0^x theta, and the wall gradient; F continues linearly beyond the end zm of the flow integration."""
    m, b, lo, hi = FLOW[flow]; zm = 5.0 if b else 8.0
    f3 = lambda z, y: [y[1], y[2], -m*y[0]*y[2]-b*(1-y[1]**2)]
    ev = lambda z, y: abs(y[1])-2.0
    ev.terminal = True
    kw = dict(rtol=1e-11, atol=1e-13)
    s = brentq(lambda s: solve_ivp(f3, (0, zm), [0, 0, s], events=ev, **kw).y[1, -1]-1, lo, hi, xtol=1e-14)
    q = solve_ivp(f3, (0, zm), [0, 0, s], dense_output=True, **kw); Fm = q.y[0, -1]
    F = lambda z: q.sol(z)[0] if z < zm else Fm+z-zm
    ze = 14.0; h = solve_ivp(lambda z, y: [m*Pr*F(z), np.exp(-y[0]), y[1]], (0, ze), [0, 0, 0], dense_output=True, max_step=0.1, **kw)
    z = np.linspace(0, ze, 4001); y = h.sol(z); g = 1/y[1, -1]
    return g*z, y[2]*g*g, g


if __name__ == "__main__":
    X = np.array([0.1, 0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 3.5, 5.0, 10.0, 30.0])
    G = lambda e, X: np.where(X < e[0][-1], np.interp(X, e[0], e[1]), e[1][-1]+(X-e[0][-1]))/X
    p = lambda n, v: print(f"{n:22s}", " ".join(f"{q:7.2f}" for q in v))
    p("x=2dg/ell", X); print("flux error of the candidate against the exact profile, G_exact/G-1 in %, exact ell")
    for Pr in (0.6, 0.7, 1.0, 3.0):
        for fl in FLOW:
            e = exact(fl, Pr); g = G(e, X); print(f"Pr {Pr} {fl}: wall gradient {e[2]:.5f}, displacement length/ell {e[0][-1]-e[1][-1]:.4f}")
            for n, c in (("exponential", G_exp), ("erf", G_erf), ("Leveque", G_lev)): p("   "+n, 100*(g/c(X)-1))
    print("displacement length/ell: exponential 1, erf %.4f, Leveque %.4f" % (2/np.pi, quad(lambda s: 1-gammainc(1/3, C*s**3), 0, 6)[0]))
    for n, c, t in (("erf", G_erf, lambda s: erf(S*s)), ("Leveque", G_lev, lambda s: gammainc(1/3, C*s**3))):
        print(n, "closed form against quadrature, max rel. %.1e; max G/min(x/2,1) %.6f" % (max(abs(quad(t, 0, a, epsabs=1e-14, epsrel=1e-13)[0]/a/c(a)-1) for a in X), max(c(a)/min(a/2, 1) for a in np.logspace(-2, 3, 200))))
