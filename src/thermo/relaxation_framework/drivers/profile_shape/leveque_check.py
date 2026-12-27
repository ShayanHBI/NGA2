"""Checks of the Leveque layer in thermal_rate.tex: G against quadrature, limits, bound."""
import numpy as np
from math import gamma
from scipy.integrate import quad
from scipy.special import gammainc
c = gamma(4/3)**3
th = lambda x: gammainc(1/3, c*x**3)
G = lambda x: th(x)-gamma(2/3)*gammainc(2/3, c*x**3)/(3*c**(2/3)*x)
e = [abs(quad(th, 0, x, epsabs=1e-14, epsrel=1e-13, limit=400, points=[min(1.0, x/2)])[0]/x/G(x)-1) for x in np.logspace(-2, 2, 41)]
x = np.logspace(-3, 4, 4000)
print("c %.6f  max rel. error of G against quadrature %.1e" % (c, max(e)))
print("G(x)/(x/2-c x^4/20)-1 at 0.1: %.1e ; x(1-G) at 1e3: %.5f" % (G(0.1)/(0.05-c*1e-4/20)-1, 1e3*(1-G(1e3))))
print("max G/min(1,x/2): %.12f" % (G(x)/np.minimum(1, x/2)).max())
xx = np.linspace(.01, 20, 20000); r = (1-(1-np.exp(-xx))/xx)/G(xx); print("exponential over Leveque d_eff: min %.4f at x=%.2f" % (r.min(), xx[r.argmin()]))
