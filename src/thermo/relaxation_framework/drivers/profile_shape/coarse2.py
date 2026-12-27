"""Which part of the exchange at the first face (interfacial cell - neighbour) loses the flux. As coarse.py (axisymmetric stagnation point, linear reconstruction elsewhere), with the convected value
and the conductive flux of the faces nearest the plane made exact in turn: value = th2*th(face)/mean2 or gradient = (th2-th1)*th'(face)/(mean2-mean1), exact for the exact profile. Usage: python -I coarse2.py"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from prof import G_exp, G_lev, exact
from coarse import flow
Pr = 0.65; m, F = flow("axisym"); x, I, g = exact("axisym", Pr); l = 1/g
th = np.gradient(I, x, edge_order=2); dth = np.gradient(th, x, edge_order=2)
Th = lambda z: np.where(z/l < x[-1], np.interp(z/l, x, th), 1.0); dTh = lambda z: np.where(z/l < x[-1], np.interp(z/l, x, dth), 0.0)/l
Im = lambda z: l*np.where(z/l < x[-1], np.interp(z/l, x, I), I[-1]+z/l-x[-1])


lam, dlt = 0.13, 0.01
def switch(r): return (1-np.tanh((r-lam)/dlt))/3+(1-np.tanh((r-1/lam)/dlt))/6


GX, GW = np.polynomial.legendre.leggauss(12); dF = lambda z: (F(z+1e-5)-F(np.maximum(z-1e-5, 0)))/(z+1e-5-np.maximum(z-1e-5, 0))
def tang(zf): h = 0.5*np.diff(zf); z = 0.5*(zf[1:]+zf[:-1])[:, None]+h[:, None]*GX; zz = z.ravel(); return m*Pr*h*((dF(zz)*Th(zz)).reshape(z.shape)@GW)


def flux(dz, w, deff, order, nc, nd, cov=False, rest=False):
    """order of the convected value: 1 upwind cell mean, 2 linear, 3 WENO of the solver (weno_flux, on the cell means); nc, nd: number of faces next to the plane with exact convection, exact conduction;
    cov: exact mean of tangential velocity times theta in every cell instead of the product of the means; rest: gas of the interfacial cell at rest, the momentum layer starts at its outer face."""
    n = max(int(np.ceil((16.0-w)/dz)), 12); zf = np.concatenate([[0, w], w+dz*np.arange(1, n+1)]); N = n+1; zc = 0.5*(zf[1:]+zf[:-1]); f = m*Pr*(F(np.maximum(zf-w, 0)) if rest else F(zf)); M = np.diff(Im(zf))/np.diff(zf); q = M.copy()
    for it in range(1 if order < 3 else 200):
        A = np.zeros((N, N)); r = np.zeros(N); A[range(N), range(N)] = -(f[1:]-f[:-1]) if not cov else -tang(zf)/M
        for i in range(1, N):
            # Face i between cells i-1 and i; the gas flows towards the plane
            far = zf[i]/l > 6.0 or M[i]-M[i-1] < 1e-9
            c = dTh(zf[i])/(M[i]-M[i-1]) if i <= nd and not far else 1/(zc[i]-zc[i-1]); a, b, e = 1.0, 0.0, 0.0
            if i <= nc: a = Th(zf[i])/M[i]
            elif order == 2: a = (zf[i]-zc[i-1])/(zc[i]-zc[i-1]); b = 1-a
            elif order == 3:
                k = min(i+1, N-1); v = switch((abs(q[k]-q[i])+1e-15)/(abs(q[i]-q[i-1])+1e-15)); a, b, e = 0.5*(1+2*v), 0.5*(1-v), -0.5*v
                A[i-1, k] += f[i]*e; A[i, k] -= f[i]*e
            for k, s in ((i-1, 1.0), (i, -1.0)):
                A[k, i] += s*(c+f[i]*a); A[k, i-1] += s*(-c+f[i]*b)
        r[-1] -= f[-1]; A[0, 0] -= 1/deff; p = np.linalg.solve(A, r)
        if order < 3 or abs(p-q).max() < 1e-10: break
        q = 0.5*(p+q)
    return p[0]/deff


W = (np.arange(16)+0.5)/16; R = (0.26, 0.66, 0.72, 1.8, 5.3)
D = {"resolved": lambda w: w/2, "exponential": lambda w: l*G_exp(w/l), "Leveque": lambda w: l*G_lev(w/l)}
D["exact"] = lambda w: w/(w/l*w/l)*np.interp(w/l, x, I)
print("self-check, all faces and the first cell exact: flux/exact-1 = %.1e" % max(abs(flux(r*l, r*l*w, D["exact"](r*l*w), 2, 999, 999, cov=True)*l-1) for r in (0.66, 1.8) for w in (0.2, 0.9)))
print("mean flux/exact-1 [%] (rms over the plane positions); columns dx/ell =", *R)
for t, o, nc, nd, kw in (("linear", 2, 0, 0, {}), ("WENO of the solver", 3, 0, 0, {}), ("WENO, exact tangential term", 3, 0, 0, dict(cov=True)), ("WENO, gas of the interfacial cell at rest", 3, 0, 0, dict(rest=True))):
    print(t)
    for n, d in D.items():
        if n == "exact": continue
        q = [np.array([flux(r*l, r*l*w, d(r*l*w), o, nc, nd, **kw) for w in W])*l for r in R]; print(f"   {n:12s}", " ".join("%6.1f (%4.1f)" % (100*(a.mean()-1), 100*a.std()) for a in q))
