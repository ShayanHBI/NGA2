"""Steady stagnation-point layer on a coarse mesh: total flux at the plane against the exact one, for the models of the interfacial cell and the reconstruction of the convected value.
Finite volumes along the normal, first cell cut by the plane (gas 0..2 d_g, 2 d_g uniform in (0,dx]), exact velocity at the faces, conduction between cell means over the distance of the barycentres.
theta=0 at the plane, 1 outside. Cell balance: theta_i*[F]+... = -[F*theta_face]: m Pr (F_{i+1} th_{i+1/2} - F_i th_{i-1/2} - (F_{i+1}-F_i) th_i) + [dtheta/dz] = 0. Usage: python -I coarse.py"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from prof import G_exp, G_erf, G_lev, FLOW, exact


def flow(fl):
    m, b, lo, hi = FLOW[fl]; zm = 5.0; f3 = lambda z, y: [y[1], y[2], -m*y[0]*y[2]-b*(1-y[1]**2)]
    ev = lambda z, y: abs(y[1])-2.0
    ev.terminal = True
    s = brentq(lambda s: solve_ivp(f3, (0, zm), [0, 0, s], events=ev, rtol=1e-11, atol=1e-13).y[1, -1]-1, lo, hi, xtol=1e-14)
    q = solve_ivp(f3, (0, zm), [0, 0, s], dense_output=True, rtol=1e-11, atol=1e-13); return m, lambda z: np.where(z < zm, q.sol(np.minimum(z, zm))[0], q.y[0, -1]+z-zm)


def flux(m, F, Pr, dz, w, deff, order, ztop=16.0):
    """Flux at the plane, first cell of height w=2 d_g, the others dz; order 1: upwind cell value, 2: linear between the two cell means, 0: exact profile value at the face (deff also exact)."""
    n = max(int(np.ceil((ztop-w)/dz)), 12); zf = np.concatenate([[0, w], w+dz*np.arange(1, n+1)]); N = n+1; zc = 0.5*(zf[1:]+zf[:-1]); f = m*Pr*F(zf); A = np.zeros((N, N)); r = np.zeros(N)
    for i in range(N):
        A[i, i] -= f[i+1]-f[i]
        if i < N-1:
            c = 1/(zc[i+1]-zc[i]); A[i, i+1] += c; A[i, i] -= c
            a = 1.0 if order == 1 else (zf[i+1]-zc[i])/(zc[i+1]-zc[i]); A[i, i+1] += f[i+1]*a; A[i, i] += f[i+1]*(1-a)
        else:
            r[i] -= f[i+1]
        if i > 0:
            c = 1/(zc[i]-zc[i-1]); A[i, i-1] += c; A[i, i] -= c
            a = 1.0 if order == 1 else (zf[i]-zc[i-1])/(zc[i]-zc[i-1]); A[i, i] -= f[i]*a; A[i, i-1] -= f[i]*(1-a)
        else:
            A[i, i] -= 1/deff
    return np.linalg.solve(A, r)[0]/deff


if __name__ == "__main__":
    Pr = 0.65; W = (np.arange(24)+0.5)/24
    M = {"resolved": lambda l, w: w/2, "exponential": lambda l, w: l*G_exp(w/l), "erf": lambda l, w: l*G_erf(w/l), "Leveque": lambda l, w: l*G_lev(w/l)}
    for fl in ("axisym", "planar"):
        m, F = flow(fl); x, I, g = exact(fl, Pr); l = 1/g
        print(f"{fl}, Pr {Pr}: mean over the plane positions of flux/exact-1 [%], and its rms over the positions; dx/ell = {'0.26 (Re 100, 25), 0.66 (Re 100, 10), 0.72 (Re 1000, 25), 1.8 (Re 1000, 10), 5.3 (Re 1e4, 10)'}")
        for order in (1, 2):
            print("  convected value:", {1: "upwind cell mean", 2: "linear between cell means"}[order])
            for n, d in M.items():
                o = []
                for r in (0.02, 0.26, 0.66, 0.72, 1.8, 5.3):
                    if r == 0.02:
                        q = np.array([flux(m, F, Pr, r*l, r*l*w, d(l, r*l*w), order, 10.0) for w in (0.3, 0.8)])*l
                    else:
                        q = np.array([flux(m, F, Pr, r*l, r*l*w, d(l, r*l*w), order) for w in W])*l
                    o.append("%6.1f (%4.1f)" % (100*(q.mean()-1), 100*q.std()))
                print(f"    {n:12s}", " ".join(o))
