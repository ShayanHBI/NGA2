"""Options for the gas supply of the interfacial cells, 1D axisymmetric stagnation layer on a coarse mesh (cell 1 cut by the plane, gas 0..w, w uniform in (0,dx]).
Momentum: F'''+2FF''+1-F'^2=0 in finite volumes, G=F' per cell, F at the faces from continuity. Energy: conduction between barycentres, convected value from the WENO of the solver.
now: gas of cell 1 at rest (it moves with the liquid), momentum solved in the others. A: cell 1 has its own momentum. B: scalars convected with the exact F, or with F of the model (a_fit, Leveque velocity profile).
C: 'now' plus a zero-net-mass exchange S*(th_{i+1}-th_i) at faces 1 and 2, S the missing supply. Usage: python -I supply.py"""
import sys; sys.path.insert(0, "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/profile_shape")
import numpy as np
from scipy.optimize import fsolve
from prof import G_exp, G_lev, exact
from coarse import flow
m, Pr = 2.0, 0.65; m0, F = flow("axisym"); x, I, g = exact("axisym", Pr); l = 1/g; ZT = 12.0
FW = 1.311938; lu = 1/FW   # wall slope F''(0) of the velocity, length of the velocity layer
sw = lambda r: (1-np.tanh((r-0.13)/0.01))/3+(1-np.tanh((r-1/0.13)/0.01))/6
Fmod = lambda z, fa: fa*np.where(z > 0, z*G_lev(np.maximum(z, 1e-9)/lu*np.sqrt(fa)), 0.0)


def mesh(dz, w): n = max(int(np.ceil((ZT-w)/dz)), 8); zf = np.concatenate([[0, w], w+dz*np.arange(1, n+1)]); return zf, 0.5*(zf[1:]+zf[:-1])


def momentum(zf, zc, rest):
    """Cell means G of F'; G=1 outside. rest: G=0 in cell 1. Wall shear 2G/w (or of the cell at rest)."""
    dz = np.diff(zf); N = len(zc)
    def res(G):
        if rest: G = np.concatenate([[0.0], G])
        Ff = np.concatenate([[0], np.cumsum(G*dz)]); gf = np.concatenate([[0], (G[1:]*(zf[1:-1]-zc[:-1])+G[:-1]*(zc[1:]-zf[1:-1]))/np.diff(zc), [1.0]]); sh = np.concatenate([[G[0]/zc[0]], np.diff(G)/np.diff(zc), [0.0]])
        r = np.diff(sh+m*Ff*gf)-(m+1)*G**2*dz+dz; return r[1:] if rest else r
    G0 = np.clip(zc/1.5, 0.05, 1); s, _, ok, msg = fsolve(res, G0[1:] if rest else G0, full_output=True)
    if ok != 1 and abs(res(s)).max() > 1e-8: raise SystemExit("momentum: "+msg)
    G = np.concatenate([[0.0], s]) if rest else s; return G, np.concatenate([[0], np.cumsum(G*dz)])


def energy(zf, zc, Ff, deff, S=None):
    f = m*Pr*Ff; N = len(zc); q = np.clip(zc/l, 0.05, 1)
    for it in range(300):
        A = np.zeros((N, N)); r = np.zeros(N); A[range(N), range(N)] = -np.diff(f)
        for i in range(1, N):
            k = min(i+1, N-1); v = sw((abs(q[k]-q[i])+1e-15)/(abs(q[i]-q[i-1])+1e-15)); c = 1/(zc[i]-zc[i-1])+(m*Pr*S[i] if S is not None else 0.0)
            for j, s in ((i-1, 1.0), (i, -1.0)): A[j, i] += s*(c+f[i]*0.5*(1+2*v)); A[j, i-1] += s*(-c+f[i]*0.5*(1-v)); A[j, k] -= s*f[i]*0.5*v
        r[-1] -= f[-1]; A[0, 0] -= 1/deff; p = np.linalg.solve(A, r)
        if abs(p-q).max() < 1e-9: break
        q = 0.5*(p+q)
    return p[0]/deff*l


if __name__ == "__main__":
    R = {"Re 100, 25": 0.26, "Re 100, 10": 0.66, "Re 1000, 25": 0.72, "Re 1000, 10": 1.8, "Re 1e4, 10": 5.3}; W = (np.arange(10)+0.5)/10
    D = {"resolved": lambda w: w/2, "exponential": lambda w: l*G_exp(w/l), "Leveque": lambda w: l*G_lev(w/l)}
    z = np.array([0.3, 0.6, 1.2, 2.4]); print("supply of the model over the exact one, at z =", z, (Fmod(z, 1.0)/F(z)).round(3))
    out = {}; rat = {}
    for rn, r in R.items():
        for w in W:
            zf, zc = mesh(r*l, r*l*w); dz = np.diff(zf); Fe = F(zf); Gn, Fn = momentum(zf, zc, True); Ga, Fa = momentum(zf, zc, False); ge = np.diff(Fe)/dz
            rat.setdefault(rn, []).append([Gn[1]/ge[1], Gn[2]/ge[2], Ga[0]/ge[0], Ga[1]/ge[1], Fn[2]/Fe[2]])
            S1 = np.zeros(len(zf)); S1[1:3] = np.maximum(Fe-Fn, 0)[1:3]
            Fb = {"now (cell 1 at rest)": (Fn, None), "A own gas momentum": (Fa, None), "B exact supply": (Fe, None), "B model supply": (Fmod(zf, 1.0), None), "B model, a 20 % low": (Fmod(zf, 0.8), None), "C exchange, faces 1-2": (Fn, S1)}
            for o, (Ff, S) in Fb.items():
                for n, d in D.items(): out.setdefault((o, n), {}).setdefault(rn, []).append(energy(zf, zc, Ff, d(r*l*w), S))
    print("tangential speed over exact cell mean: now cell 2, cell 3 | A cell 1, cell 2 | normal velocity at face 2, now")
    for rn in R: print(f"   {rn:12s}", np.mean(rat[rn], 0).round(2))
    print("flux/exact-1 [%], mean over the plane positions:", " | ".join(R))
    for (o, n), v in out.items(): print(f"   {o:24s} {n:12s}", " ".join("%7.1f" % (100*(np.mean(v[rn])-1)) for rn in R))
