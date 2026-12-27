"""Independent check of the 2D energy assembly at A=0: its solution put into the 1D planar balance written as in drivers/gas_supply/supply.py energy()."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from oblique import *
S = SIM["S"]; l = 1/S.g; res_max = 0.0; diff = []


def mesh(dz, w, ZT): n = max(int(np.ceil((ZT-w)/dz)), 8); zf = np.concatenate([[0, w], w+dz*np.arange(1, n+1)]); return zf, 0.5*(zf[1:]+zf[:-1])


def system(f, zc, q, deff):
    N = len(zc); A = np.zeros((N, N)); rh = np.zeros(N); A[range(N), range(N)] = -np.diff(f)
    for i in range(1, N):
        k = min(i+1, N-1); v = float(sw((abs(q[k]-q[i])+1e-15)/(abs(q[i]-q[i-1])+1e-15))); c = 1/(zc[i]-zc[i-1])
        for j, s in ((i-1, 1.0), (i, -1.0)): A[j, i] += s*(c+f[i]*0.5*(1+2*v)); A[j, i-1] += s*(-c+f[i]*0.5*(1-v)); A[j, k] -= s*f[i]*0.5*v
    rh[-1] -= f[-1]; A[0, 0] -= 1/deff
    return A, rh


for r in RR:
    for dn, G_ in (("resolved", None), ("exponential", G_exp), ("Leveque", G_lev)):
        for c in offsets(0):
            fl, G = setup("S", r, 0, c, H=40.0); E = Energy(G, fl); de = deffs(G, fl)
            phi = face_vel(G, G.fluxes(fl), 1.0)*G.w
            th, conv, _ = E.solve(G, fl, phi, np.zeros(G.nf), de[dn], False)
            T = th.reshape(G.nx, G.ny); i = G.nx//2; j0 = int(np.where(G.inter.reshape(G.nx, G.ny)[i])[0][0])
            w = (1-c)*r*l; col = T[i, j0:]; zf, zc = mesh(r*l, w, (len(col)-1)*r*l+w); zc = zc[:len(col)]; zf = zf[:len(col)+1]
            f = Pr*S.F(zf)[0]; deff = w/2 if G_ is None else l*G_(2*(w/2)/l)
            A, rh = system(f, zc, col, deff); res = np.abs(A@col-rh)[:-2].max(); res_max = max(res_max, res)
            # the 1D balance solved by its own relaxed Picard
            q = np.clip(zc/l, 0.05, 1)
            for it in range(3000):
                A, rh = system(f, zc, q, deff); p = np.linalg.solve(A, rh)
                if np.abs(p-q).max() < 1e-9: break
                q = 0.5*(p+q)
            diff.append((100*abs((p[0]/deff*l-1)-(col[0]/deff*l-1)), it < 2999, r, dn, round(float(c), 3)))
print("max residual of the 2D theta in the 1D balance (normal direction, A=0, S, all r, deff, offsets): %.1e" % res_max)
conv = [d for d in diff if d[1]]
print("1D Picard converged in %d of %d; where converged |flux err 1D - 2D| median %.2e, max %.2f points (%s)" % (len(conv), len(diff), np.median([d[0] for d in conv]), max(conv)[0], max(conv)[2:]))
# the case of largest difference: both solutions in the same balance
r = 1.8; c = offsets(0)[5]; fl, G = setup("S", r, 0, c, H=40.0); E = Energy(G, fl); de = deffs(G, fl); phi = face_vel(G, G.fluxes(fl), 1.0)*G.w
th, conv, _ = E.solve(G, fl, phi, np.zeros(G.nf), de["exponential"], False)
T = th.reshape(G.nx, G.ny); i = G.nx//2; j0 = int(np.where(G.inter.reshape(G.nx, G.ny)[i])[0][0]); col = T[i, j0:]; w = (1-c)*r*l
zf, zc = mesh(r*l, w, (len(col)-1)*r*l+w); zc = zc[:len(col)]; zf = zf[:len(col)+1]; f = Pr*S.F(zf)[0]; deff = l*G_exp(w/l)
q = np.clip(zc/l, 0.05, 1)
for it in range(3000):
    A, rh = system(f, zc, q, deff); p = np.linalg.solve(A, rh)
    if np.abs(p-q).max() < 1e-12: break
    q = 0.5*(p+q)
for nm, x in (("2D-code solution", col), ("1D-iteration solution", p)):
    A, rh = system(f, zc, x, deff); print(nm, x[:5].round(5), "flux err %+.4f" % (x[0]/deff*l-1), "residual %.1e" % np.abs(A@x-rh)[:-2].max())
