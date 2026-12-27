"""Reference: steady axisymmetric flow and scalar past a sphere (R=1, U=1, nu=2/Re, D=nu/0.65).

Angle th is measured from the FRONT stagnation point (-x side): x=-r cos th, rho=r sin th.
psi (per 2 pi): u_x=(1/rho) dpsi/drho, u_rho=-(1/rho) dpsi/dx; far away psi=0.5 rho^2, u_x=+1.
Spherical: u_r=-(dpsi/dth)/(r^2 sin th), u_th=(dpsi/dr)/(r sin th).

load(Re).psi(r,th), .c(r,th), .q(th)=dc/dr at r=1, .qint(th1,th2)=int q sin th dth,
.Re, .Sh, .r_out, .th_sep (radians from the front).
Command line: python ref.py solve NAME Nr Nt r_out beta [Re ...]
              python ref.py refine SRC NAME Nr Nt r_out beta [Re ...]   (start from grid SRC)
"""
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__))
SC = 0.65
# Grids used by load(): name -> (Nr, Nt, r_out, beta of the ln r stretching)
GRIDS = {"base": (200, 160, 60.0, 3.0), "fine": (400, 320, 60.0, 3.0),
         "xfine": (600, 480, 60.0, 3.0)}
RES = [100, 400, 1600]


def npz_path(name, Re):
    return os.path.join(HERE, "sol_%s_Re%d.npz" % (name, Re))


# ---------------------------------------------------------------- grid
class Grid:
    def __init__(self, Nr, Nt, r_out, beta):
        self.Nr, self.Nt, self.r_out, self.beta = Nr, Nt, r_out, beta
        self.hx = 1.0/Nr
        self.ht = np.pi/Nt
        self.xi = np.linspace(0.0, 1.0, Nr+1)
        self.s = self.S(self.xi)
        self.r = np.exp(self.s)
        self.th = np.linspace(0.0, np.pi, Nt+1)

    def S(self, xi):
        return np.log(self.r_out)*np.expm1(self.beta*xi)/np.expm1(self.beta)

    def dS(self, xi):
        return np.log(self.r_out)*self.beta*np.exp(self.beta*xi)/np.expm1(self.beta)


def d1d2(x):
    """3-point first and second derivative matrices on a nonuniform grid (end rows zero)."""
    n = x.size
    i = np.arange(1, n-1)
    hm, hp = x[i]-x[i-1], x[i+1]-x[i]
    rows = np.r_[i, i, i]
    cols = np.r_[i-1, i, i+1]
    v1 = np.r_[-hp/(hm*(hm+hp)), (hp-hm)/(hm*hp), hm/(hp*(hm+hp))]
    v2 = np.r_[2.0/(hm*(hm+hp)), -2.0/(hm*hp), 2.0/(hp*(hm+hp))]
    return (sp.csr_matrix((v1, (rows, cols)), shape=(n, n)),
            sp.csr_matrix((v2, (rows, cols)), shape=(n, n)))


# ---------------------------------------------------------------- flow
class Flow:
    """Unknowns: phi = psi - 0.5 r^2 sin^2 th and f = rho*omega, nodes (i,j)."""

    def __init__(self, g):
        self.g = g
        ni, nj = g.Nr+1, g.Nt+1
        self.ni, self.nj, n = ni, nj, ni*nj
        self.n = n
        Ds, Dss = d1d2(g.s)
        Dt, _ = d1d2(g.th)
        # sin th d/dth((1/sin th) d/dth) = sin^2 th d2/dmu2, mu=cos th (exact for sin^2 th)
        _, Dmm = d1d2(-np.cos(g.th))
        Lt = sp.diags(np.sin(g.th)**2) @ Dmm
        Is, It = sp.identity(ni), sp.identity(nj)
        self.Ds = sp.kron(Ds, It, format="csr")
        self.Dt = sp.kron(Is, Dt, format="csr")
        self.E = (sp.kron(Dss-Ds, It) + sp.kron(Is, Lt)).tocsr()

        R = np.repeat(g.r, nj)
        T = np.tile(g.th, ni)
        I = np.repeat(np.arange(ni), nj)
        J = np.tile(np.arange(nj), ni)
        self.R, self.T = R, T
        st = np.sin(T)
        st[(J == 0) | (J == g.Nt)] = 0.0
        self.st = st
        self.psiu = 0.5*R**2*st**2
        self.psiu_s = R**2*st**2
        self.psiu_t = R**2*st*np.cos(T)

        # Omega = f/(r sin th)^2 with even-symmetry extrapolation to the axis
        inner = (J > 0) & (J < g.Nt)
        inv = np.zeros(n)
        inv[inner] = 1.0/(R[inner]*st[inner])**2
        M = sp.diags(inv).tolil()
        for i in range(ni):
            a = i*nj
            M[a, a+1] = 4.0/3.0*inv[a+1]
            M[a, a+2] = -1.0/3.0*inv[a+2]
            b = a+g.Nt
            M[b, b-1] = 4.0/3.0*inv[b-1]
            M[b, b-2] = -1.0/3.0*inv[b-2]
        self.M = M.tocsr()
        self.DsM = (self.Ds @ self.M).tocsr()
        self.DtM = (self.Dt @ self.M).tocsr()

        self.int_ = inner & (I > 0) & (I < g.Nr)
        self.axis = ~inner
        self.wall = inner & (I == 0)
        self.out = inner & (I == g.Nr)
        self.build_boundary()

    def build_boundary(self):
        g, n, nj = self.g, self.n, self.nj
        P = sp.lil_matrix((n, 2*n))   # psi-equation boundary rows
        F = sp.lil_matrix((n, 2*n))   # f-equation boundary rows
        bp = np.zeros(n)
        bf = np.zeros(n)
        for k in np.flatnonzero(self.axis):
            P[k, k] = 1.0
            F[k, n+k] = 1.0
        h2 = 2.0*(g.hx*g.dS(0.0))**2
        for k in np.flatnonzero(self.wall):
            P[k, k] = 1.0
            bp[k] = self.psiu[k]              # phi = -psi_uniform
            F[k, n+k] = 1.0
            F[k, k+nj] = 8.0/h2
            F[k, k+2*nj] = -1.0/h2
            bf[k] = (8.0*self.psiu[k+nj]-self.psiu[k+2*nj])/h2
        ratio = g.r[-1]/g.r[-2]
        for k in np.flatnonzero(self.out):
            P[k, k] = 1.0
            F[k, n+k] = 1.0
            if self.T[k] >= 0.5*np.pi-1e-12:  # rear half: zero gradient of omega
                F[k, n+k-nj] = -ratio
        self.Pb, self.Fb = P.tocsr(), F.tocsr()
        self.bp, self.bf = bp, bf
        keep = sp.diags(self.int_.astype(float))
        Z = sp.csr_matrix((n, n))
        # linear psi equation: E phi + r^2 f = 0
        self.Jp = (sp.hstack([keep @ self.E, keep @ sp.diags(self.R**2)]) + self.Pb).tocsr()
        self.Ek = keep @ self.E
        self.Z = Z

    def residual(self, u, nu, jac=False):
        n = self.n
        phi, f = u[:n], u[n:]
        k = self.int_
        rs = self.R*self.st
        psis = self.psiu_s + self.Ds @ phi
        psit = self.psiu_t + self.Dt @ phi
        Om_s = self.DsM @ f
        Om_t = self.DtM @ f
        Rp = self.Jp @ u + self.bp
        Rf = np.where(k, rs*(psis*Om_t-psit*Om_s) - nu*(self.E @ f), 0.0)
        Rf = Rf + self.Fb @ u + self.bf
        # row scaling: keep both equations of order one near the wall
        res = np.r_[Rp, Rf]
        if not jac:
            return res
        w = np.where(k, 1.0, 0.0)
        Jphi = sp.diags(w*rs*Om_t) @ self.Ds - sp.diags(w*rs*Om_s) @ self.Dt
        Jf = (sp.diags(w*rs*psis) @ self.DtM - sp.diags(w*rs*psit) @ self.DsM
              - nu*(sp.diags(w) @ self.E))
        Jflow = sp.hstack([Jphi, Jf]) + self.Fb
        return res, sp.vstack([self.Jp, Jflow]).tocsc()

    def perm(self):
        """Nested-dissection ordering of the 2x2 node blocks (SuperLU fill reduction)."""
        ni, nj = self.ni, self.nj
        order = []

        def nd(i0, i1, j0, j1):
            a, b = i1-i0, j1-j0
            if a*b <= 24 or min(a, b) <= 3:
                order.extend(i*nj+j for i in range(i0, i1) for j in range(j0, j1))
                return
            # separator two nodes wide: wall formula and axis extrapolation reach 2 nodes
            if a >= b:
                m = (i0+i1)//2
                nd(i0, m-1, j0, j1)
                nd(m+1, i1, j0, j1)
                order.extend(i*nj+j for i in range(m-1, m+1) for j in range(j0, j1))
            else:
                m = (j0+j1)//2
                nd(i0, i1, j0, m-1)
                nd(i0, i1, m+1, j1)
                order.extend(i*nj+j for i in range(i0, i1) for j in range(m-1, m+1))
        nd(0, ni, 0, nj)
        o = np.array(order)
        return np.stack([o, o+self.n], axis=1).ravel()


def newton(fl, u, nu, tol=1e-9, itmax=30, verbose=False):
    """Damped Newton. Returns (u, converged, iterations, last max update)."""
    if not hasattr(fl, "_perm"):
        fl._perm = fl.perm()
    p = fl._perm
    du_max = np.inf
    for it in range(itmax):
        res, J = fl.residual(u, nu, jac=True)
        # row equilibration
        rmax = np.asarray(abs(J).max(axis=1).todense()).ravel()
        Dr = sp.diags(1.0/rmax)
        Js = (Dr @ J).tocsc()[p][:, p]
        t0 = time.time()
        lu = splu(Js.tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.01,
                  options=dict(SymmetricMode=False))
        x = lu.solve(-(res/rmax)[p])
        du = np.empty_like(x)
        du[p] = x
        lin = np.abs(J @ du + res).max()/max(np.abs(res).max(), 1e-300)
        du_max = np.abs(du).max()
        r0 = np.linalg.norm(res/rmax)
        lam = 1.0
        while True:
            un = u+lam*du
            r1 = np.linalg.norm(fl.residual(un, nu)/rmax)
            if r1 <= (1.0-1e-4*lam)*r0 or du_max < 1e-6 or lam < 1.0/64.0:
                break
            lam *= 0.5
        if verbose:
            print("    it %d |res| %.3e |du| %.3e lam %.3f linres %.1e t %.1fs"
                  % (it, r0, du_max, lam, lin, time.time()-t0), flush=True)
        if lam < 1.0/64.0 or not np.isfinite(r1):
            return u, False, it+1, du_max
        u = un
        if du_max*lam < tol and lam == 1.0:
            return u, True, it+1, du_max
        if du_max > 1e4:
            return u, False, it+1, du_max
    return u, False, itmax, du_max


# ---------------------------------------------------------------- scalar
def corner_psi(psi):
    """4th-order interpolation of nodal psi to (i+1/2, j+1/2)."""
    ni, nj = psi.shape
    # theta direction, psi even about both axis ends
    e = np.concatenate([psi[:, 1:2], psi, psi[:, -2:-1]], axis=1)
    a = (-e[:, :-3]+9.0*e[:, 1:-2]+9.0*e[:, 2:-1]-e[:, 3:])/16.0
    b = np.empty((ni-1, nj-1))
    b[1:-1] = (-a[:-3]+9.0*a[1:-2]+9.0*a[2:-1]-a[3:])/16.0
    b[0] = (5.0*a[0]+15.0*a[1]-5.0*a[2]+a[3])/16.0
    b[-1] = (5.0*a[-1]+15.0*a[-2]-5.0*a[-3]+a[-4])/16.0
    return b


def scalar(g, psi, D, rear_zero_grad=True):
    """Node-centred finite volumes, central; c=0 on the wall, c=1 far (front half)."""
    Nr, Nt = g.Nr, g.Nt
    ni, nj = Nr+1, Nt+1
    idx = np.arange(ni*nj).reshape(ni, nj)
    xih = 0.5*(g.xi[1:]+g.xi[:-1])
    rh = np.exp(g.S(xih))
    thh = 0.5*(g.th[1:]+g.th[:-1])
    tf = np.r_[0.0, thh, np.pi]
    dcos = np.cos(tf[:-1])-np.cos(tf[1:])                       # per j
    pc = corner_psi(psi)                                        # (Nr, Nt)
    pf = np.concatenate([np.zeros((Nr, 1)), pc, np.zeros((Nr, 1))], axis=1)  # axis corners
    Fr = -(pf[:, 1:]-pf[:, :-1])                                # outward, faces i+1/2, (Nr, nj)
    Gr = D*(rh/(g.hx*g.dS(xih)))[:, None]*dcos[None, :]
    # theta faces j+1/2 of the interior cells i=1..Nr-1
    Ft = pc[1:]-pc[:-1]                                         # (Nr-1, Nt)
    Gt = D*(np.sin(thh)/g.ht)[None, :]*(rh[1:]-rh[:-1])[:, None]

    rows, cols, vals = [], [], []

    def face(lo, hi, F, G, lo_on, hi_on):
        # outflow from cell lo = F (c_lo+c_hi)/2 - G (c_hi-c_lo); cell hi receives it
        for cell, sign, on in ((lo, 1.0, lo_on), (hi, -1.0, hi_on)):
            rows.extend([cell[on], cell[on]])
            cols.extend([lo[on], hi[on]])
            vals.extend([sign*(0.5*F[on]+G[on]), sign*(0.5*F[on]-G[on])])

    interior = np.zeros((ni, nj), bool)
    interior[1:Nr, :] = True
    lo, hi = idx[:-1, :], idx[1:, :]
    face(lo, hi, Fr, Gr, interior[:-1, :], interior[1:, :])
    lo, hi = idx[1:Nr, :-1], idx[1:Nr, 1:]
    on = np.ones(lo.shape, bool)
    face(lo, hi, Ft, Gt, on, on)
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(ni*nj, ni*nj))
    b = np.zeros(ni*nj)
    brow, bcol, bval = [], [], []
    for j in range(nj):
        brow.append(idx[0, j]); bcol.append(idx[0, j]); bval.append(1.0)
        k = idx[Nr, j]
        brow.append(k); bcol.append(k); bval.append(1.0)
        if rear_zero_grad and g.th[j] >= 0.5*np.pi-1e-12:
            brow.append(k); bcol.append(idx[Nr-1, j]); bval.append(-1.0)
        else:
            b[k] = 1.0
    A = A+sp.csr_matrix((bval, (brow, bcol)), shape=A.shape)
    A = A.tocsc()
    scale = np.asarray(abs(A).max(axis=1).todense()).ravel()
    A = (sp.diags(1.0/scale) @ A).tocsc()
    lu = splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01)
    c = lu.solve(b/scale).reshape(ni, nj)

    # wall flux of each j from the half cell next to the wall (c=0 on the wall)
    q = (rh[0]*c[1]/(g.hx*g.dS(xih[0])))-Fr[0]*0.5*c[1]/(D*dcos)
    # theta convection/conduction through the half cell vanishes with c=0 at wall nodes
    flux = {}
    for r_probe in (2.0, 10.0, 0.5*g.r_out):
        i = int(np.searchsorted(rh, r_probe))
        i = min(i, Nr-2)
        tot = np.sum(Gr[i]*(c[i+1]-c[i])-Fr[i]*0.5*(c[i+1]+c[i]))/D
        flux[float(rh[i])] = tot
    Sh = float(np.sum(q*dcos))
    hb = g.hx
    s1, s2 = g.s[1], g.s[2]
    q_os = (c[1]*s2/s1-c[2]*s1/s2)/(s2-s1)                      # 3-point, c(wall)=0
    Sh_os = float(np.sum(q_os*dcos))
    return c, q, Sh, Sh_os, flux


# ---------------------------------------------------------------- post-processing
def post_flow(g, fl, u, nu):
    n = fl.n
    psi = (fl.psiu+u[:n]).reshape(fl.ni, fl.nj)
    psi[0, :] = 0.0
    psi[:, 0] = 0.0
    psi[:, -1] = 0.0
    f = u[n:].reshape(fl.ni, fl.nj)
    Om = (fl.M @ u[n:]).reshape(fl.ni, fl.nj)
    th = g.th
    st = np.sin(th)
    # wall vorticity, pressure and drag
    om_w = Om[0]*st
    a, b = g.s[1], g.s[2]
    dfds = (f[1]*b/a-f[2]*a/b-f[0]*(b/a-a/b))/(b-a)
    dp = np.zeros_like(th)
    dp[1:-1] = -nu*dfds[1:-1]/st[1:-1]
    p = np.r_[0.0, np.cumsum(0.5*(dp[1:]+dp[:-1])*np.diff(th))]
    Cdp = 4.0*np.trapz(p*np.cos(th)*st, th)
    Cdf = 4.0*np.trapz(-nu*om_w*st*st, th)
    # separation: sign changes of the wall vorticity
    w = Om[0]
    zeros = []
    for j in range(2, g.Nt-1):
        if w[j]*w[j+1] < 0.0:
            jj = np.arange(j-1, j+3)
            rt = np.roots(np.polyfit(th[jj]-th[j], w[jj], 3))
            rt = [z.real for z in rt if abs(z.imag) < 1e-12 and -1e-12 <= z.real <= g.ht*1.000001]
            zeros.append(th[j]+(rt[0] if rt else g.ht*w[j]/(w[j]-w[j+1])))
    return psi, Om, Cdp, Cdf, zeros


def wiggles(g, a, rmax, thmax):
    """Count runs of 4 alternating-sign increments (odd-even noise) above 1e-4 of the local max."""
    ii = np.flatnonzero(g.r <= rmax)
    jj = np.flatnonzero(g.th <= thmax+1e-12)
    b = a[np.ix_(ii, jj)]
    scale = np.abs(b).max()
    count = 0
    for arr in (b, b.T):
        d = np.diff(arr, axis=0)
        big = np.abs(d) > 1e-4*scale
        alt = (d[1:]*d[:-1] < 0) & big[1:] & big[:-1]
        count += int(np.sum(alt[2:] & alt[1:-1] & alt[:-2]))
    return count


# ---------------------------------------------------------------- driver
def wake_length(g, psi):
    """Downstream end of the recirculation (psi<0) measured from the centre, on the rear axis."""
    lim = psi[:, -2]
    neg = np.flatnonzero((lim < 0.0) & (g.r > 1.0))
    return float(g.r[neg.max()]) if neg.size else 1.0


def solve(name, Nr, Nt, r_out, beta, Res, verbose=True):
    g = Grid(Nr, Nt, r_out, beta)
    fl = Flow(g)
    u = np.zeros(2*fl.n)
    ladder = [1, 10, 30, 60, 100, 150, 200, 300, 400, 550, 700, 900, 1100, 1350, 1600]
    Re_now, u_prev, Re_prev = None, None, None
    targets = sorted(Res)
    todo = [r for r in ladder if r <= targets[-1]]
    for t in targets:
        if t not in todo:
            todo.append(t)
    todo.sort()
    # restart from the nearest stored coarser-ladder solution of this grid
    for t in sorted(RES, reverse=True):
        if t < targets[0] and os.path.exists(npz_path(name, t)):
            d = np.load(npz_path(name, t))
            u, Re_now = d["u"].copy(), t
            todo = [r for r in todo if r > t]
            break
    while todo:
        Re = todo[0]
        t0 = time.time()
        guess = u
        if u_prev is not None:
            guess = u+(u-u_prev)*(Re-Re_now)/(Re_now-Re_prev)
        un, ok, it, du = newton(fl, guess, 2.0/Re, verbose=verbose)
        if not ok and u_prev is not None:
            un, ok, it, du = newton(fl, u, 2.0/Re, verbose=verbose)
        print("%s Re %g: converged=%s it=%d |du|=%.2e  %.1fs" % (name, Re, ok, it, du, time.time()-t0),
              flush=True)
        if not ok:
            mid = 0.5*(Re+(Re_now or 0.0))
            if Re_now is not None and Re-Re_now < 5:
                print("continuation failed near Re %g" % Re)
                return
            todo.insert(0, mid)
            continue
        u_prev, Re_prev = (u, Re_now) if Re_now is not None else (None, None)
        u, Re_now = un, Re
        todo.pop(0)
        if Re in targets:
            save(name, g, fl, u, Re)


def save(name, g, fl, u, Re):
    nu = 2.0/Re
    res = fl.residual(u, nu)
    psi, Om, Cdp, Cdf, zeros = post_flow(g, fl, u, nu)
    c, q, Sh, Sh_os, flux = scalar(g, psi, nu/SC)
    f = u[fl.n:].reshape(fl.ni, fl.nj)
    front = [z for z in zeros]
    th_sep = front[0] if front else np.nan
    info = dict(Cd=Cdp+Cdf, Cdp=Cdp, Cdf=Cdf, Sh=Sh, Sh_os=Sh_os, th_sep=th_sep,
                zeros=np.array(zeros), res=np.abs(res).max(), cmin=c.min(), cmax=c.max(),
                flux_r=np.array(list(flux.keys())), flux=np.array(list(flux.values())),
                wake=wake_length(g, psi),
                wig_Om=wiggles(g, Om, 3.0, np.pi/2), wig_f=wiggles(g, f, 3.0, np.pi/2),
                wig_c=wiggles(g, c, 3.0, np.pi/2), wig_c_near=wiggles(g, c, 3.0, np.pi),
                wig_Om_near=wiggles(g, Om, 3.0, np.pi),
                psi_min=psi.min(), nlayer=int(np.sum((g.r-1.0 > 0) & (g.r-1.0 <= 0.025))))
    np.savez(npz_path(name, int(Re)), s=g.s, th=g.th, psi=psi, Om=Om, c=c, q=q, u=u,
             Re=Re, r_out=g.r_out, beta=g.beta, **info)
    print("  Cd %.4f (p %.4f f %.4f) sep %.2f deg  Sh %.4f (1-sided %.4f) c [%.4g, %.6g] wake end r=%.2f"
          % (Cdp+Cdf, Cdp, Cdf, np.degrees(th_sep), Sh, Sh_os, c.min(), c.max(), info["wake"]),
          flush=True)


def refine(src, name, Nr, Nt, r_out, beta, Res):
    """Newton on a new grid started from the stored solution of grid src at the same Re."""
    g = Grid(Nr, Nt, r_out, beta)
    fl = Flow(g)
    for Re in Res:
        t0 = time.time()
        d = np.load(npz_path(src, Re))
        g0 = Grid(d["psi"].shape[0]-1, d["psi"].shape[1]-1, float(d["r_out"]), float(d["beta"]))
        n0 = d["u"].size//2
        parts = []
        for k in (0, 1):
            a = d["u"][k*n0:(k+1)*n0].reshape(g0.Nr+1, g0.Nt+1)
            # same r_out: interpolate in xi; else interpolate in s and clip
            x = g.xi if (g0.r_out == r_out and g0.beta == beta) else np.interp(g.s, g0.s, g0.xi)
            spl = RectBivariateSpline(g0.xi, g0.th, a, kx=3, ky=3, s=0)
            parts.append(spl(x, g.th).ravel())
        u, ok, it, du = newton(fl, np.concatenate(parts), 2.0/Re, verbose=True)
        print("%s Re %g: converged=%s it=%d |du|=%.2e  %.1fs" % (name, Re, ok, it, du, time.time()-t0),
              flush=True)
        if ok:
            save(name, g, fl, u, Re)


# ---------------------------------------------------------------- loader
class Solution:
    def __init__(self, Re, grid="xfine"):
        self.Re = Re
        if Re == 0:
            self.Sh, self.r_out, self.th_sep = 2.0, np.inf, np.nan
            return
        d = np.load(npz_path(grid, int(Re)))
        s, th, psi, c, q, Om = d["s"], d["th"], d["psi"], d["c"], d["q"], d["Om"]
        self.Sh, self.r_out, self.th_sep = float(d["Sh"]), float(d["r_out"]), float(d["th_sep"])
        self._smax = s[-1]
        r = np.exp(s)[:, None]
        st = np.sin(th)
        # psib = psi/((r-1)^2 sin^2 th), wall value from the wall vorticity
        pb = np.empty_like(psi)
        pb[1:, 1:-1] = psi[1:, 1:-1]/((r[1:]-1.0)**2*st[None, 1:-1]**2)
        pb[0, :] = -0.5*Om[0]
        pb[:, 0] = (4.0*pb[:, 1]-pb[:, 2])/3.0
        pb[:, -1] = (4.0*pb[:, -2]-pb[:, -3])/3.0
        # cb = c/(1-1/r), wall value = q
        cb = np.empty_like(c)
        cb[1:] = c[1:]/(1.0-1.0/r[1:])
        cb[0] = q
        m = 8
        te = np.r_[-th[m:0:-1], th, 2.0*np.pi-th[-2:-m-2:-1]]

        def even(a):
            return np.concatenate([a[..., m:0:-1], a, a[..., -2:-m-2:-1]], axis=-1)
        self._pb = RectBivariateSpline(s, te, even(pb), kx=3, ky=3, s=0)
        self._cb = RectBivariateSpline(s, te, even(cb), kx=3, ky=3, s=0)
        self._q = CubicSpline(te, even(q))
        self._th = th
        x, w = np.polynomial.legendre.leggauss(8)
        self._gx, self._gw = 0.5*(x+1.0), 0.5*w
        self._cum = np.r_[0.0, np.cumsum(self._quad(th[:-1], th[1:]))]

    def _quad(self, a, b):
        t = a[..., None]+(b-a)[..., None]*self._gx
        return (b-a)*np.sum(self._gw*self._q(t)*np.sin(t), axis=-1)

    def _args(self, r, th):
        r, th = np.broadcast_arrays(np.asarray(r, float), np.asarray(th, float))
        r = np.maximum(r, 1.0)
        th = np.abs(np.remainder(th+np.pi, 2.0*np.pi)-np.pi)
        return r, th

    def psi(self, r, th):
        r, th = self._args(r, th)
        if self.Re == 0:
            return np.zeros_like(r)
        r = np.minimum(r, self.r_out)
        s = np.log(r)
        st = np.sin(np.where(th > 0.5*np.pi, np.pi-th, th))   # exactly 0 on both axis ends
        v = self._pb.ev(s.ravel(), th.ravel()).reshape(r.shape)
        return v*(r-1.0)**2*st**2

    def c(self, r, th):
        r, th = self._args(r, th)
        if self.Re == 0:
            return 1.0-1.0/r
        r = np.minimum(r, self.r_out)
        v = self._cb.ev(np.log(r).ravel(), th.ravel()).reshape(r.shape)
        return v*(1.0-1.0/r)

    def q(self, th):
        _, th = self._args(1.0, th)
        if self.Re == 0:
            return np.ones_like(th)
        return self._q(th)

    def _I(self, th):
        _, th = self._args(1.0, th)
        k = np.clip(np.searchsorted(self._th, th, side="right")-1, 0, self._th.size-2)
        return self._cum[k]+self._quad(self._th[k], th)

    def qint(self, th1, th2):
        if self.Re == 0:
            return np.cos(self._args(1.0, th1)[1])-np.cos(self._args(1.0, th2)[1])
        return self._I(th2)-self._I(th1)


_cache = {}


def load(Re, grid="xfine"):
    key = (int(Re), grid)
    if key not in _cache:
        _cache[key] = Solution(int(Re), grid)
    return _cache[key]


def report():
    out = []

    def say(a):
        out.append(a)
        print(a, flush=True)

    say("CHECKS (angles from the front; R=1; Sc=0.65)")
    say("Re 0, FV conduction (c=1 on all of r_out) against 2/(1-1/r_out)")
    for name in ("base", "fine", "xfine"):
        g = Grid(*GRIDS[name])
        c, q, Sh, Sh_os, flux = scalar(g, np.zeros((g.Nr+1, g.Nt+1)), 1.0, rear_zero_grad=False)
        ex = 2.0/(1.0-1.0/g.r_out)
        say("  %-6s %dx%d r_out %g: Sh %.6f exact %.6f err %.4f %%  c [%.3g, %.6f]"
            % (name, g.Nr, g.Nt, g.r_out, Sh, ex, 100*(Sh/ex-1), c.min(), c.max()))
    say("")
    say("Flow and scalar (grid, Re, Cd, Cd_p, Cd_f, sep deg, Sh, Sh 1-sided, c min, c max,")
    say("  wake end r on rear axis, Newton residual, cells with r-1<=0.025)")
    store = {}
    for name in ("base", "fine", "xfine", "ro40", "ro120", "ro80", "ro80f"):
        for Re in RES:
            if not os.path.exists(npz_path(name, Re)):
                continue
            d = np.load(npz_path(name, Re))
            store[name, Re] = d
            say("  %-6s %4dx%-4d r_out %3g Re %4d Cd %.4f %.4f %.4f sep %.3f Sh %.4f %.4f"
                " c %.3g %.6f wake %.2f res %.1e nl %d"
                % (name, d["s"].size-1, d["th"].size-1, d["r_out"], Re, d["Cd"], d["Cdp"], d["Cdf"],
                   np.degrees(d["th_sep"]), d["Sh"], d["Sh_os"], d["cmin"], d["cmax"],
                   d["wake"], d["res"], d["nlayer"]))
    say("  Not converged: ro80 (224x160, started from base) Re 1600; ro120 (224x160, continuation)")
    say("  stalls above Re 634. ro80f (420x320, started from fine) converges at r_out 80.")
    say("")
    say("Sh differences between grids (limit 0.5 %)")
    for Re in RES:
        a, b, c = [float(store[n, Re]["Sh"]) for n in ("base", "fine", "xfine")]
        say("  Re %4d base->fine %.3f %%  fine->xfine %.3f %%  -> %s"
            % (Re, 100*(b/a-1), 100*(c/b-1), "pass" if abs(b/a-1) < 0.005 else "FAIL"))
    d = store["xfine", 100]
    say("Cd(100) %.4f (1.09+-0.02): %s" % (d["Cd"], "pass" if abs(d["Cd"]-1.09) <= 0.02 else "FAIL"))
    sep = np.degrees(float(d["th_sep"]))
    say("sep(100) %.3f deg (126..128): %s" % (sep, "pass" if 126 <= sep <= 128 else "FAIL"))
    say("Sh(100) %.4f (6.5..7.3): %s" % (d["Sh"], "pass" if 6.5 <= d["Sh"] <= 7.3 else "FAIL"))
    say("")
    say("Wall vorticity sign changes, deg from front (xfine)")
    for Re in RES:
        say("  Re %4d: %s" % (Re, np.round(np.degrees(store["xfine", Re]["zeros"]), 2).tolist()))
    say("")
    say("Surface flux balance, xfine: wall flux (Sh) vs flux through far spheres (same normalisation)")
    for Re in RES:
        d = store["xfine", Re]
        say("  Re %4d Sh %.8f | %s" % (Re, d["Sh"], "  ".join(
            "r=%.2f %.8f (%.1e)" % (r, v, v/d["Sh"]-1) for r, v in zip(d["flux_r"], d["flux"]))))
    say("")
    say("Odd-even noise count (4 alternating increments > 1e-4 max), r<=3: th<=90 | all th")
    for name in ("base", "fine", "xfine"):
        for Re in RES:
            d = store[name, Re]
            say("  %-6s Re %4d omega/rho %d | %d   c %d | %d   rho*omega(th<=90) %d"
                % (name, Re, d["wig_Om"], d["wig_Om_near"], d["wig_c"], d["wig_c_near"], d["wig_f"]))
    say("")
    say("c > 1 location and psi minimum (xfine)")
    for Re in RES:
        d = store["xfine", Re]
        c, r, th = d["c"], np.exp(d["s"]), np.degrees(d["th"])
        i, j = np.unravel_index(np.argmax(c), c.shape)
        rb = r[np.any(c > 1.0+1e-6, axis=1)]
        say("  Re %4d cmax %.6f at r %.2f th %.1f; c>1+1e-6 only for r>=%s; psi min %.3e; c max for r<=3: %.8f"
            % (Re, c.max(), r[i], th[j], "%.2f" % rb.min() if rb.size else "none", d["psi"].min(),
               c[r <= 3.0].max()))
    say("")
    say("Spline loader (xfine)")
    s0 = load(0)
    say("  Re 0: Sh %g, q(1.0)=%g, qint(0,pi)=%g" % (s0.Sh, s0.q(1.0), s0.qint(0.0, np.pi)))
    for Re in RES:
        t0 = time.time()
        sol = load(Re)
        t_load = time.time()-t0
        d = store["xfine", Re]
        r, th = np.exp(d["s"])[:, None], d["th"][None, :]
        pn, cn = d["psi"], d["c"]
        pv, cv = sol.psi(r, th), sol.c(r, th)
        m = np.abs(pn) > 0
        rel_p = np.max(np.abs(pv[m]-pn[m])/np.abs(pn[m]))
        m = np.abs(cn) > 0
        rel_c = np.max(np.abs(cv[m]-cn[m])/np.abs(cn[m]))
        tt = np.linspace(0.0, np.pi, 1001)
        say("  Re %4d load %.2fs nodal rel err psi %.1e c %.1e | max|psi| on r=1 %.1e, axis %.1e, |c| on r=1 %.1e"
            % (Re, t_load, rel_p, rel_c, np.abs(sol.psi(1.0, tt)).max(),
               max(np.abs(sol.psi(r[:, 0], 0.0)).max(), np.abs(sol.psi(r[:, 0], np.pi)).max()),
               np.abs(sol.c(1.0, tt)).max()))
        say("          qint(0,pi) %.6f vs Sh %.6f (%.1e); q(0) %.4f q(90) %.4f q(180) %.4f q min %.4f"
            % (sol.qint(0.0, np.pi), sol.Sh, sol.qint(0.0, np.pi)/sol.Sh-1, sol.q(0.0),
               sol.q(0.5*np.pi), sol.q(np.pi), sol.q(tt).min()))
        # off-node agreement with the fine-grid spline in the region of the coarse mesh
        oth = load(Re, "fine")
        rr = 1.0+np.r_[0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0][:, None]
        tt = np.linspace(0.013, np.pi-0.013, 397)[None, :]
        front = tt[0] <= 0.5*np.pi
        a, b = sol.psi(rr, tt), oth.psi(rr, tt)
        dp = np.abs(a-b)
        dc = np.abs(sol.c(rr, tt)-oth.c(rr, tt))
        rel = dp/np.maximum(np.abs(a), 1e-30)
        say("          fine vs xfine splines, 1.001<=r<=3: max|dpsi| %.1e (th<=90 rel %.1e) max|dc| %.1e max|dq/q| %.1e"
            % (dp.max(), rel[:, front].max(), dc.max(),
               np.abs(oth.q(tt[0])/sol.q(tt[0])-1).max()))
    with open(os.path.join(HERE, "results.txt"), "w") as fh:
        fh.write("\n".join(out)+"\n")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "report":
        report()
    elif len(sys.argv) > 1 and sys.argv[1] == "solve":
        name = sys.argv[2]
        Nr, Nt = int(sys.argv[3]), int(sys.argv[4])
        r_out, beta = float(sys.argv[5]), float(sys.argv[6])
        Res = [int(a) for a in sys.argv[7:]] or RES
        solve(name, Nr, Nt, r_out, beta, Res)
    elif len(sys.argv) > 1 and sys.argv[1] == "refine":
        src, name = sys.argv[2], sys.argv[3]
        Nr, Nt = int(sys.argv[4]), int(sys.argv[5])
        r_out, beta = float(sys.argv[6]), float(sys.argv[7])
        refine(src, name, Nr, Nt, r_out, beta, [int(a) for a in sys.argv[8:]] or RES)
