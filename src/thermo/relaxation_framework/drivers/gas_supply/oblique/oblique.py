"""Option C on a mesh oblique to the interface (SPEC.md). Usage: python -I oblique.py [checks|run]"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
RF = "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/"
sys.path.insert(0, RF+"profile_shape"); sys.path.insert(0, RF+"gas_supply")
import time, csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import erf, gamma, gammainc
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from prof import G_exp, G_lev, FLOW
from supply import sw

HERE = os.path.dirname(os.path.abspath(__file__))
Pr = 0.65; DELTA = np.sqrt(2.0)*1e-3
ANG = [0, 5, 15, 30, 45, 60, 75, 85]; RR = [0.66, 1.8, 5.3]
WIN = {"S": [("S-front", -2.5, 2.5), ("S-side", 2.5, 7.5)], "P": [("P", 4.0, 9.0)]}
SR = {"S": (-6.0, 11.0), "P": (2.0, 12.0)}
CVAR = ["C-true", "C-fit", "C-fit-ell", "C-exact", "C-normal", "C-true-20", "C-true+20"]
DEFF = ["resolved", "exponential", "Leveque"]; CONV = ["weno", "band"]; BB = [0.0, 0.25]


# ---------------- similarity solutions (ODE set-up of prof.exact) ----------------
class Sim:
    def __init__(s, name):
        m, b, lo, hi = FLOW[name]; zm = 5.0 if b else 8.0
        f3 = lambda z, y: [y[1], y[2], -m*y[0]*y[2]-b*(1-y[1]**2)]
        ev = lambda z, y: abs(y[1])-2.0
        ev.terminal = True
        kw = dict(rtol=1e-12, atol=1e-14)
        sh = brentq(lambda a: solve_ivp(f3, (0, zm), [0, 0, a], events=ev, **kw).y[1, -1]-1, lo, hi, xtol=1e-14)
        q = solve_ivp(f3, (0, zm), [0, 0, sh], dense_output=True, **kw)
        s.zm = zm; s.q = q.sol; s.Fm = q.y[0, -1]; s.wall = sh
        ze = 14.0
        F1 = lambda z: s.q(z)[0] if z < zm else s.Fm+z-zm
        h = solve_ivp(lambda z, y: [m*Pr*F1(z), np.exp(-y[0]), y[1]], (0, ze), [0, 0, 0], dense_output=True, max_step=0.1, **kw)
        s.h = h.sol; s.ze = ze; s.g = 1/h.y[1, -1]

    def F(s, z):
        z = np.asarray(z, float); y = s.q(np.clip(z, 0, s.zm).ravel()); out = z > s.zm; zz = z.ravel()
        F = np.where(out.ravel(), s.Fm+zz-s.zm, y[0]); Fp = np.where(out.ravel(), 1.0, y[1])
        F = np.where(zz <= 0, 0.0, F); Fp = np.where(zz <= 0, 0.0, Fp)
        return F.reshape(z.shape), Fp.reshape(z.shape)

    def theta(s, z):
        z = np.asarray(z, float); y = s.h(np.clip(z, 0, s.ze).ravel())[1]*s.g
        return np.where(z >= s.ze, 1.0, y.reshape(z.shape))


SIM = {"S": Sim("planar"), "P": Sim("plate")}


class Flow:
    def __init__(f, name, r):
        f.name = name; f.r = r; f.sim = SIM[name]; g = f.sim.g
        if name == "S": f.lam0 = g/r; f.nu = f.lam0**2
        else: f.nu = (g/r)**2/5.0
        f.D = f.nu/Pr

    def lam(f, s):
        if f.name == "S": return f.lam0*np.ones_like(s)
        return np.sqrt(f.nu*np.maximum(s, 0.05))

    def ell(f, s): return f.lam(s)/f.sim.g

    def psi(f, s, eta):
        F, _ = f.sim.F(eta/f.lam(s))
        if f.name == "S": return np.sqrt(f.nu)*s*F
        return np.sqrt(f.nu*np.maximum(s, 0.05))*F

    def vel(f, s, eta):
        z = eta/f.lam(s); F, Fp = f.sim.F(z)
        if f.name == "S": return s*Fp, -np.sqrt(f.nu)*F
        return Fp, 0.5*np.sqrt(f.nu/np.maximum(s, 0.05))*(z*Fp-F)

    def p(f, s, eta):
        if f.name == "P": return np.zeros_like(s)
        F, Fp = f.sim.F(eta/f.lam0)
        return -0.5*s**2-f.nu*(0.5*F**2+Fp)

    def theta(f, s, eta): return f.sim.theta(eta/f.lam(s))

    def outer(f, sI):  # us, L of the exact outer flow
        if f.name == "S": return sI, np.ones_like(sI)
        return np.ones_like(sI), np.zeros_like(sI)

    def exact_seg(f, s1, s2):  # exact plane flux between s1 and s2
        a, b = np.minimum(s1, s2), np.maximum(s1, s2)
        if f.name == "S": return f.D/f.ell(a)*(b-a)
        return 2*f.D*f.sim.g/np.sqrt(f.nu)*(np.sqrt(b)-np.sqrt(np.maximum(a, 0)))


# ---------------- geometry ----------------
def clip(poly, eta):
    out = []; cut = []
    n = len(poly)
    for k in range(n):
        a, b = poly[k], poly[(k+1) % n]; ea, eb = eta[k], eta[(k+1) % n]
        if ea > 0: out.append(a)
        if (ea > 0) != (eb > 0):
            c = a+(b-a)*(ea/(ea-eb)); out.append(c); cut.append(c)
    return out, cut


class Geom:
    def __init__(G, A, c, s0, s1, H):
        a = np.radians(A); t = np.array([np.cos(a), np.sin(a)]); n = np.array([-np.sin(a), np.cos(a)]); P0 = c*n
        G.t, G.n, G.P0, G.s0, G.s1, G.H = t, n, P0, s0, s1, H
        cor = np.array([P0+s*t+e*n for s in (s0, s1) for e in (-2.0, H)])
        lo = np.floor(cor.min(0)).astype(int)-5; hi = np.ceil(cor.max(0)).astype(int)+5
        nx, ny = hi-lo; G.nx, G.ny = nx, ny; nc = nx*ny; G.nc = nc
        I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        xc = np.stack([lo[0]+I+0.5, lo[1]+J+0.5], -1).reshape(nc, 2); G.xc = xc
        ec = (xc-P0)@n; sc = xc@t; G.ec, G.sc = ec, sc
        V = np.where(ec > 0, 1.0, 0.0); xb = xc.copy(); AI = np.zeros(nc); mid = np.zeros((nc, 2)); seg = np.zeros((nc, 2))
        sq = [np.array(p, float) for p in ((-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5))]
        for k in np.where(np.abs(ec) < 0.75)[0]:
            poly = [xc[k]+p for p in sq]; et = [float((p-P0)@n) for p in poly]
            out, cut = clip(poly, et)
            if len(out) < 3: V[k] = 0.0; continue
            P = np.array(out)-xc[k]; Q = np.roll(P, -1, 0); cr = P[:, 0]*Q[:, 1]-Q[:, 0]*P[:, 1]; ar = 0.5*cr.sum()
            V[k] = ar
            if ar > 1e-14: xb[k] = xc[k]+((P+Q)*cr[:, None]).sum(0)/(6*ar)
            if len(cut) == 2:
                AI[k] = np.linalg.norm(cut[1]-cut[0]); mid[k] = 0.5*(cut[0]+cut[1]); seg[k] = sorted([cut[0]@t, cut[1]@t])
        G.V = V; G.xb = xb
        G.inter = (V > 1e-9) & (V < 1-1e-9); G.pure = V >= 1-1e-9; G.gas = G.inter | G.pure
        G.xb[G.pure] = xc[G.pure]
        G.AI = np.where(G.inter, AI, 0.0); G.mid = mid; G.seg = seg
        G.dg = (xb-P0)@n
        G.xI = xc-ec[:, None]*n; G.sI = G.xI@t
        G.reg = G.gas & (sc >= s0) & (sc <= s1) & (ec < H)
        G.cid = np.arange(nc).reshape(nx, ny)
        # faces: x faces (nx+1,ny) then y faces (nx,ny+1); vel positive in +x or +y
        nfx = (nx+1)*ny; nfy = nx*(ny+1); nf = nfx+nfy; G.nfx, G.nf = nfx, nf
        G.fx = np.arange(nfx).reshape(nx+1, ny); G.fy = nfx+np.arange(nfy).reshape(nx, ny+1)
        L = -np.ones(nf, int); R = -np.ones(nf, int); d = np.zeros(nf, int); d[nfx:] = 1
        L[G.fx[1:, :]] = G.cid; R[G.fx[:-1, :]] = G.cid; L[G.fy[:, 1:]] = G.cid; R[G.fy[:, :-1]] = G.cid
        G.L, G.R, G.d = L, R, d
        fa = np.zeros((nf, 2))
        Ix, Jx = np.meshgrid(np.arange(nx+1), np.arange(ny), indexing="ij"); fa[:nfx] = np.stack([lo[0]+Ix, lo[1]+Jx], -1).reshape(nfx, 2)
        Iy, Jy = np.meshgrid(np.arange(nx), np.arange(ny+1), indexing="ij"); fa[nfx:] = np.stack([lo[0]+Iy, lo[1]+Jy], -1).reshape(nfy, 2)
        fb = fa.copy(); fb[:nfx, 1] += 1; fb[nfx:, 0] += 1
        G.fc = 0.5*(fa+fb)
        ea = (fa-P0)@n; eb = (fb-P0)@n
        with np.errstate(divide="ignore", invalid="ignore"): lam = np.where(ea != eb, ea/(ea-eb), 0.0)
        pc = fa+lam[:, None]*(fb-fa)
        A_ = np.where((ea < 0)[:, None], pc, fa); B_ = np.where((eb < 0)[:, None], pc, fb)
        w = np.linalg.norm(B_-A_, axis=1); w[(ea <= 0) & (eb <= 0)] = 0.0
        # faces next to a liquid cell carry no gas
        liq = ~G.gas
        w[(L >= 0) & liq[np.maximum(L, 0)]] = 0.0; w[(R >= 0) & liq[np.maximum(R, 0)]] = 0.0
        G.w = w; G.A_, G.B_ = A_, B_
        inter_ = G.inter
        G.fint = ((L >= 0) & inter_[np.maximum(L, 0)]) | ((R >= 0) & inter_[np.maximum(R, 0)])

    def fluxes(G, fl):
        """Exact face volume fluxes from psi at the ends of the wetted part."""
        out = []
        for P in (G.A_, G.B_):
            s = P@G.t; eta = (P-G.P0)@G.n; eta = np.where(np.abs(eta) < 1e-11, 0.0, eta)
            out.append(fl.psi(s, np.maximum(eta, 0.0)))
        dp = out[1]-out[0]
        phi = np.where(G.d == 0, dp, -dp); phi[G.w <= 0] = 0.0
        return phi


# ---------------- Navier-Stokes on the pure cells ----------------
class NS:
    def __init__(N, G, fl):
        nx, ny = G.nx, G.ny
        L, R = G.L, G.R
        ok = (L >= 0) & (R >= 0)
        Lc, Rc = np.maximum(L, 0), np.maximum(R, 0)
        pp = ok & G.pure[Lc] & G.pure[Rc]
        inreg = G.reg & G.pure
        both = pp & inreg[Lc] & inreg[Rc]

        def down(c):
            s = G.sc[c]; e = G.ec[c]
            out = s > G.s1
            if fl.name == "S": out |= s < G.s0
            return out & (e < G.H)
        endL = pp & inreg[Rc] & ~inreg[Lc] & down(Lc)
        endR = pp & inreg[Lc] & ~inreg[Rc] & down(Rc)
        unk = np.where(both | endL | endR)[0]; N.unk = unk; nu_ = len(unk)
        cells = np.where(inreg)[0]; N.cells = cells; npc = len(cells)
        N.nu_, N.np_ = nu_, npc; n = nu_+npc; N.n = n
        uid = -np.ones(G.nf, int); uid[unk] = np.arange(nu_); N.uid = uid
        pid = -np.ones(G.nc, int); pid[cells] = nu_+np.arange(npc)
        # 2D index of each unknown face
        isx = G.d[unk] == 0; k = np.where(isx, unk, unk-G.nfx)
        I = np.where(isx, k//ny, k//(ny+1)); J = np.where(isx, k % ny, k % (ny+1))
        fx, fy = G.fx, G.fy
        cl = lambda a, m: np.clip(a, 0, m)
        X = lambda i, j: fx[cl(i, nx), cl(j, ny-1)]
        Y = lambda i, j: fy[cl(i, nx-1), cl(j, ny)]
        self_ = lambda di, dj: np.where(isx, X(I+di, J+dj), Y(I+di, J+dj))
        nb = []; opp = []; far = []; ta = []; tb = []; sg = []
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nb.append(self_(di, dj)); opp.append(self_(-di, -dj)); far.append(self_(2*di, 2*dj)); sg.append(np.full(nu_, di+dj, float))
            # transporting velocity: average of two face velocities
            if di == 1: a, b = np.where(isx, X(I, J), X(I+1, J-1)), np.where(isx, X(I+1, J), X(I+1, J))
            elif di == -1: a, b = np.where(isx, X(I-1, J), X(I, J-1)), np.where(isx, X(I, J), X(I, J))
            elif dj == 1: a, b = np.where(isx, Y(I-1, J+1), Y(I, J)), np.where(isx, Y(I, J+1), Y(I, J+1))
            else: a, b = np.where(isx, Y(I-1, J), Y(I, J-1)), np.where(isx, Y(I, J), Y(I, J))
            ta.append(a); tb.append(b)
        N.nb, N.opp, N.far = np.array(nb), np.array(opp), np.array(far)
        N.ta, N.tb, N.sg = np.array(ta), np.array(tb), np.array(sg)
        # linear constant part: diffusion, pressure, continuity
        nu = fl.nu
        row = []; col = []; val = []   # columns in global face numbering (col<nf) or pressure (nf+cell)
        r0 = np.arange(nu_)
        for q in range(4):
            row += [r0, r0]; col += [N.nb[q], unk]; val += [np.full(nu_, -nu), np.full(nu_, nu)]
        row += [r0, r0]; col += [G.nf+R[unk], G.nf+L[unk]]; val += [np.ones(nu_), -np.ones(nu_)]
        iw = np.where(isx, X(I, J), Y(I, J))
        assert np.all(iw == unk)
        ci = G.cid.ravel()[cells]; ii = ci//ny; jj = ci % ny; rc = nu_+np.arange(npc)
        row += [rc]*4; col += [fx[ii+1, jj], fx[ii, jj], fy[ii, jj+1], fy[ii, jj]]
        val += [np.ones(npc), -np.ones(npc), np.ones(npc), -np.ones(npc)]
        N.crow, N.ccol, N.cval = np.concatenate(row), np.concatenate(col), np.concatenate(val)
        colmap = -np.ones(G.nf+G.nc, int); colmap[unk] = np.arange(nu_); colmap[G.nf+cells] = nu_+np.arange(npc)
        N.colmap = colmap
        pex = fl.p(G.sc, G.ec)
        N.pex = pex

    def solve(N, G, vfix, vinit, order=3):
        """Picard with relaxation settings tried in turn, each from vinit."""
        tot = 0
        for sch in ((0.7, 0.5, 1.0, 600), (0.7, 0.05, 0.1, 1500), (1.0, 0.05, 0.3, 2000), (0.7, 0.01, 0.03, 4000), (0.3, 0.02, 0.05, 5000),
                    (1.0, 0.02, 0.05, 8000), (1.0, 0.1, 0.2, 8000), (0.2, 0.2, 0.5, 8000), (1.0, 0.01, 1.0, 8000), (0.7, 0.002, 0.005, 20000), (0.9, 0.03, 0.2, 8000)):
            vel, ok, it = N.picard(G, vfix, vinit, order, sch); tot += it
            if ok or order == 1: break
        return vel, ok, tot

    def picard(N, G, vfix, vinit, order, sch, tol=1e-8):
        """vfix: velocity on all faces (fixed values); unknown faces start from vinit. sch: (velocity relaxation, WENO weight relaxation, iterations)."""
        nu_, n = N.nu_, N.n; unk = N.unk
        if nu_ == 0: return vfix.copy(), True, 0
        vel = vfix.copy(); vel[unk] = vinit[unk]
        known = np.concatenate([vfix.copy(), N.pex]); known[unk] = 0.0; known[G.nf+N.cells] = 0.0
        cm = N.colmap
        c_un = cm[N.ccol] >= 0
        base_rhs = -np.bincount(N.crow[~c_un], N.cval[~c_un]*known[N.ccol[~c_un]], minlength=n)
        rr, cc, vv = N.crow[c_un], cm[N.ccol[c_un]], N.cval[c_un]
        r0 = np.tile(np.arange(nu_), 4); self4 = np.tile(unk, 4); row = np.tile(r0, 3)
        nb, opp, far = N.nb.ravel(), N.opp.ravel(), N.far.ravel(); ta, tb, sg = N.ta.ravel(), N.tb.ravel(), N.sg.ravel()
        it = 0; vw = None; lu = None; age = 0; prev = np.inf
        x = np.concatenate([vel[unk], N.pex[N.cells]])
        om, start, bmax, itm = sch; beta = start*np.ones(4*nu_); old = np.zeros(4*nu_)
        for _ in (1,):
            for _ in range(itm):
                it += 1
                F = sg*0.5*(vel[ta]+vel[tb])
                pos = F > 0
                U = np.where(pos, self4, nb); D = np.where(pos, nb, self4); UU = np.where(pos, opp, far)
                v = sw((np.abs(vel[UU]-vel[U])+1e-15)/(np.abs(vel[U]-vel[D])+1e-15)) if order == 3 else np.zeros_like(F)
                # each weight under-relaxed, its factor halving when its mismatch changes sign
                if vw is None: vw = v
                else:
                    f = v-vw
                    beta = np.maximum(np.where(f*old < 0, 0.5*beta, np.where(f*old > 0, np.minimum(1.15*beta, bmax), beta)), 1e-4)
                    vw = vw+beta*f; old = f
                if order == 3:
                    cU, cD, cUU = 0.5*(1+2*vw), 0.5*(1-vw), -0.5*vw
                else:
                    cU, cD, cUU = np.ones_like(F), np.zeros_like(F), np.zeros_like(F)
                col = np.concatenate([U, D, UU]); val = np.concatenate([F*cU, F*cD, F*cUU])
                m = cm[col] >= 0
                rhs = base_rhs-np.bincount(row[~m], val[~m]*known[col[~m]], minlength=n)
                ar = np.concatenate([rr, row[m]]); ac = np.concatenate([cc, cm[col[m]]]); av = np.concatenate([vv, val[m]])
                # linear solve by residual correction with an LU factorization kept for a few iterations
                fresh = lu is None or age >= 8
                if fresh: lu = splu(coo_matrix((av, (ar, ac)), shape=(n, n)).tocsc()); age = 0
                age += 1
                x[:nu_] = vel[unk]
                dx = lu.solve(rhs-np.bincount(ar, av*x[ac], minlength=n)); x += dx
                du = dx[:nu_]; err = np.abs(du).max()
                if order == 3: err = max(err, np.abs(F*(v-vw)*(vel[U]-0.5*vel[D]-0.5*vel[UU])).max())
                if not np.isfinite(err) or err > 1e6:
                    N.lasterr = err; return vfix.copy(), False, it
                if err < tol and fresh:
                    vel[unk] = x[:nu_]; N.lasterr = err; return vel, True, it
                if err < tol or err > 1.5*prev: age = 8
                prev = err
                vel[unk] += om*du
        N.lasterr = err
        return vel, False, it


def face_vel(G, phi, b):
    """flux/w on every face, b times it on faces of interfacial cells."""
    v = np.where(G.w > 0, phi/np.where(G.w > 0, G.w, 1.0), 0.0)
    return np.where(G.fint, b*v, v)


# ---------------- steady energy balance ----------------
class Energy:
    def __init__(E, G, fl):
        L, R = G.L, G.R
        ok = (L >= 0) & (R >= 0); Lc, Rc = np.maximum(L, 0), np.maximum(R, 0)
        f = np.where(ok & (G.w > 0) & (G.reg[Lc] | G.reg[Rc]))[0]
        E.f = f; a = L[f]; b = R[f]; E.a, E.b = a, b
        assert np.all(G.gas[a]) and np.all(G.gas[b])
        stride = np.where(G.d[f] == 0, G.ny, 1)
        E.am, E.bp = a-stride, b+stride   # far upwind cells
        dx_ = np.abs(G.xb[b, G.d[f]]-G.xb[a, G.d[f]]); E.dist = np.maximum(dx_, 1e-12)
        E.Gc = G.w[f]*fl.D/E.dist
        cells = np.where(G.reg)[0]; E.cells = cells; n = len(cells); E.n = n
        ref = np.unique(np.concatenate([a, b, E.am[G.gas[E.am]], E.bp[G.gas[E.bp]]]))
        kn = np.setdiff1d(ref, cells); E.kn = kn
        E.ntot = n+len(kn)
        idx = -np.ones(G.nc, int); idx[cells] = np.arange(n); idx[kn] = n+np.arange(len(kn)); E.idx = idx
        # exact values: at the gas barycentre
        E.thex = fl.theta(G.xb@G.t, (G.xb-G.P0)@G.n)
        E.icell = np.where(G.inter & G.reg)[0]
        E.fint = G.inter[a] | G.inter[b]

    def solve(E, G, fl, phi, Sf, deff, band):
        """phi, Sf: full face arrays; deff: cell array. Returns theta on all cells, converged flag, operator data."""
        a, b, n, ntot = E.a, E.b, E.n, E.ntot; idx = E.idx
        ph = phi[E.f]; S = Sf[E.f]; K = E.Gc+S
        pos = ph > 0
        U = np.where(pos, a, b); D = np.where(pos, b, a); UU = np.where(pos, E.am, E.bp)
        donor = ~G.gas[UU]
        if band: donor = donor | E.fint
        UU = np.where(donor, U, UU)
        iU, iD, iUU, ia, ib = idx[U], idx[D], idx[UU], idx[a], idx[b]
        ma, mb = ia < n, ib < n
        ci = E.icell; diag = np.zeros(n); diag[idx[ci]] = fl.D*G.AI[ci]/deff[ci]
        # constant part: conduction, exchange, plane
        rows = np.concatenate([ia[ma], ia[ma], ib[mb], ib[mb]]); cols = np.concatenate([ia[ma], ib[ma], ib[mb], ia[mb]])
        vals = np.concatenate([K[ma], -K[ma], K[mb], -K[mb]])
        rows = np.concatenate([rows, np.arange(n)]); cols = np.concatenate([cols, np.arange(n)]); vals = np.concatenate([vals, diag])
        crow = np.concatenate([ia[ma]]*3+[ib[mb]]*3)
        ccol = np.concatenate([iU[ma], iD[ma], iUU[ma], iU[mb], iD[mb], iUU[mb]])
        allcell = np.concatenate([E.cells, E.kn])
        q = E.thex[allcell].copy(); known = q[n:].copy()
        dense = n <= 500
        flat0 = rows*ntot+cols; cflat = crow*ntot+ccol
        if dense: A0 = np.bincount(flat0, vals, minlength=n*ntot)
        weno = lambda q: sw((np.abs(q[iUU]-q[iU])+1e-15)/(np.abs(q[iU]-q[iD])+1e-15))
        full = q.copy(); vw = weno(q)
        conv = False; it = 0; err = 0.0

        def assemble(vw):
            cU = np.where(donor, 1.0, 0.5*(1+2*vw)); cD = np.where(donor, 0.0, 0.5*(1-vw)); cUU = np.where(donor, 0.0, -0.5*vw)
            pU, pD, pF = ph*cU, ph*cD, ph*cUU
            return np.concatenate([pU[ma], pD[ma], pF[ma], -pU[mb], -pD[mb], -pF[mb]])

        def linear(cval):
            if dense:
                M = (A0+np.bincount(cflat, cval, minlength=n*ntot)).reshape(n, ntot)
                return M, np.linalg.solve(M[:, :n], -M[:, n:]@known)
            M = coo_matrix((np.concatenate([vals, cval]), (np.concatenate([rows, crow]), np.concatenate([cols, ccol]))), shape=(n, ntot)).tocsr()
            return M, splu(M[:, :n].tocsc()).solve(-(M[:, n:]@known))

        def jump_of(x): return np.where(donor, 0.0, x[iU]-0.5*x[iD]-0.5*x[iUU])

        # Picard with the weight of each face under-relaxed: its factor halves when its mismatch changes sign
        full = q.copy(); conv = False
        for start, bmax, itm in ((0.5, 1.0, 600), (0.2, 0.3, 1000), (0.05, 0.1, 1500), (0.02, 0.03, 3000), (0.3, 0.6, 3000), (0.01, 1.0, 3000)):
            vw = weno(q); beta = np.full_like(vw, start); old = np.zeros_like(vw)
            for _ in range(itm):
                it += 1
                _, p = linear(assemble(vw))
                full[:n] = p
                f = weno(full)-vw
                err = np.abs(f*jump_of(full)).max()
                if err < 1e-8:
                    conv = True; break
                beta = np.where(f*old < 0, 0.5*beta, np.where(f*old > 0, np.minimum(1.15*beta, bmax), beta)); beta = np.maximum(beta, 1e-4)
                used = vw; vw = vw+beta*f; old = f
            if conv: break
            vw = used
        cU = np.where(donor, 1.0, 0.5*(1+2*vw)); cD = np.where(donor, 0.0, 0.5*(1-vw)); cUU = np.where(donor, 0.0, -0.5*vw)
        full[:n] = p
        E.it = it
        th = E.thex.copy(); th[E.cells] = p
        # face fluxes of the final operator, positive from a to b
        thf = cU*full[iU]+cD*full[iD]+cUU*full[iUU]
        flux = ph*thf+K*(full[ia]-full[ib])
        return th, conv, (flux, ma, mb, diag*p, err)

    def plane(E, G, fl, th, deff, lo, hi):
        ci = E.icell; sm = G.mid[ci]@G.t; m = (sm >= lo) & (sm <= hi); c = ci[m]
        num = np.sum(fl.D*th[c]/deff[c]*G.AI[c])
        den = np.sum(fl.exact_seg(G.seg[c, 0], G.seg[c, 1]))
        return num/den-1


# ---------------- supply ----------------
def supply_faces(G):
    L, R = G.L, G.R; ok = (L >= 0) & (R >= 0) & (G.w > 0); Lc, Rc = np.maximum(L, 0), np.maximum(R, 0)
    a = ok & G.inter[Lc] & G.pure[Rc] & (G.reg[Lc] | G.reg[Rc])
    b = ok & G.inter[Rc] & G.pure[Lc] & (G.reg[Lc] | G.reg[Rc])
    f = np.concatenate([np.where(a)[0], np.where(b)[0]])
    c = np.concatenate([L[a], R[b]]); sig = np.concatenate([np.ones(a.sum()), -np.ones(b.sum())])
    return f, c, sig


def lr_fit(G, vel, cells):
    """us, L, ok per cell (arrays on all cells) and ui: least squares of lr_fit, dim 2, kappa 0, dx 1."""
    L, R = G.L, G.R; ok_ = (L >= 0) & (R >= 0)
    fs = np.where(ok_ & G.pure[np.maximum(L, 0)] & G.pure[np.maximum(R, 0)])[0]
    xf = G.fc[fs]; ef = G.d[fs]; uf = vel[fs]; eta = (xf-G.P0)@G.n; st = xf@G.t
    band = (eta > 0) & (eta <= 2.5); xf, ef, uf, eta, st = xf[band], ef[band], uf[band], eta[band], st[band]
    gx, gw = np.polynomial.legendre.leggauss(6)
    integ = 0.5*eta*np.sum(gw*erf(0.5*eta[:, None]*(1+gx)/2.0), axis=1)
    unu = -integ; g = erf(eta/2.0); te = G.t[ef]; ne = G.n[ef]
    mix = vel*G.w
    us = np.zeros(G.nc); La = np.zeros(G.nc); good = np.zeros(G.nc, bool); ui = np.zeros((G.nc, 2))
    for c in cells:
        i, j = c//G.ny, c % G.ny
        ui[c, 0] = 0.5*(mix[G.fx[i, j]]+mix[G.fx[i+1, j]]); ui[c, 1] = 0.5*(mix[G.fy[i, j]]+mix[G.fy[i, j+1]])
        s1 = st-G.sI[c]; m = np.abs(s1) <= 2.5
        if m.sum() < 4: continue
        C = np.stack([te[m]*g[m], s1[m]*te[m]*g[m]+unu[m]*ne[m]], 1); rhs = C.T@(uf[m]-ui[c, ef[m]]); M = C.T@C
        dmax = max(M[0, 0], M[1, 1])
        if M[0, 0] <= 1e-12*dmax: continue
        l10 = M[1, 0]/np.sqrt(M[0, 0])
        if M[1, 1]-l10**2 <= 1e-12*dmax: continue
        sol = np.linalg.solve(M, rhs)
        us[c], La[c], good[c] = sol[0], sol[1], True
    return us, La, good, ui


def model(G, fl, f, c, sig, us, L):
    """e.u_mod and its normal part at the face centres, for cell-wise us, L (arrays over the faces)."""
    xf = G.fc[f]; eta = (xf-G.P0)@G.n; sp = (xf-G.xI[c])@G.t
    Lp = np.maximum(L, 0.0); inv = 1.2326*np.sqrt(Lp/fl.nu)
    if fl.name == "P": inv = np.maximum(inv, 0.332*np.sqrt(np.abs(us)/(fl.nu*np.maximum(G.sI[c], 0.05))))
    x = np.maximum(eta, 0)*inv; C = gamma(4/3)**3
    psi = gammainc(1/3, C*x**3)
    xs = np.where(x > 0, x, 1.0); integ = np.where(x > 0, np.maximum(eta, 0)*G_lev(xs), 0.0)
    ut = (us+L*sp)*psi; un = -L*integ
    e_t = sig*G.t[G.d[f]]; e_n = sig*G.n[G.d[f]]
    return e_t*ut+e_n*un, e_n*un


def supply(G, fl, name, vel, phiex, phi, fit, sf):
    """Full face array of S_f for the variant."""
    f, c, sig = sf; S = np.zeros(G.nf)
    if name == "C-exact":
        S[f] = np.maximum(0.0, -sig*phiex[f]+sig*phi[f]); return S
    if name.startswith("C-fit"):
        us, La, good, ui = fit
        um, _ = model(G, fl, f, c, sig, us[c], La[c])
        uf = sig*(vel[f]-ui[c, G.d[f]])
        S[f] = np.where(good[c], G.w[f]*np.maximum(0.0, uf-um), 0.0); return S
    us, La = fl.outer(G.sI[c])
    fac = {"C-true-20": 0.8, "C-true+20": 1.2}.get(name, 1.0)
    um, umn = model(G, fl, f, c, sig, us*fac, La*fac)
    if name == "C-normal": S[f] = G.w[f]*np.maximum(0.0, -umn)
    else: S[f] = G.w[f]*np.maximum(0.0, sig*vel[f]-um)
    return S


def deffs(G, fl, fit=None):
    """Cell arrays of d_eff for resolved, exponential, Leveque with exact ell, or with the fitted ell."""
    dg = np.where(G.inter, np.maximum(G.dg, 1e-12), 1.0)
    if fit is None:
        inv = 1/fl.ell(G.sI); good = np.ones(G.nc, bool)
    else:
        us, La, good, _ = fit
        inv = 0.5707*Pr**0.3945*np.sqrt(np.maximum(La, 0)/fl.nu)
        if fl.name == "P": inv = np.maximum(inv, 0.332*Pr**(1/3)*np.sqrt(np.abs(us)/(fl.nu*np.maximum(G.sI, 0.05))))
    m = good & (inv > 0); ell = 1/np.where(m, inv, 1.0); x = 2*dg/ell
    return {"resolved": dg, "exponential": np.where(m, ell*G_exp(x), dg), "Leveque": np.where(m, ell*G_lev(x), dg)}


def layers(G, vel, vex, lo, hi):
    """Tangential cell speed over exact in the interfacial cells and the pure layers 1, 2 of the window."""
    pure = G.pure.reshape(G.nx, G.ny); inter = G.inter.reshape(G.nx, G.ny)
    def near(m):
        o = np.zeros_like(m)
        o[1:] |= m[:-1]; o[:-1] |= m[1:]; o[:, 1:] |= m[:, :-1]; o[:, :-1] |= m[:, 1:]
        return o
    l1 = pure & near(inter); l2 = pure & ~l1 & near(l1)
    def ut(v):
        vx = v[:G.nfx].reshape(G.nx+1, G.ny); vy = v[G.nfx:].reshape(G.nx, G.ny+1)
        return (0.5*(vx[1:]+vx[:-1])*G.t[0]+0.5*(vy[:, 1:]+vy[:, :-1])*G.t[1]).ravel()
    a, b = ut(vel), ut(vex)
    out = []
    win = G.reg & (G.sc >= lo) & (G.sc <= hi)
    for m in (inter.ravel(), l1.ravel(), l2.ravel()):
        m = m & win
        out.append((np.sum(np.sign(b[m])*a[m]), np.sum(np.abs(b[m]))))
    return out


def offsets(A):
    K = 8 if A == 0 else 4; a = np.radians(A)
    return [k/K*(abs(np.sin(a))+abs(np.cos(a)))+DELTA for k in range(K)]


def setup(flow, r, A, c, H=None):
    fl = Flow(flow, r)
    s0, s1 = SR[flow]
    if H is None: H = max(8.0, 8*float(fl.lam(np.array(12.0 if flow == "P" else 0.0))))
    return fl, Geom(A, c, s0, s1, H)


def case(args):
    flow, r, A, k = args; c = offsets(A)[k]
    fl, G = setup(flow, r, A, c)
    E = Energy(G, fl); ns = NS(G, fl); sf = supply_faces(G)
    phiex = G.fluxes(fl); vex = face_vel(G, phiex, 1.0)
    rows = []; lay = []; info = {"ns": [], "en": 0, "enbad": [], "fitfail": 0, "cons": 0.0, "nfitcell": 0}
    de = deffs(G, fl)
    Z = np.zeros(G.nf)

    def run(label, vl, variant, phi, S, dd, flag):
        for cv in CONV:
            for dn in DEFF:
                th, conv, (flux, ma, mb, pl, err) = E.solve(G, fl, phi, S, dd[dn], cv == "band")
                info["en"] += 1
                info["enit"] = info.get("enit", 0)+E.it
                if not conv: info["enbad"].append((flow, r, A, k, vl, variant, cv, dn, float(err)))
                bnd = -np.sum(flux[ma & ~mb])+np.sum(flux[mb & ~ma])
                info["cons"] = max(info["cons"], abs(np.sum(pl)-bnd)/max(abs(np.sum(pl)), 1e-300))
                for (wn, lo, hi) in WIN[flow]:
                    rows.append((flow, wn, r, A, k, vl, cv, dn, variant, E.plane(G, fl, th, dd[dn], lo, hi), flag+("" if conv else "E")))

    run("exact", "exact", "none", vex*G.w, Z, de, "")
    for b in BB:
        vl = "slow%g" % b
        vfix = face_vel(G, phiex, b)
        vel, ok, it = ns.solve(G, vfix, vex, order=3)
        flag = ""; vw3 = None
        if not ok:
            vw3 = vel
            vel, ok1, it1 = ns.solve(G, vfix, vex, order=1); flag = "U1" if ok1 else "U1X"
        info["ns"].append((flow, r, A, k, b, it, flag))
        phi = vel*G.w
        if vw3 is not None:  # sensitivity: last WENO iterate instead of the 1st-order field
            res = []
            for v_ in (vel, vw3):
                fit_ = lr_fit(G, v_, np.unique(sf[1])); out_ = {}
                for cv in ["none"]+CVAR:
                    S_ = Z if cv == "none" else supply(G, fl, cv, v_, phiex, v_*G.w, fit_, sf)
                    dd_ = deffs(G, fl, fit_) if cv == "C-fit-ell" else ({n: np.where(fit_[2], de[n], de["resolved"]) for n in DEFF} if cv == "C-fit" else de)
                    for dn in ("exponential", "Leveque"):
                        th_ = E.solve(G, fl, v_*G.w, S_, dd_[dn], False)[0]
                        for (wn, lo, hi) in WIN[flow]: out_[(flow, wn, r, A, k, b, cv, dn)] = E.plane(G, fl, th_, dd_[dn], lo, hi)
                res.append(out_)
            info.setdefault("sens", []).extend((key, res[0][key], res[1][key], float(np.abs(vw3-vel)[ns.unk].max())) for key in res[0])
        for (wn, lo, hi) in WIN[flow]: lay.append((flow, wn, r, A, k, b, flag, layers(G, vel, vex, lo, hi)))
        fit = lr_fit(G, vel, np.unique(sf[1]) if len(sf[1]) else [])
        cells = np.unique(sf[1])
        info["fitfail"] += int((~fit[2][cells]).sum()); info["nfitcell"] += len(cells)
        run(vl, vl, "none", phi, Z, de, flag)
        dfit_ = deffs(G, fl, fit)
        # failed fit: resolved
        dfit_ex = {n: np.where(fit[2], de[n], de["resolved"]) for n in DEFF}
        for cv in CVAR:
            S = supply(G, fl, cv, vel, phiex, phi, fit, sf)
            dd = dfit_ex if cv == "C-fit" else (dfit_ if cv == "C-fit-ell" else de)
            run(vl, vl, cv, phi, S, dd, flag)
    return rows, lay, info


# ---------------- checks of section 6 ----------------
def checks():
    out = []
    def pr(*a):
        s = " ".join(str(x) for x in a); out.append(s); print(s, flush=True)
    pr("similarity: planar F''(0)=%.6f g=%.6f | plate F''(0)=%.6f g=%.6f" % (SIM["S"].wall, SIM["S"].g, SIM["P"].wall, SIM["P"].g))
    # 1: psi fluxes against quadrature, and divergence
    rng = np.random.default_rng(1); pool = []
    divmax = 0.0; divreg = {}
    for flow in ("S", "P"):
        for r in RR:
            for A in ANG:
                for c in offsets(A)[:4]:
                    fl, G = setup(flow, r, A, c); phi = G.fluxes(fl)
                    div = np.zeros(G.nc)
                    ok = G.L >= 0; np.add.at(div, G.L[ok], phi[ok]); ok = G.R >= 0; np.add.at(div, G.R[ok], -phi[ok])
                    divmax = max(divmax, np.abs(div[G.reg]).max())
                    cut = np.where((G.w > 1e-3) & (G.w < 1-1e-3) & (G.L >= 0) & (G.R >= 0))[0]
                    cut = cut[G.reg[G.L[cut]] | G.reg[G.R[cut]]]
                    for f in rng.choice(cut, min(2, len(cut)), replace=False): pool.append((fl, G, f, phi[f]))
    gx, gw = np.polynomial.legendre.leggauss(8); errs = []; rel = []
    for k in rng.choice(len(pool), 20, replace=False):
        fl, G, f, ph = pool[k]
        A_, B_ = G.A_[f], G.B_[f]; npan = 400
        tt = ((np.arange(npan)[:, None]+0.5*(gx[None, :]+1))/npan).ravel(); ww = np.tile(gw/(2*npan), npan)
        P = A_+tt[:, None]*(B_-A_); s = P@G.t; eta = np.maximum((P-G.P0)@G.n, 0)
        us, un = fl.vel(s, eta); u = us[:, None]*G.t+un[:, None]*G.n
        q = np.sum(ww*u[:, G.d[f]])*np.linalg.norm(B_-A_)
        errs.append(abs(q-ph)); rel.append(abs(q-ph)/abs(q))
    pr("check 1: 20 random cut faces (from %d), max |psi flux - quadrature| = %.2e, max relative = %.2e" % (len(pool), max(errs), max(rel)))
    pr("check 1: largest |div| of the exact fluxes over region cells, all geometries = %.2e" % divmax)
    # 2: exact velocity, resolved, small r
    pr("check 2: S, exact velocity, resolved, weno; flux error [%] (mean over offsets), H=8 lam")
    for r in (0.2, 0.1, 0.05):
        for A in (0, 30):
            res = {w[0]: [] for w in WIN["S"]}
            for c in offsets(A):
                fl, G = setup("S", r, A, c); E = Energy(G, fl); de = deffs(G, fl)
                phi = face_vel(G, G.fluxes(fl), 1.0)*G.w
                th, conv, _ = E.solve(G, fl, phi, np.zeros(G.nf), de["resolved"], False)
                if not conv: pr("   energy not converged", r, A, c)
                for (wn, lo, hi) in WIN["S"]: res[wn].append(E.plane(G, fl, th, de["resolved"], lo, hi))
            pr("   r=%-5g A=%-3d H=%.0f " % (r, A, G.H)+"  ".join("%s %+.3f (offsets %+.3f..%+.3f)" % (w, 100*np.mean(v), 100*min(v), 100*max(v)) for w, v in res.items()))
    # 3: A=0, b=0 spread of the flux along s
    pr("check 3: S, A=0, b=0, weno: flux/exact per interfacial cell, window s in [-2.5,7.5]: mean, max-min, std")
    for r in RR:
        for c in (offsets(0)[1], offsets(0)[4]):
            fl, G = setup("S", r, 0, c); E = Energy(G, fl); de = deffs(G, fl); ns = NS(G, fl)
            phiex = G.fluxes(fl); vex = face_vel(G, phiex, 1.0)
            vel, ok, it = ns.solve(G, face_vel(G, phiex, 0.0), vex)
            line = "   r=%-4g offset=%.3f NS %s in %d its;" % (r, c, "conv" if ok else "NOT conv", it)
            for dn in ("Leveque", "exponential"):
                th, conv, _ = E.solve(G, fl, vel*G.w, np.zeros(G.nf), de[dn], False)
                ci = E.icell; sm = G.mid[ci]@G.t; ci = ci[(sm >= -2.5) & (sm <= 7.5)]
                q = th[ci]/de[dn][ci]*fl.ell(G.sI[ci])
                line += " %s %.4f %.2e %.2e |" % (dn, q.mean(), q.max()-q.min(), q.std())
            pr(line)
    # 4: conservation
    pr("check 4: |plane flux - net inflow through the region boundary|/plane flux")
    worst = 0.0
    for flow, r, A in (("S", 0.66, 30), ("S", 5.3, 75), ("P", 1.8, 45), ("P", 5.3, 5)):
        rows, lay, info = case((flow, r, A, 1))
        pr("   %s r=%g A=%d: max over %d solves = %.2e; NS its %s; energy non-converged %d" % (flow, r, A, info["en"], info["cons"], [(x[4], x[5], x[6]) for x in info["ns"]], len(info["enbad"])))
    # sanity of the NS solve: b=1 should return the exact field
    pr("extra: NS with b=1, tangential speed over exact (interfacial, layer 1, layer 2), A=0 and 30")
    for flow in ("S", "P"):
        for r in RR:
            line = "   %s r=%g" % (flow, r)
            for A in (0, 30):
                fl, G = setup(flow, r, A, offsets(A)[1]); ns = NS(G, fl); phiex = G.fluxes(fl); vex = face_vel(G, phiex, 1.0)
                vel, ok, it = ns.solve(G, vex, vex)
                for (wn, lo, hi) in WIN[flow]:
                    ly = layers(G, vel, vex, lo, hi); line += " | A=%d %s " % (A, wn)+" ".join("%.3f" % (a/b) for a, b in ly)+("" if ok else " NOTCONV")
            pr(line)
    open(HERE+"/checks.txt", "w").write("\n".join(out)+"\n")


# ---------------- full matrix ----------------
def main():
    from multiprocessing import Pool
    t0 = time.time()
    jobs = [(fl, r, A, k) for fl in ("S", "P") for r in RR for A in ANG for k in range(len(offsets(A)))]
    with Pool(10) as pool: res = pool.map(case, jobs, chunksize=1)
    rows = [x for q in res for x in q[0]]; lay = [x for q in res for x in q[1]]
    with open(HERE+"/results.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow("flow,window,r,A,offset,velocity,conv,deff,variant,flux_error,flag".split(","))
        for x in rows: w.writerow(list(x[:9])+["%.6e" % x[9], x[10]])
    acc = {}; flags = {}
    for x in rows:
        key = (x[1], x[2], x[3], x[5], x[6], x[7], x[8]); acc.setdefault(key, []).append(x[9])
        if x[10]: flags[key] = x[10]
    mean = {k: 100*np.mean(v) for k, v in acc.items()}
    VAR = [("exact", "none", "exact velocity, no exch.")]+[("slow%g" % b, "none", "slow b=%g, no exch." % b) for b in BB]+[("slow%g" % b, v, "%s b=%g" % (v, b)) for v in CVAR for b in BB]
    out = ["Flux error [%] = mean over offsets of (plane flux)/(exact)-1. '*' marks a flag (U1: 1st-order upwind NS; E: energy not converged)."]
    wins = ["S-front", "S-side", "P"]
    for wn in wins:
        for r in RR:
            for dn in ("Leveque", "exponential"):
                out.append("\n== window %s, r=%g, deff %s, conv weno ==" % (wn, r, dn))
                out.append("%-28s" % "variant \\ A"+"".join("%8d" % A for A in ANG)+"   max|e|")
                for vl, v, name in VAR:
                    vals = [mean[(wn, r, A, vl, "weno", dn, v)] for A in ANG]
                    out.append("%-28s" % name+"".join("%7.1f%s" % (e, "*" if (wn, r, A, vl, "weno", dn, v) in flags else " ") for A, e in zip(ANG, vals))+"%8.1f" % max(np.abs(vals)))
    for dn in DEFF:
        out.append("\n== largest |error| over A of the offset mean, deff %s: weno / band ==" % dn)
        cols = [(wn, r) for wn in wins for r in RR]
        out.append("%-28s" % "variant"+"".join("%16s" % ("%s %g" % c) for c in cols))
        for vl, v, name in VAR:
            out.append("%-28s" % name+"".join("%16s" % ("%.1f / %.1f" % tuple(max(abs(mean[(wn, r, A, vl, cv, dn, v)]) for A in ANG) for cv in CONV)) for wn, r in cols))
    out.append("\n== largest |error| over A and single offsets (not the offset mean), deff Leveque, weno ==")
    for vl, v, name in VAR:
        out.append("%-28s" % name+"".join("%10.1f" % (100*max(max(np.abs(acc[(wn, r, A, vl, "weno", "Leveque", v)])) for A in ANG)) for wn in wins for r in RR))
    # layer speeds
    out.append("\n== tangential gas speed over exact, cell means: interfacial / layer 1 / layer 2 (sum over offsets) ==")
    agg = {}
    for x in lay:
        key = (x[1], x[2], x[3], x[5]); a = agg.setdefault(key, np.zeros((3, 2))); a += np.array(x[7])
    for wn in wins:
        for r in RR:
            for b in BB:
                out.append("-- %s r=%g b=%g --" % (wn, r, b))
                for n_, i in (("interfacial", 0), ("layer 1", 1), ("layer 2", 2)):
                    out.append("%-28s" % n_+"".join("%8.3f" % (agg[(wn, r, A, b)][i, 0]/agg[(wn, r, A, b)][i, 1]) for A in ANG))
    nsinfo = [x for q in res for x in q[2]["ns"]]
    out.append("\nNS solves %d, max iterations %d, not converged with WENO (1st-order used): %d" % (len(nsinfo), max(x[5] for x in nsinfo), sum(1 for x in nsinfo if x[6])))
    for x in nsinfo:
        if x[6]: out.append("   NS %s r=%g A=%d offset %d b=%g %s" % (x[0], x[1], x[2], x[3], x[4], x[6]))
    enbad = [x for q in res for x in q[2]["enbad"]]
    out.append("energy solves %d, not converged %d" % (sum(q[2]["en"] for q in res), len(enbad)))
    for x in enbad[:200]: out.append("   "+str(x))
    out.append("fit failures %d of %d interfacial cell-fields" % (sum(q[2]["fitfail"] for q in res), sum(q[2]["nfitcell"] for q in res)))
    out.append("max relative conservation defect over all energy solves %.2e" % max(q[2]["cons"] for q in res))
    sens = [x for q in res for x in q[2].get("sens", [])]
    if sens:
        d1 = np.array([100*abs(a-b) for _, a, b, _ in sens])
        out.append("sensitivity (1st-order NS cases): |flux error(1st order) - flux error(last WENO iterate)|, %d entries: median %.2f, 95th %.2f, max %.2f points" % (len(d1), np.median(d1), np.percentile(d1, 95), d1.max()))
        grp = {}
        for (flow, wn, r, A, k, b, cv, dn), a, bb, _ in sens:
            grp.setdefault((wn, r, A, b, cv, dn), []).append(100*(bb-a))
        nk = lambda wn, r, A: len(offsets(A))
        shift = {key: sum(v)/nk(*key[:3]) for key, v in grp.items()}
        out.append("   largest shift of an offset-mean table entry if the WENO iterate replaces the 1st-order field: %.2f points at %s" % (max(abs(v) for v in shift.values()), max(shift, key=lambda k_: abs(shift[k_]))))
    out.append("run time %.0f s" % (time.time()-t0))
    open(HERE+"/results.txt", "w").write("\n".join(out)+"\n")
    print("\n".join(out[-25:]))


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] == "checks": checks()
    if len(sys.argv) < 2 or sys.argv[1] == "run": main()
