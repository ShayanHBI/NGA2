"""Coarse part of the sphere test (../SPEC.md). python sphere.py <step> ; steps: unit, flat, checks, run, sens, report"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
GS = "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/gas_supply"
sys.path[:0] = [HERE, GS+"/modflux", GS+"/oblique", GS+"/bounded", HERE+"/../ref"]
import time, csv, pickle
from types import SimpleNamespace
from multiprocessing import Pool
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
import modflux as m, oblique as o, bval, fitdiag as fd
from supply import sw
import fw

SC = 0.65
GRID = os.environ.get("REFGRID", "fine")
PAIRS = [(5, 100), (10, 400), (20, 1600)]
SPEEDS = ["measured", "0.25", "0.4", "0.65"]
WINS = [("0-60", 0, 60), ("60-90", 60, 90), ("0-90", 0, 90), ("90-180", 90, 180), ("0-180", 0, 180)]
ROWS = ["solver", "step", "step, exact ell", "step, exact face values", "exact flux, modeled values", "exact flux, exact values", "exact flux, WENO", "step, profile conduction"]
EXF = ROWS[4:7]
TINY = 1e-9


def b_of(speed, th):
    if speed == "measured": return np.interp(np.degrees(th), [15.0, 45.0, 75.0, 105.0], [0.65, 0.38, 0.32, 0.24])
    return float(speed)*np.ones_like(th)


class Standin:
    """potential flow and conduction, used for unit tests only"""
    Re, Sh, th_sep = -1, 2.0, np.nan

    def psi(s, r, th):
        r = np.maximum(np.asarray(r, float), 1.0); return 0.5*(r**2-1/r)*np.sin(th)**2

    def c(s, r, th): return 1.0-1.0/np.maximum(np.asarray(r, float), 1.0)

    def q(s, th): return np.ones_like(th)

    def qint(s, a, b): return np.cos(a)-np.cos(b)


def reference(Re):
    if Re < 0: return Standin()
    import ref
    return ref.load(Re, GRID)


# ---------------- sphere geometry ----------------
def cell_integrals(x1, x2, bot, top, xs, R):
    """plane area, x moment and ring volume of the part of [x1,x2]x[bot,top] outside the circle"""
    pts = [x1, x2]
    for v in (0.0, bot, top):
        if v < R:
            h = np.sqrt(R*R-v*v); pts += [p for p in (xs-h, xs+h) if x1 < p < x2]
    pts = sorted(set(pts)); A = Mx = V = 0.0
    P = lambda u: 0.5*(u*np.sqrt(max(R*R-u*u, 0.0))+R*R*np.arcsin(np.clip(u/R, -1, 1)))
    for a, b in zip(pts[:-1], pts[1:]):
        um = 0.5*(a+b)-xs; rc = np.sqrt(R*R-um*um) if abs(um) < R else 0.0
        d = b-a; X2 = 0.5*(b*b-a*a)
        if rc <= bot:
            A += (top-bot)*d; Mx += (top-bot)*X2; V += 0.5*(top*top-bot*bot)*d
        elif rc < top:
            u1, u2 = a-xs, b-xs
            I1 = P(u2)-P(u1); Ix = xs*I1-(max(R*R-u2*u2, 0.0)**1.5-max(R*R-u1*u1, 0.0)**1.5)/3.0; I2 = R*R*d-(u2**3-u1**3)/3.0
            A += top*d-I1; Mx += top*X2-Ix; V += 0.5*(top*top*d-I2)
    return A, Mx, V


def base_index(G, nx, ny, x0):
    nc = nx*ny; G.nx, G.ny, G.nc = nx, ny, nc
    I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    G.xc = np.stack([x0+I+0.5, J+0.5], -1).reshape(nc, 2); G.cid = np.arange(nc).reshape(nx, ny)
    nfx = (nx+1)*ny; nf = nfx+nx*(ny+1); G.nfx, G.nf = nfx, nf
    G.fx = np.arange(nfx).reshape(nx+1, ny); G.fy = nfx+np.arange(nx*(ny+1)).reshape(nx, ny+1)
    L = -np.ones(nf, int); Rr = -np.ones(nf, int); d = np.zeros(nf, int); d[nfx:] = 1
    L[G.fx[1:, :]] = G.cid; Rr[G.fx[:-1, :]] = G.cid; L[G.fy[:, 1:]] = G.cid; Rr[G.fy[:, :-1]] = G.cid
    G.L, G.R, G.d = L, Rr, d


def sphere_geom(Rs, k, H=10.0, Re=100, pad=5, full=True):
    """ring-weighted cut cells of a sphere of radius Rs centred at x=(k+0.5)/8 on the axis"""
    G = SimpleNamespace(); G.ring = True; G.Rs = float(Rs); xs = (k+0.5)/8.0; G.xs = xs; G.H = H
    half = int(np.ceil(Rs+H+pad)); x0 = -half; nx, ny = 2*half+1, half; base_index(G, nx, ny, x0); G.x0 = x0
    nu = 2.0*Rs/max(Re, 1); G.nu, G.D = nu, nu/SC; G.kappa = 2.0/Rs; R = G.Rs
    nc = G.nc; V = np.zeros(nc); f = np.zeros(nc); xb = G.xc.copy()
    rc_ = lambda x: np.sqrt(np.maximum(R*R-(x-xs)**2, 0.0))
    dist = np.hypot(G.xc[:, 0]-xs, G.xc[:, 1])-R; G.dist = dist
    for c in range(nc):
        i, j = divmod(c, ny)
        if dist[c] > 1.5: f[c] = 1.0; V[c] = j+0.5; continue
        if dist[c] < -1.5: continue
        A, Mx, Vr = cell_integrals(x0+i, x0+i+1.0, float(j), j+1.0, xs, R)
        f[c] = A; V[c] = Vr
        if A > TINY: xb[c] = [Mx/A, Vr/A]
    G.f = f; G.inter = (f > TINY) & (f < 1-TINY); G.pure = f >= 1-TINY; G.gas = G.inter | G.pure
    V[~G.gas] = 0.0; V[G.pure] = G.xc[G.pure, 1]; xb[G.pure] = G.xc[G.pure]; G.V, G.xb = V, xb
    G.reg = G.gas & (dist < H)
    # faces: wet length wl and ring area w, wet end points A_, B_
    wl = np.zeros(G.nf); w = np.zeros(G.nf); A_ = np.zeros((G.nf, 2)); B_ = np.zeros((G.nf, 2))
    I, J = np.meshgrid(np.arange(nx+1), np.arange(ny), indexing="ij")
    X = x0+I.ravel()*1.0; Y = J.ravel()*1.0; lo = np.minimum(np.maximum(Y, rc_(X)), Y+1)
    wl[:G.nfx] = Y+1-lo; w[:G.nfx] = 0.5*((Y+1)**2-lo**2); A_[:G.nfx] = np.stack([X, lo], 1); B_[:G.nfx] = np.stack([X, Y+1], 1)
    I, J = np.meshgrid(np.arange(nx), np.arange(ny+1), indexing="ij")
    x1 = x0+I.ravel()*1.0; Y = J.ravel()*1.0; x2 = x1+1
    h = np.sqrt(np.maximum(R*R-Y*Y, 0.0)); hole = Y < R
    ov = np.where(hole, np.maximum(0.0, np.minimum(x2, xs+h)-np.maximum(x1, xs-h)), 0.0)
    a = np.where(hole & (x1 > xs-h) & (x1 < xs+h), np.minimum(xs+h, x2), x1)
    b = np.where(hole & (x2 > xs-h) & (x2 < xs+h), np.maximum(xs-h, x1), x2)
    wl[G.nfx:] = 1-ov; w[G.nfx:] = Y*(1-ov); A_[G.nfx:] = np.stack([a, Y], 1); B_[G.nfx:] = np.stack([b, Y], 1)
    wl[wl < 1e-12] = 0.0; w[wl == 0] = 0.0
    G.lostface = 0.0
    liq = ~G.gas; kill = np.zeros(G.nf, bool)
    for side in (G.L, G.R): kill |= (side >= 0) & liq[np.maximum(side, 0)]
    G.lostface = wl[kill].max(initial=0.0); wl[kill] = 0.0; w[kill] = 0.0
    G.wl, G.w, G.A_, G.B_ = wl, w, A_, B_
    G.fint = ((G.L >= 0) & G.inter[np.maximum(G.L, 0)]) | ((G.R >= 0) & G.inter[np.maximum(G.R, 0)])
    nid = np.arange((nx+1)*(ny+1)).reshape(nx+1, ny+1); G.nid = nid
    G.n0 = np.concatenate([nid[:, :-1].ravel(), nid[:-1, :].ravel()]); G.n1 = np.concatenate([nid[:, 1:].ravel(), nid[1:, :].ravel()])
    G.sg = np.where(G.d == 0, 1.0, -1.0)
    I, J = np.meshgrid(np.arange(nx+1), np.arange(ny+1), indexing="ij"); G.xn = np.stack([x0+I.ravel()*1.0, J.ravel()*1.0], 1)
    G.x3 = np.c_[G.xc, np.zeros(nc)]
    fc = np.zeros((G.nf, 2))
    I, J = np.meshgrid(np.arange(nx+1), np.arange(ny), indexing="ij"); fc[:G.nfx] = np.stack([x0+I, J+0.5], -1).reshape(-1, 2)
    I, J = np.meshgrid(np.arange(nx), np.arange(ny+1), indexing="ij"); fc[G.nfx:] = np.stack([x0+I+0.5, J], -1).reshape(-1, 2)
    G.f3 = np.c_[fc, np.zeros(G.nf)]
    if full: arcs_and_planes(G)
    return G


def arcs_and_planes(G):
    R, xs, x0, nx, ny, nc = G.Rs, G.xs, G.x0, G.nx, G.ny, G.nc
    bp = [0.0, np.pi]
    for X in range(x0, x0+nx+1):
        c = (xs-X)/R
        if -1 < c < 1: bp.append(np.arccos(c))
    for Y in range(1, ny+1):
        if Y <= R: a = np.arcsin(Y/R); bp += [a, np.pi-a]
    bp = np.unique(bp)
    th1 = np.full(nc, np.inf); th2 = np.full(nc, -np.inf); G.nseg = np.zeros(nc, int)
    G.arcm = np.zeros(nc); G.ca = np.zeros(nc)          # int sin, and int q sin
    pieces = []
    for a, b in zip(bp[:-1], bp[1:]):
        if b-a < 1e-12: continue
        t = 0.5*(a+b); i = int(np.floor(xs-R*np.cos(t)-x0)); j = min(int(np.floor(R*np.sin(t))), ny-1); c = G.cid[i, j]
        th1[c] = min(th1[c], a); th2[c] = max(th2[c], b); G.nseg[c] += 1; pieces.append((c, a, b))
    G.pieces = pieces; G.th1, G.th2 = th1, th2
    AI = np.zeros(nc); n3 = np.zeros((nc, 3)); xI3 = np.zeros((nc, 3)); dg = np.zeros(nc); thc = np.zeros(nc)
    sq = [np.array(p, float) for p in ((-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5))]
    point = lambda t: np.array([xs-R*np.cos(t), R*np.sin(t)])
    for c in np.where(G.inter)[0]:
        xc = G.xc[c]; f = G.f[c]
        if np.isfinite(th1[c]):
            p1, p2 = point(th1[c]), point(th2[c]); tm = 0.5*(th1[c]+th2[c])
        else:
            tm = np.arctan2(xc[1], -(xc[0]-xs)); p1 = p2 = point(tm)
        rad = point(tm)-np.array([xs, 0.0]); rad /= np.linalg.norm(rad)
        t = p2-p1
        if np.linalg.norm(t) > 1e-7:
            n = np.array([-t[1], t[0]])/np.linalg.norm(t)
            if n@rad < 0: n = -n
        else: n = rad
        poly = [xc+p for p in sq]; vals = [p@n for p in poly]; lo, hi = min(vals), max(vals)
        for _ in range(60):
            mid = 0.5*(lo+hi); out, _c = o.clip(poly, [v-mid for v in vals])
            if len(out) >= 3:
                P = np.array(out)-xc; Q = np.roll(P, -1, 0); ar = 0.5*(P[:, 0]*Q[:, 1]-Q[:, 0]*P[:, 1]).sum()
            else: ar = 0.0
            if ar > f: lo = mid
            else: hi = mid
        off = 0.5*(lo+hi)
        out, cut = o.clip(poly, [v-off for v in vals])
        if len(cut) == 2:
            mp = 0.5*(cut[0]+cut[1]); AI[c] = np.linalg.norm(cut[1]-cut[0])*mp[1]
        else: mp = xc-(n@xc-off)*n
        n3[c, :2] = n; xI3[c, :2] = xc-(n@xc-off)*n; dg[c] = n@G.xb[c]-off
        thc[c] = np.arctan2(mp[1], -(mp[0]-xs))
    G.AI, G.n3, G.xI3, G.dg, G.thc = AI, n3, xI3, dg, thc


def sphere_fields(G, rf):
    """exact nodal psi, face fluxes, cell and face values and arc fluxes from the reference"""
    R, xs = G.Rs, G.xs
    def psi_at(P):
        dx = P[..., 0]-xs; r = P[..., 1]; rr = np.hypot(dx, r)/R; th = np.arctan2(r, -dx)
        out = np.zeros(rr.shape); m_ = (rr > 1+1e-12) & (r > 0)
        if m_.any(): out[m_] = R*R*rf.psi(rr[m_], th[m_])
        return out
    def c_at(P):
        dx = P[..., 0]-xs; r = P[..., 1]; return rf.c(np.maximum(np.hypot(dx, r)/R, 1.0), np.arctan2(r, -dx))
    G.psin = psi_at(G.xn)
    G.phiex = np.where(G.wl > 0, G.sg*(G.psin[G.n1]-G.psin[G.n0]), 0.0)
    g = (np.arange(16)+.5)/16-.5; X, Y = np.meshgrid(g, g, indexing="ij"); P = np.stack([X.ravel(), Y.ravel()], 1)
    thex = c_at(G.xb)*G.gas
    cc = np.where(G.gas)[0]
    for q in np.array_split(cc, max(1, len(cc)//400)):
        x = G.xc[q][:, None, :]+P[None]; out = np.hypot(x[..., 0]-xs, x[..., 1]) > R
        v = c_at(x)*out; n = out.sum(1); thex[q] = np.where(n > 8, v.sum(1)/np.maximum(n, 1), thex[q])
    G.thex = thex
    # flux-weighted exact value of each wet face
    N = 24; t = np.linspace(0, 1, N+1)
    pts = G.A_[:, None, :]+(G.B_-G.A_)[:, None, :]*t[None, :, None]
    dp = np.diff(psi_at(pts), axis=1); cm = c_at(0.5*(pts[:, 1:]+pts[:, :-1])); den = dp.sum(1)
    mid = c_at(0.5*(G.A_+G.B_))
    G.thx = np.where(np.abs(den) > 1e-12, (cm*dp).sum(1)/np.where(np.abs(den) > 1e-12, den, 1.0), mid)
    arc = np.zeros(G.nc); area = np.zeros(G.nc)
    for c, a, b in G.pieces:
        arc[c] += G.D*R*rf.qint(a, b); area[c] += R*R*(np.cos(a)-np.cos(b))
    G.arcflux, G.arcarea = arc, area
    G.ell_ex = np.where(arc > 0, G.D*area/np.where(arc > 0, arc, 1.0), np.inf)
    G.cellsel = np.ones(G.nc, bool)
    G.winf = [(n, (np.degrees(G.thc) >= lo) & (np.degrees(G.thc) < hi+(1e-9 if hi == 180 else 0))) for n, lo, hi in WINS]
    G.wins = G.winf


# ---------------- Navier-Stokes on the pure cells ----------------
class NS:
    """oblique.NS with ring terms; outflow(cell)->bool gives pressure outflow (flat control), else one pinned pressure"""
    def __init__(N, G, nu, pex, outflow=None):
        nx, ny = G.nx, G.ny; L, R = G.L, G.R
        ok = (L >= 0) & (R >= 0); Lc, Rc = np.maximum(L, 0), np.maximum(R, 0)
        pp = ok & G.pure[Lc] & G.pure[Rc]; inreg = G.reg & G.pure
        unkm = pp & inreg[Lc] & inreg[Rc]
        if outflow is not None:
            down = outflow
            unkm = unkm | (pp & inreg[Rc] & ~inreg[Lc] & down[Lc]) | (pp & inreg[Lc] & ~inreg[Rc] & down[Rc])
        unk = np.where(unkm)[0]; N.unk = unk; nu_ = len(unk)
        cells = np.where(inreg)[0]; N.cells = cells; npc = len(cells); N.nu_, N.np_, N.n = nu_, npc, nu_+npc; N.G = G
        isx = G.d[unk] == 0; k = np.where(isx, unk, unk-G.nfx)
        I = np.where(isx, k//ny, k//(ny+1)); J = np.where(isx, k % ny, k % (ny+1))
        X = lambda i, j: G.fx[np.clip(i, 0, nx), np.clip(j, 0, ny-1)]
        Y = lambda i, j: G.fy[np.clip(i, 0, nx-1), np.clip(j, 0, ny)]
        S = lambda di, dj: np.where(isx, X(I+di, J+dj), Y(I+di, J+dj))
        ring = G.ring; one = np.ones(nu_); rc = J+0.5; Js = np.maximum(J, 1.0)
        fN = (J+1)/rc if ring else one; fS = J/rc if ring else one
        nb = []; opp = []; far = []; ta = []; tb = []; ca = []; cb = []; ds = []; dn = []
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nb.append(S(di, dj)); opp.append(S(-di, -dj)); far.append(S(2*di, 2*dj)); sg = di+dj
            if di:
                i0 = I+1 if di > 0 else I
                # u_x: two x faces; u_r: the x faces of the cells below and above, r weighted
                a = np.where(isx, X(I, J) if di > 0 else X(I-1, J), X(i0, J-1))
                b = np.where(isx, X(I+1, J) if di > 0 else X(I, J), X(i0, J))
                wa = (J-0.5)/(2*Js) if ring else 0.5*one; wb = (J+0.5)/(2*Js) if ring else 0.5*one
                ca.append(sg*np.where(isx, 0.5, wa)); cb.append(sg*np.where(isx, 0.5, wb)); ds.append(one); dn.append(one)
            else:
                j0 = J+1 if dj > 0 else J
                a = np.where(isx, Y(I-1, j0), Y(I, J)); b = np.where(isx, Y(I, j0), Y(I, J+dj))
                fx_ = fN if dj > 0 else fS
                if ring: wb = (J+dj)/(2*Js)
                else: wb = 0.5*one
                ca.append(sg*np.where(isx, 0.5*fx_, 0.5)); cb.append(sg*np.where(isx, 0.5*fx_, wb))
                if ring:
                    rcu = J+0.5*dj
                    ds.append(np.where(isx, fx_, J/np.where(isx, 1.0, rcu))); dn.append(np.where(isx, fx_, (J+dj)/np.where(isx, 1.0, rcu)))
                else: ds.append(one); dn.append(one)
            ta.append(a); tb.append(b)
        N.nb, N.opp, N.far, N.ta, N.tb, N.ca, N.cb = (np.array(v) for v in (nb, opp, far, ta, tb, ca, cb))
        row = []; col = []; val = []; r0 = np.arange(nu_)
        for q in range(4):
            row += [r0, r0]; col += [N.nb[q], unk]; val += [-nu*dn[q], nu*ds[q]]
        row += [r0, r0]; col += [G.nf+R[unk], G.nf+L[unk]]; val += [one, -one]
        ii = cells//ny; jj = cells % ny; rows_c = nu_+np.arange(npc)
        fp = (jj+1)/(jj+0.5) if ring else np.ones(npc); fm = jj/(jj+0.5) if ring else np.ones(npc)
        cc = [G.fx[ii+1, jj], G.fx[ii, jj], G.fy[ii, jj+1], G.fy[ii, jj]]; cv = [np.ones(npc), -np.ones(npc), fp, -fm]
        keep = np.ones(npc, bool)
        if outflow is None: keep[0] = False; row.append(rows_c[:1]); col.append(G.nf+cells[:1]); val.append(np.ones(1))
        for c_, v_ in zip(cc, cv): row.append(rows_c[keep]); col.append(c_[keep]); val.append(v_[keep])
        N.crow, N.ccol, N.cval = np.concatenate(row), np.concatenate(col), np.concatenate(val)
        colmap = -np.ones(G.nf+G.nc, int); colmap[unk] = np.arange(nu_); colmap[G.nf+cells] = nu_+np.arange(npc); N.colmap = colmap
        N.pex = pex

    def solve(N, vfix, vinit):
        sch_ = ((0.7, 0.5, 1.0, 600), (0.7, 0.05, 0.1, 1500), (1.0, 0.05, 0.3, 2000), (0.7, 0.01, 0.03, 4000), (0.3, 0.02, 0.05, 5000),
                (1.0, 0.02, 0.05, 8000), (1.0, 0.1, 0.2, 8000), (0.2, 0.2, 0.5, 8000), (1.0, 0.01, 1.0, 8000), (0.7, 0.002, 0.005, 20000), (0.9, 0.03, 0.2, 8000))
        for sch in sch_:
            vel, ok = N.picard(vfix, vinit, 3, sch)
            if ok: return vel, ""
        for sch in sch_[:1]:
            vel, ok = N.picard(vfix, vinit, 1, sch)
        return vel, "U1" if ok else "U1X"

    def picard(N, vfix, vinit, order, sch, tol=1e-8):
        G = N.G; nu_, n = N.nu_, N.n; unk = N.unk
        vel = vfix.copy(); vel[unk] = vinit[unk]
        known = np.concatenate([vfix, N.pex]); known[unk] = 0.0; known[G.nf+N.cells] = 0.0
        cm = N.colmap; c_un = cm[N.ccol] >= 0
        base_rhs = -np.bincount(N.crow[~c_un], N.cval[~c_un]*known[N.ccol[~c_un]], minlength=n)
        rr, cc, vv = N.crow[c_un], cm[N.ccol[c_un]], N.cval[c_un]
        r0 = np.tile(np.arange(nu_), 4); self4 = np.tile(unk, 4); row = np.tile(r0, 3)
        nb, opp, far = N.nb.ravel(), N.opp.ravel(), N.far.ravel(); ta, tb, ca, cb = N.ta.ravel(), N.tb.ravel(), N.ca.ravel(), N.cb.ravel()
        vw = None; lu = None; age = 0; prev = np.inf
        x = np.concatenate([vel[unk], N.pex[N.cells]])
        om, start, bmax, itm = sch; beta = start*np.ones(4*nu_); old = np.zeros(4*nu_)
        for _ in range(itm):
            F = ca*vel[ta]+cb*vel[tb]
            pos = F > 0
            U = np.where(pos, self4, nb); D = np.where(pos, nb, self4); UU = np.where(pos, opp, far)
            v = sw((np.abs(vel[UU]-vel[U])+1e-15)/(np.abs(vel[U]-vel[D])+1e-15)) if order == 3 else np.zeros_like(F)
            if vw is None: vw = v
            else:
                f = v-vw
                beta = np.maximum(np.where(f*old < 0, 0.5*beta, np.where(f*old > 0, np.minimum(1.15*beta, bmax), beta)), 1e-4)
                vw = vw+beta*f; old = f
            if order == 3: cU, cD, cUU = 0.5*(1+2*vw), 0.5*(1-vw), -0.5*vw
            else: cU, cD, cUU = np.ones_like(F), np.zeros_like(F), np.zeros_like(F)
            col = np.concatenate([U, D, UU]); val = np.concatenate([F*cU, F*cD, F*cUU])
            mm = cm[col] >= 0
            rhs = base_rhs-np.bincount(row[~mm], val[~mm]*known[col[~mm]], minlength=n)
            ar = np.concatenate([rr, row[mm]]); ac = np.concatenate([cc, cm[col[mm]]]); av = np.concatenate([vv, val[mm]])
            fresh = lu is None or age >= 8
            if fresh: lu = splu(coo_matrix((av, (ar, ac)), shape=(n, n)).tocsc()); age = 0
            age += 1
            x[:nu_] = vel[unk]
            dx = lu.solve(rhs-np.bincount(ar, av*x[ac], minlength=n)); x += dx
            du = dx[:nu_]; err = np.abs(du).max()
            if order == 3: err = max(err, np.abs(F*(v-vw)*(vel[U]-0.5*vel[D]-0.5*vel[UU])).max())
            if not np.isfinite(err) or err > 1e6: return vfix.copy(), False
            if err < tol and fresh:
                vel[unk] = x[:nu_]; return vel, True
            if err < tol or err > 1.5*prev: age = 8
            prev = err
            vel[unk] += om*du
        return vel, False


def vel_of(G, phi): return np.where(G.w > 0, phi/np.where(G.w > 0, G.w, 1.0), 0.0)


def coarse_flow(G, speed, ns=None):
    """face fluxes: faces of interfacial cells from b(node)*psi, unknown faces from Navier-Stokes"""
    dx = G.xn[:, 0]-G.xs; th = np.arctan2(G.xn[:, 1], -dx)
    b = np.ones(G.psin.size) if speed == "exactb" else b_of(speed, th)
    bpsi = b*G.psin
    slow = np.where(G.fint & (G.wl > 0), G.sg*(bpsi[G.n1]-bpsi[G.n0]), G.phiex)
    ns = NS(G, G.nu, np.zeros(G.nc)) if ns is None else ns
    vel, flag = ns.solve(vel_of(G, slow), vel_of(G, G.phiex))
    return vel*G.w, flag


# ---------------- fit ----------------
def samples(G):
    """positions, direction and face of every fit sample: faces between pure cells, copied in azimuth"""
    ok = (G.L >= 0) & (G.R >= 0); fs = np.where(ok & G.pure[np.maximum(G.L, 0)] & G.pure[np.maximum(G.R, 0)])[0]
    pos = []; ef = []; face = []; fac = []
    for f in fs:
        x, r = G.f3[f, 0], G.f3[f, 1]
        if np.hypot(x-G.xs, r)-G.Rs > 8: continue
        N = max(4, int(round(2*np.pi*r))); a = 2*np.pi*np.arange(N)/N
        p = np.stack([np.full(N, x), r*np.cos(a), r*np.sin(a)], 1)
        if G.d[f] == 0: pos.append(p); ef.append(np.full(N, 1)); face.append(np.full(N, f)); fac.append(np.ones(N))
        else:
            for e, c in ((2, np.cos(a)), (3, np.sin(a))): pos.append(p); ef.append(np.full(N, e)); face.append(np.full(N, f)); fac.append(c)
    return np.concatenate(pos), np.concatenate(ef).astype(np.int32), np.concatenate(face), np.concatenate(fac)


def fit_sphere(G, vel, smp):
    pos, ef, face, fac = smp; uf = vel[face]*fac
    out = SimpleNamespace(Us=np.zeros((G.nc, 3)), La=np.zeros((G.nc, 2, 2)), ok=np.zeros(G.nc, bool), qu=np.zeros(G.nc), q=np.zeros(G.nc), nfail=0, trL=np.zeros(G.nc), nmax=0)
    for c in np.where(G.inter)[0]:
        sel = np.where((np.abs(pos-G.x3[c]) <= 5.5).all(1))[0]; out.nmax = max(out.nmax, len(sel))
        Us, La, trL, qu, nfit, ok = fw.w_fit(np.asfortranarray(pos[sel].T), ef[sel], uf[sel], np.zeros(3), G.n3[c], G.xI3[c], G.kappa, G.nu)
        if not ok: out.nfail += 1; continue
        out.ok[c] = True; out.Us[c] = Us; out.La[c] = La; out.qu[c] = qu; out.trL[c] = trL
        out.q[c] = fw.w_inv_ell(max(trL, 0.0), np.sqrt(np.sum(Us**2)), G.nu, SC, G.kappa)
    out.has = out.ok.copy()
    return out


def fit_flat(G, fl, vel):
    fd.FL["fl"] = fl
    ft = fd.fit(G, vel, np.where(G.inter)[0], *fd.V["lam 1.5-3.5 rest"])
    us, La, good, ui = ft
    out = SimpleNamespace(Us=np.zeros((G.nc, 3)), La=np.zeros((G.nc, 2, 2)), ok=np.zeros(G.nc, bool), qu=np.zeros(G.nc), q=np.zeros(G.nc), nfail=0)
    c, sI, usc, Lc, ell, invu, uit = m.cell_data(G, fl, "fit", ft)
    t3 = np.r_[G.t, 0.0]
    for k, cc in enumerate(c):
        t1, t2 = fw.w_tangents(G.n3[cc]); a = np.array([t3@t1, t3@t2])
        out.ok[cc] = True; out.Us[cc] = (usc[k]+uit[k])*t3; out.La[cc] = Lc[k]*np.outer(a, a); out.qu[cc] = invu[k]
        out.q[cc] = 1.0/ell[k]
    cp = m.cell_data(G, fl, "fit", ft, prof=True)[0]
    out.has = np.zeros(G.nc, bool); out.has[cp] = True
    out.nfail = int((G.inter & G.reg).sum()-(out.ok & G.reg).sum())
    return out


MIRROR = [True]


def sources(G, fit):
    """interfacial cells (and their mirror across the axis) as planes carrying the fit"""
    M = np.diag([1.0, -1.0, 1.0]); out = []
    for c in np.where(G.inter)[0]:
        s = SimpleNamespace(c=c, n=G.n3[c], xI=G.xI3[c], w=G.AI[c], ok=bool(fit.ok[c]), has=bool(fit.has[c]), hk=0.5*G.kappa, Us=fit.Us[c], La=fit.La[c], qu=fit.qu[c], q=fit.q[c])
        t1, t2 = fw.w_tangents(s.n); s.t1, s.t2 = t1, t2; out.append(s)
        if G.ring and MIRROR[0]:
            T = np.stack([t1, t2]); Lg = T.T@s.La@T; n = M@s.n; u1, u2 = fw.w_tangents(n); U = np.stack([u1, u2])
            out.append(SimpleNamespace(c=c, n=n, xI=M@s.xI, w=s.w, ok=s.ok, has=s.has, hk=s.hk, Us=M@s.Us, La=U@(M@Lg@M)@U.T, qu=s.qu, q=s.q, t1=u1, t2=u2))
    return out


def surf(x, s):
    return fw.w_surf(np.asfortranarray(x.T), s.n, s.xI, s.hk)


# ---------------- plane data and face values ----------------
class Layer:
    """plane data of the cells (as plane_data) and the face ratio from two values (as cell_thickness, face_values)"""
    def __init__(B, G, fit):
        nc = G.nc; ij = np.stack(np.divmod(np.arange(nc), G.ny), 1); src = sources(G, fit)
        has = np.zeros(nc, bool); n = np.zeros((nc, 3)); xI = np.zeros((nc, 3)); hU = np.zeros(nc); hk = np.zeros(nc); q = np.zeros(nc); qu = np.zeros(nc)
        c = np.where(G.inter & fit.has)[0]
        has[c] = True; n[c] = G.n3[c]; xI[c] = G.xI3[c]; hU[c] = G.dg[c]; hk[c] = 0.5*G.kappa; q[c] = fit.q[c]; qu[c] = fit.qu[c]
        inter2 = G.inter.reshape(G.nx, G.ny); near = np.zeros_like(inter2); first = np.zeros_like(inter2)
        for i, j in np.argwhere(inter2):
            near[max(i-2, 0):i+3, max(j-2, 0):j+3] = True
            for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                if 0 <= i+a < G.nx and 0 <= j+b < G.ny: first[i+a, j+b] = True
        B.cls = np.where(G.inter, 2, np.where(first.ravel() & G.pure, 1, 0))
        pc = np.where(near.ravel() & G.pure)[0]
        W = np.zeros(len(pc)); s = np.zeros((3, len(pc)))
        for sr in src:
            if not sr.has: continue
            sel = np.where((np.abs(G.x3[pc]-sr.xI) <= 6.5).all(1))[0]
            if not len(sel): continue
            r = surf(G.x3[pc[sel]], sr); eta, rho, arc = r[0], r[6], r[7]
            ok = (arc < 2.5) & (rho >= 0.05); w = (1-arc[ok]/2.5)*sr.w; k = sel[ok]
            np.add.at(W, k, w)
            for a, v in enumerate((sr.q, sr.qu, sr.hk)): np.add.at(s[a], k, w*v)
        g = W > 0; c = pc[g]; has[c] = True; s = s[:, g]/W[g]; q[c], qu[c], hk[c] = s
        if G.ring:
            d = G.x3[c]-np.array([G.xs, 0, 0]); rr = np.linalg.norm(d, axis=1); n[c] = d/rr[:, None]; hU[c] = rr-G.Rs
        else:
            n[c] = G.n3[c]; hU[c] = G.ec[c]
        xI[c] = G.x3[c]-hU[c][:, None]*n[c]
        B.G, B.has, B.n, B.xI, B.hU, B.hk, B.q, B.qu = G, has, n, xI, hU, hk, q, qu
        # outer samples of the layer cells: pure cells 2.5 to 3.5 above the plane, arc below 2.5
        lay = np.where(has & (G.inter | (hU < 2.5)))[0]
        pure = np.where(G.pure)[0]; M = np.array([1.0, -1.0, 1.0])
        cells = []; rows_ = []; es = []; used = []
        for u in lay:
            box = pure[(np.abs(ij[pure]-ij[u]) <= 8).all(1)]
            x = G.x3[box]; idx = box
            if G.ring and MIRROR[0]: x = np.concatenate([x, x*M]); idx = np.concatenate([box, box])
            sr = SimpleNamespace(n=n[u], xI=xI[u], hk=hk[u]); r = surf(x, sr); eta, rho, arc = r[0], r[6], r[7]
            ok = (eta >= 2.5) & (eta <= 3.5) & (arc < 2.5) & (rho >= 0.05)
            if not ok.any(): continue
            w = 1-arc[ok]/2.5; cells.append(u); rows_.append((idx[ok], w/w.sum())); es.append(np.sum(w*eta[ok])/w.sum())
        B.c = np.array(cells, int); B.es = np.array(es)
        B.wr = np.concatenate([np.full(len(a), k) for k, (a, b) in enumerate(rows_)]); B.wc = np.concatenate([a for a, b in rows_]); B.wv = np.concatenate([b for a, b in rows_])
        B.pos = np.full(nc, -1); B.pos[B.c] = np.arange(len(B.c))

    def attach(B, E):
        G = B.G; B.fd = (G.d[E.f]+1).astype(np.int32); B.xf = G.f3[E.f]
        return B

    def ratio(B, th, U, ths=None):
        G = B.G; c = B.c
        ys = np.bincount(B.wr, B.wv*(th if ths is None else ths)[B.wc], minlength=len(c))
        W, q = fw.w_two(np.asfortranarray(B.n[c].T), B.hU[c], G.inter[c].astype(np.int32), B.es, th[c], ys)
        r = np.ones(len(U)); hat = np.ones(len(U)); k = B.pos[U]; w = k >= 0
        if w.any():
            u = U[w]; rr, hh = fw.w_ratio2(B.fd[w], np.asfortranarray(B.xf[w].T), np.asfortranarray(B.n[u].T), np.asfortranarray(B.xI[u].T),
                                         G.inter[u].astype(np.int32), B.hU[u], W[k[w]], q[k[w]], B.qu[u])
            r[w] = rr; hat[w] = hh
        return r, hat


def end_rule(E, G, phi, S, U, r, hat, cfl):
    ph = np.abs(phi[E.f]); um = (ph/np.maximum(G.w[E.f], 1e-12))[S & (G.wl[E.f] > .2)].max(); dt = cfl/um
    need = np.bincount(U, ph*np.where(S, np.maximum(np.maximum(1, r), hat), 1.), minlength=G.nc)*dt
    return need > G.V


bval.end_rule = end_rule


# ---------------- scalar balance ----------------
class Energy:
    def __init__(E, G, D):
        L, R = G.L, G.R; ok = (L >= 0) & (R >= 0); Lc, Rc = np.maximum(L, 0), np.maximum(R, 0)
        f = np.where(ok & (G.w > 0) & (G.reg[Lc] | G.reg[Rc]))[0]
        E.f = f; a, b = L[f], R[f]; E.a, E.b = a, b
        assert np.all(G.gas[a]) and np.all(G.gas[b])
        stride = np.where(G.d[f] == 0, G.ny, 1); E.am, E.bp = a-stride, b+stride
        # far upwind cell across the axis: the cell itself
        if G.ring: E.am = np.where((G.d[f] == 1) & (a % G.ny == 0), a, E.am)
        E.dist = np.maximum(np.abs(G.xb[b, G.d[f]]-G.xb[a, G.d[f]]), 1e-12); E.Gc = G.w[f]*D/E.dist
        cells = np.where(G.reg)[0]; E.cells = cells; n = len(cells); E.n = n
        ref_ = np.unique(np.concatenate([a, b, E.am[G.gas[E.am]], E.bp[G.gas[E.bp]]]))
        kn = np.setdiff1d(ref_, cells); E.kn = kn; E.ntot = n+len(kn)
        idx = -np.ones(G.nc, int); idx[cells] = np.arange(n); idx[kn] = n+np.arange(len(kn)); E.idx = idx
        E.thex = G.thex; E.icell = np.where(G.inter & G.reg)[0]; E.fint = G.inter[a] | G.inter[b]


def deff_of(G, q):
    """d_eff = ell G(2 d_g/ell) on interfacial cells, d_g where 1/ell=0"""
    dg = np.where(G.inter, np.maximum(G.dg, 1e-12), 1.0); good = q > 0
    g = fw.w_g(2*dg*np.where(good, q, 1.0))
    return np.where(good, g/np.where(good, q, 1.0), dg)


def profile_G(G, E, L, S):
    """conductances of the modeled faces from gs_cond (as profile_faces), two-point where not valid"""
    Gc = E.Gc.copy(); nbad = 0
    for k in np.where(S)[0]:
        a, b = E.a[k], E.b[k]
        if not (L.has[a] and L.has[b]): continue
        f = E.f[k]; ina, inb = int(G.inter[a]), int(G.inter[b])
        q = 2.0/(1.0/max(L.q[a], 1e-8)+1.0/max(L.q[b], 1e-8))
        Ks = 0.0; n_ = 0; valid = True
        for side, c in ((1, a), (2, b)):
            if side == 1 and inb and not ina: continue
            if side == 2 and ina and not inb: continue
            num, dT, ok = fw.w_cond(int(G.d[f])+1, G.f3[f], L.n[c], L.xI[c], q, G.x3[a], G.x3[b], ina, L.hU[a], inb, L.hU[b])
            if not ok or abs(dT) < 1e-6: valid = False
            else: Ks += num/dT; n_ += 1
        if valid and n_ and Ks >= 0: Gc[k] = G.w[f]*G.D*Ks/n_
        else: nbad += 1
    return Gc, nbad


# ---------------- correction of the fluxes ----------------
def psi_solver(G, phi):
    px = phi[:G.nfx].reshape(G.nx+1, G.ny)
    return np.concatenate([np.zeros((G.nx+1, 1)), np.cumsum(px, 1)], 1).ravel()


def node_model(G, fit, nodes3):
    """weighted model flux-function vector and height at the given points from the cells within an arc of 2.5"""
    nn = len(nodes3); Wn = np.zeros(nn); En = np.zeros(nn); Wm = np.zeros(nn); Um = np.zeros((nn, 3))
    for s in sources(G, fit):
        sel = np.where((np.abs(nodes3-s.xI) <= 6.5).all(1))[0]
        if not len(sel): continue
        eta, s1, s2, tf1, tf2, nf, rho, arc = surf(nodes3[sel], s)
        ok = (arc < 2.5) & (rho >= 0.05); k = sel[ok]; w = (1-arc[ok]/2.5)*s.w
        if not len(k): continue
        np.add.at(Wn, k, w); np.add.at(En, k, w*eta[ok])
        if not s.ok: continue
        us = np.array([s.Us@s.t1, s.Us@s.t2])
        U = fw.w_umod(eta[ok], s1[ok], s2[ok], 2*s.hk, us, s.La, s.qu)
        V = (U[0]*tf1[:, ok]+U[1]*tf2[:, ok]).T
        np.add.at(Um, k, w[:, None]*V); np.add.at(Wm, k, w)
    return Wn, En, Wm, Um


def dry_nodes(G):
    nx, ny = G.nx, G.ny; dry = np.zeros((nx+1, ny+1), bool)
    wx = G.wl[:G.nfx].reshape(nx+1, ny) <= 0; wy = G.wl[G.nfx:].reshape(nx, ny+1) <= 0
    dry[:, :-1] |= wx; dry[:, 1:] |= wx; dry[:-1, :] |= wy; dry[1:, :] |= wy
    return dry.ravel()


def correct(G, fit, phi0, fl=None):
    if G.ring:
        psi = psi_solver(G, phi0); seen = np.ones(psi.size, bool); xn = G.xn
        eta0 = np.hypot(xn[:, 0]-G.xs, xn[:, 1])-G.Rs; sg, n0, n1 = G.sg, G.n0, G.n1
    else:
        N = m.Nodes(G); psi = N.psi_solver(phi0)[0]; seen = N.seen; xn = N.x; eta0 = N.eta; sg, n0, n1 = N.sg, N.n0, N.n1
    sel = np.where(seen & (eta0 < 6.5) & (eta0 > -2))[0]
    Wn, En, Wm, Um = node_model(G, fit, np.c_[xn[sel], np.zeros(len(sel))])
    d = np.zeros(psi.size); dry = dry_nodes(G)[sel]
    eb = En/np.where(Wn > 0, Wn, 1.0)
    cand = ~dry & (Wn > 0) & (eb < 4) & (Wm > 0)
    if G.ring:
        dx = xn[sel, 0]-G.xs; r = xn[sel, 1]; th = np.arctan2(r, -dx)
        e = np.stack([np.sin(th), np.cos(th), 0*th], 1); cand &= r > 0
    else:
        r = 1.0; e = np.tile(np.r_[G.t, 0.0], (len(sel), 1))
    mod = r*(Um*e).sum(1)/np.where(Wm > 0, Wm, 1.0)
    d[sel] = np.where(cand, fw.w_ramp(eb)*(mod-psi[sel]), 0.0)
    dphi = sg*(d[n1]-d[n0])
    inf_dry = np.abs(dphi[G.wl <= 0]).max(initial=0.0)
    return phi0+np.where(G.wl > 0, dphi, 0.0), inf_dry


# ---------------- rows of one geometry ----------------
def make_rows(G, E, D, phi0, fitA, phix, fitX, LA, LX, names, S0, windows, info):
    """S0: faces (of E.f) of the interfacial and first gas cells. Returns {row: (theta, deff, converged)}"""
    fl = SimpleNamespace(D=D); Z = np.zeros(len(E.f)); no = np.zeros(len(E.f), bool); out = {}
    de_fit = deff_of(G, fitA.q) if fitA is not None else None
    qex = np.where(np.isfinite(G.ell_ex), 1.0/G.ell_ex, 0.0); de_ex = deff_of(G, qex)
    phic = None
    if any(n.startswith("step") for n in names):
        phic, dryc = correct(G, fitA, phi0)
        info["divchg"] = max(info.get("divchg", 0.0), np.abs(m.cell_div(G, phic)-m.cell_div(G, phi0))[G.reg].max())
        info["dry"] = max(info.get("dry", 0.0), dryc)
        info["dphi"] = np.abs(phic-phi0).max()

    def mod(lab, phi, L, de, prof=False):
        U = np.where(phi[E.f] > 0, E.a, E.b); S = S0 & L.has[U]; L.attach(E)
        cov = np.where(S, L.ratio(E.thex, U)[0], 0.0); K0 = E.Gc
        if prof:
            E.Gc, nbad = profile_G(G, E, L, S0); info["cond_twopoint"] = nbad
        th, ok, er, it, extra = bval.solve(E, G, fl, phi, de, S, L, cov, cfl=0.035)
        E.Gc = K0; info["lowgas"] = max(info.get("lowgas", 0), int(extra[1])); info["nowenokept"] = max(info.get("nowenokept", 0), int((S0 & ~S).sum()))
        out[lab] = (th, de, bool(ok) and er < 1e-4); info.setdefault("res", {})[lab] = float(er)

    def ex(lab, phi, de):
        th, ok = m.solve(E, G, fl, phi, de, S0, Z, np.where(S0, phi[E.f]*G.thx[E.f], 0.0))[:2]; out[lab] = (th, de, bool(ok))

    def wen(lab, phi, de):
        th, ok = m.solve(E, G, fl, phi, de, no, Z, Z)[:2]; out[lab] = (th, de, bool(ok))

    for n in names:
        if n == "solver": wen(n, phi0, de_fit)
        elif n == "step": mod(n, phic, LA, de_fit)
        elif n == "step, exact ell": mod(n, phic, LA, de_ex)
        elif n == "step, exact face values": ex(n, phic, de_fit)
        elif n == "exact flux, modeled values": mod(n, phix, LX, de_ex)
        elif n == "exact flux, exact values": ex(n, phix, de_ex)
        elif n == "exact flux, WENO": wen(n, phix, de_ex)
        elif n == "step, profile conduction": mod(n, phic, LA, de_fit, True)
    return out


def evaluate(G, D, res):
    """per row and window: flux error, scalar error, converged"""
    out = []
    for lab, (th, de, ok) in res.items():
        for (w, mf), (_, ms) in zip(G.winf, G.wins):
            c = np.where(G.inter & G.reg & mf)[0]; s = np.where(G.inter & G.reg & ms)[0]
            num = np.sum(D*th[c]/de[c]*G.AI[c]); den = np.sum(G.arcflux[c])
            out.append((lab, w, num/den-1, np.sum(th[s]*G.AI[s])/np.sum(G.thex[s]*G.AI[s])-1, ok, num, den))
    return out


def s0_faces(G, E, cls):
    return np.maximum(cls[E.a], cls[E.b]) > 0


def cls_of(G):
    inter2 = G.inter.reshape(G.nx, G.ny); first = np.zeros_like(inter2)
    for i, j in np.argwhere(inter2):
        for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            if 0 <= i+a < G.nx and 0 <= j+b < G.ny: first[i+a, j+b] = True
    return np.where(G.inter, 2, np.where(first.ravel() & G.pure, 1, 0))


def job(args):
    """one sphere position: (R, Re, k, H, speeds, rows, mirror)"""
    R, Re, k, H, speeds, names, mirror = args; t0 = time.time(); MIRROR[0] = mirror
    rf = reference(Re); G = sphere_geom(R, k, H, Re); sphere_fields(G, rf); D = G.D
    E = Energy(G, D); smp = samples(G); S0 = s0_faces(G, E, cls_of(G)); info = {}
    rows = []; vex = vel_of(G, G.phiex)
    exn = [n for n in names if n in EXF]
    if exn:
        fitX = fit_sphere(G, vex, smp); LX = Layer(G, fitX)
        res = make_rows(G, E, D, None, None, G.phiex, fitX, None, LX, exn, S0, None, info)
        for x in evaluate(G, D, res): rows.append((R, Re, k, H, "exact")+x)
        info["fitfail_x"] = fitX.nfail; info["nmax"] = fitX.nmax
    ns = NS(G, G.nu, np.zeros(G.nc)) if speeds else None
    for sp in speeds:
        phi0, flag = coarse_flow(G, sp, ns)
        info["netflux"] = max(info.get("netflux", 0.0), np.abs(m.cell_div(G, phi0))[G.reg].max())
        if flag: info.setdefault("nsflag", []).append((R, Re, k, sp, flag))
        fitA = fit_sphere(G, vel_of(G, phi0), smp); LA = Layer(G, fitA)
        info["fitfail"] = info.get("fitfail", 0)+fitA.nfail
        res = make_rows(G, E, D, phi0, fitA, None, None, LA, None, [n for n in names if n not in EXF], S0, None, info)
        for x in evaluate(G, D, res): rows.append((R, Re, k, H, sp)+x)
        if sp == speeds[0]:
            info["dxell"] = {}
            for w, mf in G.winf:
                c = np.where(G.inter & G.reg & mf)[0]
                info["dxell"][w] = (np.sum(G.AI[c]/G.ell_ex[c])/np.sum(G.AI[c]), np.sum(G.AI[c]*fitA.q[c])/np.sum(G.AI[c]))
    info["time"] = time.time()-t0
    return args, rows, info


def jobs_of(which):
    if which == "run":
        return [(R, Re, k, 10.0, sp, ([n for n in ROWS if n in EXF] if sp == "exact" else [n for n in ROWS if n not in EXF]), True) for R, Re in PAIRS[::-1] for sp in ["measured", "exact"] for k in range(8)] + [(R, Re, k, 10.0, sp, [n for n in ROWS if n not in EXF], True) for R, Re in PAIRS[::-1] for sp in SPEEDS[1:] for k in range(8)]
    if which == "h14":
        return [(5, 100, k, 14.0, "measured", ["solver", "step"], True) for k in range(8)]
    out = []   # no mirrored cells across the axis
    for R, Re in PAIRS[::-1]:
        for k in range(8):
            out += [(R, Re, k, 10.0, "measured", ["step"], False), (R, Re, k, 10.0, "exact", ["exact flux, modeled values"], False)]
    return out


def rest_of(which):
    """unfinished R=20 cases of "run", profile conduction split off so one job stays short"""
    out = [a for a in jobs_of("run") if not os.path.exists(job_file("run", a))]
    if which == "rest": return [a[:5]+([n for n in a[5] if n != "step, profile conduction"],)+a[6:] for a in out]
    return [a[:5]+(["step, profile conduction"],)+a[6:] for a in out]


def job_file(which, a):
    return HERE+"/raw_%s/%s_%d_%d_%s.pkl" % (GRID, which, a[0], a[2], a[4])


def one_job(x):
    which, a = x
    R, Re, k, H, sp, names, mirror = a
    out = job((R, Re, k, H, [] if sp == "exact" else [sp], names, mirror))
    fn = job_file(which, a); pickle.dump(out, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)


def run(which, budget):
    """submit unfinished jobs for budget seconds, then wait; call again until none are left"""
    import faulthandler; faulthandler.dump_traceback_later(150, exit=True)
    t = time.time(); os.makedirs(HERE+"/raw_%s" % GRID, exist_ok=True); print("start", time.strftime("%X"), file=sys.stderr, flush=True)
    todo = [a for a in (rest_of(which) if which.startswith("rest") else jobs_of(which)) if not os.path.exists(job_file(which, a))]
    with Pool(8) as p:
        act = []; k = 0
        while True:
            act = [r for r in act if not r.ready() or r.get()]
            while k < len(todo) and len(act) < 8 and time.time()-t < budget:
                act.append(p.apply_async(one_job, ((which, todo[k]),))); k += 1
            if not act: break
            time.sleep(0.2)
    print(which, "done this call", k, "left", len(todo)-k, "time %.0f s" % (time.time()-t), flush=True)


# ---------------- flat control (check 6): planes of oblique, plate and stagnation flow ----------------
AN = (10, 22, 37, 52, 67, 80); FLATR = 0.66


def flat_geom(flow, A, k):
    a = np.radians(A); off = (k+0.5)/4*(abs(np.sin(a))+abs(np.cos(a)))+o.DELTA
    fl, G = o.setup(flow, FLATR, A, off)
    G.ring = False; G.wl = G.w.copy(); G.kappa = 0.0; G.D, G.nu = fl.D, fl.nu
    G.n3 = np.tile(np.r_[G.n, 0.0], (G.nc, 1)); G.xI3 = np.c_[G.xI, np.zeros(G.nc)]; G.x3 = np.c_[G.xc, np.zeros(G.nc)]; G.f3 = np.c_[G.fc, np.zeros(G.nf)]
    G.phiex = G.fluxes(fl)
    g = (np.arange(16)+.5)/16-.5; X, Y = np.meshgrid(g, g, indexing='ij'); P = np.stack([X.ravel(), Y.ravel()], 1)
    thex = fl.theta(G.xb@G.t, (G.xb-G.P0)@G.n); cc = np.where(G.gas)[0]
    for q in np.array_split(cc, max(1, len(cc)//400)):
        x = G.xc[q][:, None, :]+P[None]; h = (x-G.P0)@G.n; w = h > 0; v = fl.theta(x@G.t, np.maximum(h, 0))*w; n = w.sum(1); thex[q] = np.where(n > 8, v.sum(1)/np.maximum(n, 1), thex[q])
    G.thex = thex
    E = Energy(G, G.D); F = m.Faces(G, fl, E); G.thx = np.zeros(G.nf); G.thx[E.f] = F.thex
    ci = np.where(G.inter)[0]; G.arcflux = np.zeros(G.nc); G.arcflux[ci] = fl.exact_seg(G.seg[ci, 0], G.seg[ci, 1])
    G.ell_ex = fl.ell(G.sI)*np.ones(G.nc)
    sm = G.mid@G.t
    G.winf = [(n, (sm >= lo) & (sm <= hi)) for n, lo, hi in o.WIN[flow]]; G.wins = [(n, (G.sc >= lo) & (G.sc <= hi)) for n, lo, hi in o.WIN[flow]]
    down = G.sc > G.s1
    if flow == "S": down |= G.sc < G.s0
    down &= G.ec < G.H
    return fl, G, E, down


def flat_job(args):
    flow, A, k = args; fl, G, E, down = flat_geom(flow, A, k); info = {}
    ns = NS(G, G.nu, fl.p(G.sc, G.ec), down)
    vex = o.face_vel(G, G.phiex, 1.0); vel, flag = ns.solve(o.face_vel(G, G.phiex, 0.25), vex); phi0 = vel*G.w
    v2, ok2, _ = o.NS(G, fl).solve(G, o.face_vel(G, G.phiex, 0.25), vex, order=3)
    info["vs_oblique"] = np.abs(vel-v2).max() if ok2 and not flag else np.nan
    if flag: info["nsflag"] = [(flow, A, k, flag)]
    info["netflux"] = np.abs(m.cell_div(G, phi0))[G.reg].max()
    cls = cls_of(G); S0 = s0_faces(G, E, cls)
    fitA = fit_flat(G, fl, vel); LA = Layer(G, fitA); fitX = fit_flat(G, fl, vex); LX = Layer(G, fitX)
    res = make_rows(G, E, G.D, phi0, fitA, G.phiex, fitX, LA, LX, ROWS, S0, None, info)
    rows = [(flow, A, k)+x for x in evaluate(G, G.D, res)]
    return args, rows, info


def flat():
    t = time.time(); J = [(f, A, k) for f in ("P", "S") for A in AN for k in range(4)]
    with Pool(8) as p: out = p.map(flat_job, J, chunksize=1)
    pickle.dump(out, open(HERE+"/raw_flat.pkl", "wb"))
    R = [x for _, r, _ in out for x in r]
    ref_ = {}; w = None; ci = 3
    for line in open(GS+"/thick/results.txt"):
        if line.startswith(("P:", "S-front:", "S-side:")): w = line.split(":")[0]; continue
        if w and "|" in line:
            lab = line[:27].strip(); left = line[27:].split("|")[0]
            import re
            v = [float(z) for z in re.findall(r"(-?\d+\.\d) \(", left)]; ref_[(w, lab)] = v[ci]
    same = {"solver": "solver (step off)", "step": "step", "step, exact face values": "step, exact values", "exact flux, modeled values": "exact flux, modeled values",
            "exact flux, exact values": "exact flux, exact values", "exact flux, WENO": "exact flux, WENO", "step, profile conduction": "step, profile conduction"}
    lines = ["Flat control, dx/ell=0.66: flux error %% angle mean (this code | thick.py); scalar error %%; not converged"]
    for wn in ("P", "S-front", "S-side"):
        for lab in ROWS:
            s = [x for x in R if x[3] == lab and x[4] == wn]
            v = np.mean([np.mean([100*x[5] for x in s if x[1] == A]) for A in AN]); sc = np.mean([100*x[6] for x in s])
            tv = ref_.get((wn, same.get(lab, "-")), np.nan)
            lines.append("%-8s %-28s %7.2f | %6.1f  diff %6.2f  scalar %6.2f  notconv %d" % (wn, lab, v, tv, v-tv, sc, sum(not x[7] for x in s)))
    I = [i for _, _, i in out]
    lines.append("my NS against oblique.NS, max velocity difference %.1e; NS fallbacks %s" % (np.nanmax([i["vs_oblique"] for i in I]), [f for i in I for f in i.get("nsflag", [])]))
    lines.append("max net flux of a region cell %.1e; correction changes net flux by %.1e; dry faces %.1e; %.0f s" % (max(i["netflux"] for i in I), max(i["divchg"] for i in I), max(i["dry"] for i in I), time.time()-t))
    open(HERE+"/flat.txt", "w").write("\n".join(lines)+"\n"); print("\n".join(lines))


# ---------------- checks 2, 3, 5 ----------------
def check_job(args):
    R, Re, k = args; out = {}
    G = sphere_geom(R, k, 10.0, Re); rf = reference(Re); sphere_fields(G, rf); D = G.D; xs = G.xs
    Lx = G.nx; vol = Lx*G.ny**2/2.0-2.0*R**3/3.0
    out["V"] = G.V.sum()/vol-1; out["AI"] = G.AI.sum()/(2*R*R)-1
    c90 = G.inter & (np.degrees(G.thc) < 90); aa = G.arcarea[c90].sum(); out["AI90"] = G.AI[c90].sum()/aa-1
    out["arc"] = G.arcflux.sum()/(D*R*rf.qint(0.0, np.pi))-1
    cells = G.gas; out["div"] = np.abs(m.cell_div(G, G.phiex))[cells & (G.dist < G.H+2)].max(); out["lostface"] = G.lostface
    out["nliq_arc"] = G.arcflux[~G.inter].sum()/G.arcflux.sum()
    E = Energy(G, D); fl = SimpleNamespace(D=D); Z = np.zeros(len(E.f)); no = np.zeros(len(E.f), bool)
    phi, flag = coarse_flow(G, "exactb"); out["netflux_b1"] = np.abs(m.cell_div(G, phi))[G.reg].max(); out["flag_b1"] = flag
    qex = np.where(np.isfinite(G.ell_ex), 1.0/G.ell_ex, 0.0); de = deff_of(G, qex)
    smp = samples(G); ft = fit_sphere(G, vel_of(G, phi), smp); deF = deff_of(G, ft.q)
    res = {}
    for lab, ph, d in (("b1", phi, de), ("exact", G.phiex, de), ("b1fit", phi, deF), ("exactfit", G.phiex, deF)):
        th, ok = m.solve(E, G, fl, ph, d, no, Z, Z)[:2]; res[lab] = (th, d, ok)
    out["b1rows"] = evaluate(G, D, res)
    # still sphere
    r0 = reference(0); sphere_fields(G, r0); E = Energy(G, D)
    d0 = np.where(G.inter, np.maximum(G.dg, 1e-12), 1.0)
    th, ok = m.solve(E, G, fl, np.zeros(G.nf), d0, no, Z, Z)[:2]; c = np.where(G.inter)[0]
    out["Sh0"] = np.sum(D*th[c]/d0[c]*G.AI[c])/(R*D); out["Sh0_ok"] = ok
    return args, out


def checks():
    t = time.time(); J = [(R, Re, k) for R, Re in PAIRS for k in range(8)]
    with Pool(8) as p: res = dict(p.map(check_job, J, chunksize=1))
    pickle.dump(res, open(HERE+"/raw_checks_%s.pkl" % GRID, "wb"))
    L = []
    for R, Re in PAIRS:
        v = [res[(R, Re, k)] for k in range(8)]; rf = reference(Re)
        L.append("R=%d Re=%d: reference Sh %.4f, separation %.2f deg" % (R, Re, rf.Sh, np.degrees(rf.th_sep)))
        L.append("  check 2: V rel %.1e | arc flux rel %.1e | AI rel by position %s (mean %.2f %%, max %.2f %%) | AI front 0-90 rel %% %s | exact div %.1e | lost face length %.1e | arc flux in non-interfacial cells %.1e" % (
            max(abs(x["V"]) for x in v), max(abs(x["arc"]) for x in v), " ".join("%.2f" % (100*x["AI"]) for x in v), 100*np.mean([x["AI"] for x in v]), 100*max(abs(x["AI"]) for x in v),
            " ".join("%.2f" % (100*x["AI90"]) for x in v), max(x["div"] for x in v), max(x["lostface"] for x in v), max(x["nliq_arc"] for x in v)))
        L.append("  check 3: max net flux (b=1) %.1e, fallbacks %s" % (max(x["netflux_b1"] for x in v), [x["flag_b1"] for x in v if x["flag_b1"]]))
        for lab_a, lab_b, t_ in (("b1", "exact", "exact ell"), ("b1fit", "exactfit", "fitted ell of the b=1 flow")):
            line = "    plane flux error %%, b=1 coarse flow | exact flux WENO (%s): " % t_
            for wn, _, _ in WINS:
                a = [100*y[2] for x in v for y in x["b1rows"] if y[0] == lab_a and y[1] == wn]; b = [100*y[2] for x in v for y in x["b1rows"] if y[0] == lab_b and y[1] == wn]
                line += " %s %.2f | %.2f (diff max %.2f);" % (wn, np.mean(a), np.mean(b), max(abs(np.subtract(a, b))))
            L.append(line)
        sh = [x["Sh0"] for x in v]
        L.append("  check 5: still sphere Sh %.4f (mean), range %.4f..%.4f, against 2: %.2f %% ; converged %d of 8" % (np.mean(sh), min(sh), max(sh), 100*(np.mean(sh)/2-1), sum(x["Sh0_ok"] for x in v)))
    L.append("%.0f s" % (time.time()-t))
    open(HERE+"/checks_%s.txt" % GRID, "w").write("\n".join(L)+"\n"); print("\n".join(L))


if __name__ == "__main__":
    what = sys.argv[1]
    if what in ("run", "h14", "sens", "rest", "restp"): run(what, float(sys.argv[2]))
    if what == "flat": flat()
    if what == "checks": checks()
