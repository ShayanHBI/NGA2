"""Modeled convected fluxes next to the interface (SPEC.md; theory design/modeled_face_flux.tex). Usage: python modflux.py [checks|run|report|all]"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import time, csv, pickle
from collections import deque
from multiprocessing import Pool
import numpy as np
from scipy.special import erf, gammainc, gamma
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE+"/../oblique"); sys.path.insert(0, HERE)
import oblique as o
from oblique import G_lev, sw, Pr

STORED = "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/gas_supply/oblique/"
CACHE = HERE+"/nscache"
NPROC = 8
C = gamma(4/3)**3
Th = lambda x: gammainc(1/3, C*np.maximum(x, 0.0)**3)
Ith = lambda x: np.where(x > 0, x*G_lev(np.where(x > 0, x, 1.0)), 0.0)
ANG, RR, BB = o.ANG, o.RR, o.BB
HH = (2.0, 4.0); HVAR = [(1.5, 3.0), (2.5, 5.0), (2.0, 6.0)]
RS = 2.5   # half width of the node average along the surface

# case: (flux, correction, us/ell source, value, face set)
CASES = {"V0": ("exact", None, None, "weno", None), "V1": ("exact", None, "true", "mod", "I"), "V2": ("exact", None, "true", "mod", "I+1"),
         "M0": ("slow", None, None, "weno", None), "M1": ("slow", "a", "true", "ex", "I+1"),
         "B1": ("slow", "a", "true", "mod", "I+1"), "B2": ("slow", "b", "true", "mod", "I+1"),
         "B3": ("slow", "a", "fit", "mod", "I+1"), "B4": ("slow", "b", "fit", "mod", "I+1"), "B4I": ("slow", "b", "fit", "mod", "I"),
         "N1": ("slow", None, "true", "mod", "I+1"), "B4r": ("slow", "b", "fitreg", "mod", "I+1")}
# B4r is not in the spec: B4 with the node average restricted to the interfacial cells of the region


def jobs_all():
    return [(fl, r, A, k) for fl in ("S", "P") for r in RR for A in ANG for k in range(len(o.offsets(A)))]


# ---------------- solver velocity (cached) ----------------
def ns_vel(G, fl, key, b):
    fn = CACHE+"/%s_%g_%d_%d_%g.npz" % (key+(b,))
    if os.path.exists(fn):
        z = np.load(fn); return z["vel"], str(z["flag"]), float(z["div"])
    phiex = G.fluxes(fl); vex = o.face_vel(G, phiex, 1.0); ns = o.NS(G, fl); vfix = o.face_vel(G, phiex, b)
    vel, ok, it = ns.solve(G, vfix, vex, order=3); flag = ""
    if not ok:
        vel, ok1, it1 = ns.solve(G, vfix, vex, order=1); flag = "U1" if ok1 else "U1X"
    div = np.abs(cell_div(G, vel*G.w)[G.reg]).max()
    np.savez(fn+".tmp.npz", vel=vel, flag=flag, div=div); os.replace(fn+".tmp.npz", fn)
    return vel, flag, div


def cell_div(G, phi):
    d = np.zeros(G.nc); ok = G.L >= 0; np.add.at(d, G.L[ok], phi[ok]); ok = G.R >= 0; np.add.at(d, G.R[ok], -phi[ok])
    return d


# ---------------- nodes and stream function ----------------
class Nodes:
    def __init__(N, G):
        nx, ny = G.nx, G.ny; nid = np.arange((nx+1)*(ny+1)).reshape(nx+1, ny+1); N.n = nid.size
        lo = G.xc[0]-0.5
        I, J = np.meshgrid(np.arange(nx+1), np.arange(ny+1), indexing="ij")
        N.x = np.stack([lo[0]+I, lo[1]+J], -1).reshape(N.n, 2)
        e = (N.x-G.P0)@G.n; N.eta = np.where(np.abs(e) < 1e-11, 0.0, e); N.s = N.x@G.t
        # end nodes of every face, positive direction, and the sign flux = sg*(psi1-psi0)
        N.n0 = np.concatenate([nid[:, :-1].ravel(), nid[:-1, :].ravel()])
        N.n1 = np.concatenate([nid[:, 1:].ravel(), nid[1:, :].ravel()])
        N.sg = np.where(G.d == 0, 1.0, -1.0)
        reg = G.reg
        N.edge = ((G.L >= 0) & reg[np.maximum(G.L, 0)]) | ((G.R >= 0) & reg[np.maximum(G.R, 0)])

    def flux(N, d):  # face fluxes of a nodal field
        return N.sg*(d[N.n1]-d[N.n0])

    def psi_solver(N, phi):
        """Sum of the face fluxes along mesh edges of region cells, from one node in the liquid."""
        ed = np.where(N.edge)[0]
        adj = [[] for _ in range(N.n)]
        for f, a, b, v in zip(ed, N.n0[ed], N.n1[ed], (N.sg*phi)[ed]):
            adj[a].append((b, v)); adj[b].append((a, -v))
        psi = np.zeros(N.n); seen = np.zeros(N.n, bool)
        used = np.unique(np.concatenate([N.n0[ed], N.n1[ed]]))
        start = used[np.argmin(N.eta[used])]; assert N.eta[start] <= 0
        seen[start] = True; q = deque([start])
        while q:
            a = q.popleft()
            for b, v in adj[a]:
                if not seen[b]: seen[b] = True; psi[b] = psi[a]+v; q.append(b)
        res = np.abs(N.sg[ed]*(psi[N.n1[ed]]-psi[N.n0[ed]])-phi[ed]).max()
        liq = used[N.eta[used] <= 0]
        N.seen = seen
        assert seen[used].all()
        return psi, res, np.abs(psi[liq]).max()


# ---------------- data of the interfacial cells ----------------
def cell_data(G, fl, src, fit, prof=False):
    """Per interfacial cell c: index, s(xI), us, L, ell, 1/lu, ui.t (us is relative to ui for the fit).
    prof: only cells with a finite thickness (for ell, lu of the face values); else every fitted cell (node average)."""
    c = np.where(G.inter)[0]; sI = G.sI[c]
    if src == "true":
        us, L = fl.outer(sI); ell = fl.ell(sI)*np.ones_like(sI); lu = fl.lam(sI)/(1.2326 if fl.name == "S" else 0.332)*np.ones_like(sI)
        return c, sI, us, L, ell, 1/lu, np.zeros_like(sI)
    us_, La_, good, ui = fit
    us, La = us_[c], La_[c]; Lp = np.maximum(La, 0)
    inv = 0.5707*Pr**0.3945*np.sqrt(Lp/fl.nu); invu = 1.2326*np.sqrt(Lp/fl.nu)
    if fl.name == "P":
        sq = np.sqrt(np.abs(us)/(fl.nu*np.maximum(sI, 0.05)))
        inv = np.maximum(inv, 0.332*Pr**(1/3)*sq); invu = np.maximum(invu, 0.332*sq)
    m = good[c]
    if prof: m = m & (inv > 0) & (invu > 0)
    if src == "fitreg": m = m & G.reg[c]
    ell = 1/np.where(inv > 0, inv, 1.0)
    return c[m], sI[m], us[m], La[m], ell[m], invu[m], (ui[c]@G.t)[m]


def weights(s, sI):
    return np.maximum(0.0, 1-np.abs(s[:, None]-sI[None, :])/RS)


def nodal_correction(G, N, kind, src, cd, psi, h1, h2):
    """w(eta)*(psi_mod-psi_sol) for kind a, w(eta)*dU for kind b, at the nodes in the gas."""
    c, sI, us, L, ell, invu, uit = cd
    d = np.zeros(N.n); m = np.where(N.seen & (N.eta > 0) & (N.eta < h2))[0]
    eta = N.eta[m]; W = weights(N.s[m], sI); sW = W.sum(1); lone = sW <= 0
    if lone.any():  # no fitted cell within 2.5: nearest one
        j = np.argmin(np.abs(N.s[m][lone][:, None]-sI[None, :]), 1); W[np.where(lone)[0], j] = 1.0; sW = W.sum(1)
    sp = N.s[m][:, None]-sI[None, :]
    if kind == "a" and src != "true": us = us+uit
    amp = us[None, :]+L[None, :]*sp
    x = eta[:, None]*invu[None, :]
    integ = np.where(x > 0, eta[:, None]*G_lev(np.where(x > 0, x, 1.0)), 0.0)  # zero profile if 1/lu = 0, as in oblique.model
    if kind == "b":
        br = integ-(eta*erf(eta/2)+2/np.sqrt(np.pi)*(np.exp(-eta**2/4)-1))[:, None]
        val = (W*amp*np.maximum(0.0, br)).sum(1)/sW
    else:
        val = (W*amp*integ).sum(1)/sW-psi[m]
    ramp = np.where(eta <= h1, 1.0, 0.5*(1+np.cos(np.pi*np.clip((eta-h1)/(h2-h1), 0, 1))))
    d[m] = ramp*val
    return d, int(lone.sum())


def cell_profile(G, cd):
    """ell, lu on all cells: own value in an interfacial cell, else the weighted average along the surface."""
    c, sI, us, L, ell, invu, _ = cd
    lu = 1/invu
    s = np.where(G.inter, G.sI, G.sc)
    W = weights(s, sI); sW = W.sum(1); far = sW <= 0
    near = np.argmin(np.abs(s[:, None]-sI[None, :]), 1)
    out = []
    for v in (ell, lu):
        a = np.where(far, v[near], (W@v)/np.where(far, 1.0, sW)); a[c] = v; out.append(a)
    return out


# ---------------- face values ----------------
class Faces:
    def __init__(F, G, fl, E):
        f = E.f; t = G.B_[f]-G.A_[f]
        gx, F.gw = np.polynomial.legendre.leggauss(10)
        P = G.A_[f][:, None, :]+t[:, None, :]*(0.5*(1+gx))[None, :, None]
        F.e = np.maximum((P-G.P0)@G.n, 0.0)
        # exact flux-weighted theta of the face
        gx2, gw2 = np.polynomial.legendre.leggauss(12)
        P = G.A_[f][:, None, :]+t[:, None, :]*(0.5*(1+gx2))[None, :, None]
        s = P@G.t; e = np.maximum((P-G.P0)@G.n, 0.0); us, un = fl.vel(s, e)
        v = np.where(G.d[f][:, None] == 0, us*G.t[0]+un*G.n[0], us*G.t[1]+un*G.n[1])
        m = (v*gw2).sum(1)*0.5*G.w[f]; q = (v*fl.theta(s, e)*gw2).sum(1)*0.5*G.w[f]
        mid = 0.5*(G.A_[f]+G.B_[f]); tc = fl.theta(mid@G.t, np.maximum((mid-G.P0)@G.n, 0.0))
        small = np.abs(m) < 1e-12
        F.thex = np.where(small, tc, q/np.where(small, 1.0, m))
        # face sets
        near = np.unique(np.concatenate([E.b[G.inter[E.a]], E.a[G.inter[E.b]]])); l1 = np.zeros(G.nc, bool); l1[near] = True
        F.set = {"I": E.fint, "I+1": E.fint | l1[E.a] | l1[E.b]}

    def ratio(F, G, U, ell, lu):
        """<Theta>_f/<Theta>_U with ell, lu of the upwind cell U."""
        l, u = ell[U], lu[U]
        p = Th(F.e/u[:, None]); q = Th(F.e/l[:, None])
        num = (p*q*F.gw).sum(1); den = (p*F.gw).sum(1)
        thf = num/np.where(den > 0, den, 1.0)
        ec = G.ec[U]
        pure = l*(Ith((ec+0.5)/l)-Ith(np.maximum(ec-0.5, 0)/l))
        inter = G_lev(2*np.maximum(G.dg[U], 1e-12)/l)
        cm = np.where(G.inter[U], inter, pure)
        return thf/cm


# ---------------- steady energy balance with modeled faces (Energy.solve of oblique, weno) ----------------
def solve(E, G, fl, phi, deff, mask, cov, cst):
    """mask: faces (of E.f) without WENO; there theta_f = cov*theta_U and the convected flux has the constant part cst (a to b)."""
    a, b, n, ntot = E.a, E.b, E.n, E.ntot; idx = E.idx
    ph = phi[E.f]; K = E.Gc
    pos = ph > 0
    U = np.where(pos, a, b); D = np.where(pos, b, a); UU = np.where(pos, E.am, E.bp)
    donor = ~G.gas[UU]
    UU = np.where(donor, U, UU)
    iU, iD, iUU, ia, ib = idx[U], idx[D], idx[UU], idx[a], idx[b]
    ma, mb = ia < n, ib < n
    ci = E.icell; diag = np.zeros(n); diag[idx[ci]] = fl.D*G.AI[ci]/deff[ci]
    rows = np.concatenate([ia[ma], ia[ma], ib[mb], ib[mb]]); cols = np.concatenate([ia[ma], ib[ma], ib[mb], ia[mb]])
    vals = np.concatenate([K[ma], -K[ma], K[mb], -K[mb]])
    rows = np.concatenate([rows, np.arange(n)]); cols = np.concatenate([cols, np.arange(n)]); vals = np.concatenate([vals, diag])
    crow = np.concatenate([ia[ma]]*3+[ib[mb]]*3)
    ccol = np.concatenate([iU[ma], iD[ma], iUU[ma], iU[mb], iD[mb], iUU[mb]])
    cvec = np.bincount(ia[ma], cst[ma], minlength=n)-np.bincount(ib[mb], cst[mb], minlength=n)
    allcell = np.concatenate([E.cells, E.kn])
    q = E.thex[allcell].copy(); known = q[n:].copy()
    dense = n <= 500
    flat0 = rows*ntot+cols; cflat = crow*ntot+ccol
    if dense: A0 = np.bincount(flat0, vals, minlength=n*ntot)
    weno = lambda q: sw((np.abs(q[iUU]-q[iU])+1e-15)/(np.abs(q[iU]-q[iD])+1e-15))

    def coeffs(vw):
        cU = np.where(donor, 1.0, 0.5*(1+2*vw)); cD = np.where(donor, 0.0, 0.5*(1-vw)); cUU = np.where(donor, 0.0, -0.5*vw)
        return np.where(mask, cov, cU), np.where(mask, 0.0, cD), np.where(mask, 0.0, cUU)

    def linear(vw):
        cU, cD, cUU = coeffs(vw); pU, pD, pF = ph*cU, ph*cD, ph*cUU
        cval = np.concatenate([pU[ma], pD[ma], pF[ma], -pU[mb], -pD[mb], -pF[mb]])
        if dense:
            M = (A0+np.bincount(cflat, cval, minlength=n*ntot)).reshape(n, ntot)
            return np.linalg.solve(M[:, :n], -M[:, n:]@known-cvec)
        M = coo_matrix((np.concatenate([vals, cval]), (np.concatenate([rows, crow]), np.concatenate([cols, ccol]))), shape=(n, ntot)).tocsr()
        return splu(M[:, :n].tocsc()).solve(-(M[:, n:]@known)-cvec)

    jump_of = lambda x: np.where(donor | mask, 0.0, x[iU]-0.5*x[iD]-0.5*x[iUU])
    full = q.copy(); conv = False; err = 0.0
    for start, bmax, itm in ((0.5, 1.0, 600), (0.2, 0.3, 1000), (0.05, 0.1, 1500), (0.02, 0.03, 3000), (0.3, 0.6, 3000), (0.01, 1.0, 3000)):
        vw = weno(q); beta = np.full_like(vw, start); old = np.zeros_like(vw)
        for _ in range(itm):
            p = linear(vw)
            full[:n] = p
            f = weno(full)-vw
            err = np.abs(f*jump_of(full)).max()
            if err < 1e-8:
                conv = True; break
            beta = np.where(f*old < 0, 0.5*beta, np.where(f*old > 0, np.minimum(1.15*beta, bmax), beta)); beta = np.maximum(beta, 1e-4)
            used = vw; vw = vw+beta*f; old = f
        if conv: break
        vw = used
    cU, cD, cUU = coeffs(vw)
    full[:n] = p
    th = E.thex.copy(); th[E.cells] = p
    thf = cU*full[iU]+cD*full[iD]+cUU*full[iUU]
    flux = ph*thf+cst+K*(full[ia]-full[ib])
    bnd = -np.sum(flux[ma & ~mb])+np.sum(flux[mb & ~ma])
    pl = np.sum(diag*p)
    return th, conv, err, abs(pl-bnd)/max(abs(pl), 1e-300), thf


def layer_speeds(G, vel, vex, lo, hi):
    """Tangential cell speed over exact: interfacial cells, pure layers 1, 2, 3 of the window (as oblique.layers)."""
    pure = G.pure.reshape(G.nx, G.ny); inter = G.inter.reshape(G.nx, G.ny)
    def near(m):
        out = np.zeros_like(m)
        out[1:] |= m[:-1]; out[:-1] |= m[1:]; out[:, 1:] |= m[:, :-1]; out[:, :-1] |= m[:, 1:]
        return out
    l1 = pure & near(inter); l2 = pure & ~l1 & near(l1); l3 = pure & ~l1 & ~l2 & near(l2)
    def ut(v):
        vx = v[:G.nfx].reshape(G.nx+1, G.ny); vy = v[G.nfx:].reshape(G.nx, G.ny+1)
        return (0.5*(vx[1:]+vx[:-1])*G.t[0]+0.5*(vy[:, 1:]+vy[:, :-1])*G.t[1]).ravel()
    a, b = ut(vel), ut(vex); win = G.reg & (G.sc >= lo) & (G.sc <= hi); out = []
    for m in (inter.ravel(), l1.ravel(), l2.ravel(), l3.ravel()):
        m = m & win
        out.append((np.sum(np.sign(b[m])*a[m]), np.sum(np.abs(b[m]))))
    return out


# ---------------- one geometry ----------------
def job(args):
    key, names, bs, hs, want = args; flow, r, A, k = key
    fl, G = o.setup(flow, r, A, o.offsets(A)[k])
    E = o.Energy(G, fl); N = Nodes(G); F = Faces(G, fl, E)
    phiex = G.fluxes(fl); vex = o.face_vel(G, phiex, 1.0)
    de = o.deffs(G, fl)["Leveque"]
    rows = []; lay = []
    inf = {"path": 0.0, "liqpsi": 0.0, "divchg": 0.0, "dry": 0.0, "nsdiv": 0.0, "psiex": 0.0, "cons": 0.0, "fitbad": 0, "fitn": 0, "thexout": 0, "thexn": 0, "rmax": 0.0, "noLu": 0, "noLun": 0, "lone": 0}
    wet = G.w > 0
    regface = N.edge
    if "path" in want:
        psi, res, liq = N.psi_solver(vex*G.w)
        used = N.seen
        inf["psiex"] = np.abs(psi-fl.psi(N.s, np.maximum(N.eta, 0.0)))[used & (N.eta > 0)].max()
    cdt = cell_data(G, fl, "true", None)
    proft = cell_profile(G, cdt)
    blist = [None]+list(bs)
    for b in blist:
        group = [c for c in names if (CASES[c][0] == "exact") == (b is None)]
        if not group: continue
        if b is None:
            vel, flag = vex, ""; phi0 = vex*G.w
        else:
            vel, flag, div = ns_vel(G, fl, key, b); phi0 = vel*G.w
            inf["nsdiv"] = max(inf["nsdiv"], div)
        psi = None; fit = None; cdf = {}; corr = {}; speeds = set()
        if b is not None:
            psi, res, liq = N.psi_solver(phi0)
            inf["path"] = max(inf["path"], res); inf["liqpsi"] = max(inf["liqpsi"], liq)
            fit = o.lr_fit(G, vel, np.where(G.inter)[0])
            cr = E.icell; inf["fitbad"] += int((~fit[2][cr]).sum()); inf["fitn"] += len(cr)
        for name in group:
            flux_, kind, src, value, fset = CASES[name]
            hlist = hs if name in ("B1", "B4") else [HH]
            for h1, h2 in hlist:
                if src in ("fit", "fitreg") and src not in cdf:
                    cd = cell_data(G, fl, src, fit); cp = cell_data(G, fl, src, fit, prof=True)
                    cdf[src] = (cd, cell_profile(G, cp), o.deffs(G, fl, fit)["Leveque"])
                    if src == "fit":
                        reg_ = G.reg[cd[0]]; inf["noLu"] += int((cd[5][reg_] <= 0).sum()); inf["noLun"] += int(reg_.sum())
                if src in ("fit", "fitreg"): cd, (ell, lu), dd = cdf[src]
                else: cd, (ell, lu), dd = cdt, proft, de
                if kind is None:
                    phi = phi0
                else:
                    ck = (kind, src, h1, h2)
                    if ck not in corr:
                        dn_, lone = nodal_correction(G, N, kind, src, cd, psi, h1, h2); dphi = N.flux(dn_); inf["lone"] += lone
                        inf["dry"] = max(inf["dry"], np.abs(dphi[regface & ~wet]).max(initial=0.0))
                        dphi = np.where(wet, dphi, 0.0)
                        inf["divchg"] = max(inf["divchg"], np.abs(cell_div(G, phi0+dphi)-cell_div(G, phi0))[G.reg].max())
                        corr[ck] = phi0+dphi
                    phi = corr[ck]
                nf = len(E.f); mask = np.zeros(nf, bool); cov = np.zeros(nf); cst = np.zeros(nf)
                ph = phi[E.f]
                if value == "mod":
                    mask = F.set[fset]
                    U = np.where(ph > 0, E.a, E.b)
                    cov = np.where(mask, F.ratio(G, U, ell, lu), 0.0)
                    inf["rmax"] = max(inf["rmax"], cov.max())
                elif value == "ex":
                    mask = F.set[fset]
                    cst = np.where(mask, ph*F.thex, 0.0)
                    inf["thexn"] += int(mask.sum()); inf["thexout"] += int((mask & ((F.thex < -1e-9) | (F.thex > 1+1e-9))).sum())
                th, conv, err, cons, thf = solve(E, G, fl, phi, dd, mask, cov, cst)
                inf["cons"] = max(inf["cons"], cons)
                tc = th[E.cells]
                fmax = float(thf[mask].max()) if (value == "mod" and mask.any()) else np.nan
                for (wn, lo, hi) in o.WIN[flow]:
                    rows.append((flow, wn, r, A, k, name, b, h1, h2, E.plane(G, fl, th, dd, lo, hi), float(tc.min()), float(tc.max()), fmax,
                                 flag+("" if conv else "E")))
                sk = (kind, src, h1, h2) if kind else ("none",)
                if "speed" in want and b is not None and sk not in speeds:
                    speeds.add(sk)
                    v = np.where(wet, phi/np.where(wet, G.w, 1.0), 0.0)
                    lab = {("none",): "M0", ("a", "true"): "B1", ("b", "true"): "B2", ("a", "fit"): "B3", ("b", "fit"): "B4", ("b", "fitreg"): "B4r"}[sk[:2] if kind else sk]
                    for (wn, lo, hi) in o.WIN[flow]:
                        lay.append((wn, r, A, b, lab, h1, h2, layer_speeds(G, v, vex, lo, hi)))
    inf["nsflag"] = []
    for b in bs:
        fn = CACHE+"/%s_%g_%d_%d_%g.npz" % (key+(b,))
        if os.path.exists(fn):
            fg = str(np.load(fn)["flag"])
            if fg: inf["nsflag"].append(key+(b, fg))
    return rows, lay, inf


def run_jobs(names, bs, hs, want, jobs=None):
    jobs = jobs_all() if jobs is None else jobs
    with Pool(NPROC) as p: res = p.map(job, [(j, names, bs, hs, want) for j in jobs], chunksize=1)
    rows = [x for q in res for x in q[0]]; lay = [x for q in res for x in q[1]]
    inf = {}
    for _, _, i in res:
        for k, v in i.items():
            if k in ("fitbad", "fitn", "thexout", "thexn", "noLu", "noLun", "lone"): inf[k] = inf.get(k, 0)+v
            elif k == "nsflag": inf[k] = inf.get(k, [])+v
            else: inf[k] = max(inf.get(k, 0.0), v)
    return rows, lay, inf


# ---------------- tables ----------------
def means(rows):
    acc = {}; flg = {}
    for x in rows:
        key = (x[1], x[2], x[3], x[5], x[6], x[7], x[8]); acc.setdefault(key, []).append(100*x[9])
        if x[13]: flg[key] = x[13]
    return acc, {k: np.mean(v) for k, v in acc.items()}, flg


WINS = ["S-front", "S-side", "P"]


def stored_rows():
    out = {}; sec = None
    for line in open(STORED+"results.txt"):
        if line.startswith("== window"):
            p = line.split(); sec = (p[2].strip(","), float(p[3].strip(",")[2:]), p[5].strip(",")) if "conv weno" in line else None
            continue
        if line.startswith("=="): sec = None; continue
        if sec and sec[2] == "Leveque":
            for tag, case, b in (("exact velocity, no exch.", "V0", None), ("slow b=0, no exch.", "M0", 0.0), ("slow b=0.25, no exch.", "M0", 0.25)):
                if line.startswith(tag):
                    out[(sec[0], sec[1], case, b)] = [float(t.strip("*")) for t in line[28:].split()[:len(ANG)] if t != "*"]
    return out


# ---------------- step 1: checks ----------------
def checks():
    out = []
    def pr(*a):
        s = " ".join(str(x) for x in a); out.append(s); print(s, flush=True)
    t0 = time.time()
    os.makedirs(CACHE, exist_ok=True)
    rows, lay, inf = run_jobs(["V0", "M0", "M1", "B1", "B2", "B3", "B4", "B4r"], BB, [HH]+HVAR, ("path",))
    pr("solver fluxes: max |div| over region cells (from the NS cache) = %.2e" % inf["nsdiv"])
    pr("stream function: max |psi difference - face flux| over all edges of region cells (path independence) = %.2e; max |psi| at liquid nodes = %.2e" % (inf["path"], inf["liqpsi"]))
    pr("stream function of the exact fluxes against fl.psi at gas nodes of region cells: max = %.2e" % inf["psiex"])
    pr("corrected fluxes (a, b, true, fit, all h): max change of net flux of a region cell = %.2e" % inf["divchg"])
    pr("corrected fluxes: max correction on dry faces of region cells (set to zero, included above) = %.2e" % inf["dry"])
    acc, mean, flg = means(rows); st = stored_rows(); worst = 0.0; n = 0; bad = []
    for (wn, r, case, b), vals in sorted(st.items(), key=str):
        for A, v in zip(ANG, vals):
            m = mean[(wn, r, A, case, b, HH[0], HH[1])]; d = abs(round(m, 1)-v); n += 1; worst = max(worst, d)
            if d > 0.05001: bad.append((wn, r, A, case, b, v, round(m, 2)))
    pr("V0 and M0 against stored results.txt (Leveque, weno): %d entries, largest difference of the printed values = %.2f points, entries differing: %d" % (n, worst, len(bad)))
    for x in bad[:10]: pr("   ", x)
    # exact flux + ex on I, I+1 against diag2.txt
    CASES["X1"] = ("exact", None, None, "ex", "I"); CASES["X2"] = ("exact", None, None, "ex", "I+1")
    jd = [(f, r, A, k) for f in ("S", "P") for r in RR for A in (0, 15, 30, 45, 60, 75) for k in range(len(o.offsets(A)))[::2 if A == 0 else 1]]
    J = [(j, ["X1", "X2"], [], [HH], ()) for j in jd]
    with Pool(NPROC, initializer=add_x) as p: res = p.map(job, J, chunksize=1)
    a2, m2, f2 = means([x for q in res for x in q[0]])
    dif = []
    for line in open(STORED+"diag2.txt"):
        p_ = line.split()
        if len(p_) > 4 and p_[2] in ("I", "I+1"):
            wn = p_[0]; r = float(p_[1][2:]); nm = "X1" if p_[2] == "I" else "X2"
            for A, v in zip((0, 15, 30, 45, 60, 75), p_[3:]): dif.append((abs(m2[(wn, r, A, nm, None, HH[0], HH[1])]-float(v)), wn, r, A, p_[2], float(v)))
    d = np.array([x[0] for x in dif]); w = max(dif)
    pr("override machinery: exact flux + exact face theta on I, I+1 against diag2.txt: %d entries, median difference %.2f, max %.2f points at %s" % (len(dif), np.median(d), w[0], w[1:5]))
    pr("fitted-cell gaps: nodes with no fitted cell within 2.5 = %d; region cell-fields with 1/lu = 0: %d of %d; fit failures %d of %d" % (inf["lone"], inf["noLu"], inf["noLun"], inf["fitbad"], inf["fitn"]))
    pr("checks run time %.0f s" % (time.time()-t0))
    open(HERE+"/checks.txt", "w").write("\n".join(out)+"\n")


def add_x():
    CASES["X1"] = ("exact", None, None, "ex", "I"); CASES["X2"] = ("exact", None, None, "ex", "I+1")


# ---------------- steps 2 and 3 ----------------
NAMES = ["V0", "V1", "V2", "M0", "M1", "B1", "B2", "B3", "B4", "B4I", "N1", "B4r"]


def run():
    t0 = time.time()
    rows, lay, inf = run_jobs(NAMES, BB, [HH], ("speed",))
    t1 = time.time(); print("full matrix: %.0f s" % (t1-t0), flush=True)
    rows2, lay2, inf2 = run_jobs(["B1", "B4"], BB, HVAR, ("speed",))
    print("h variation: %.0f s" % (time.time()-t1), flush=True)
    pickle.dump((rows, lay, inf, rows2, lay2, inf2), open(HERE+"/raw.pkl", "wb"))


def label(name, b, h=HH):
    s = name+("" if b is None else " b=%g" % b)
    return s if h == HH else s+" h=%g,%g" % h


def report():
    rows, lay, inf, rows2, lay2, inf2 = pickle.load(open(HERE+"/raw.pkl", "rb"))
    allrows = rows+rows2
    with open(HERE+"/results.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow("flow,window,r,A,offset,case,b,h1,h2,flux_error,theta_min,theta_max,face_theta_max,flag".split(","))
        for x in allrows: w.writerow(list(x[:9])+["%.6e" % x[9], "%.6e" % x[10], "%.6e" % x[11], "%.6e" % x[12], x[13]])
    acc, mean, flg = means(allrows)
    order = [(n, b, HH) for n in NAMES for b in ([None] if CASES[n][0] == "exact" else BB)]
    order += [(n, b, h) for n in ("B1", "B4") for h in HVAR for b in BB]
    cols = [(wn, r) for wn in WINS for r in RR]
    out = ["Flux error [%] = mean over offsets of (plane flux)/(exact)-1, deff Leveque. '*' marks a flag (U1: 1st-order upwind NS; E: energy not converged).",
           "B4r is not in the spec: B4 with the node average restricted to interfacial cells of the region."]
    val = lambda wn, r, A, n, b, h: mean[(wn, r, A, n, b, h[0], h[1])]
    for wn, r in cols:
        out.append("\n== window %s, r=%g ==" % (wn, r))
        out.append("%-20s" % "case \\ A"+"".join("%8d" % A for A in ANG)+"   max|e|")
        for n, b, h in order:
            v = [val(wn, r, A, n, b, h) for A in ANG]
            out.append("%-20s" % label(n, b, h)+"".join("%7.1f%s" % (e, "*" if (wn, r, A, n, b, h[0], h[1]) in flg else " ") for A, e in zip(ANG, v))+"%8.1f" % max(np.abs(v)))
    head = "%-20s" % "case"+"".join("%14s" % ("%s %g" % c) for c in cols)+"%8s" % "all"
    for title, fun in (("largest |error| over A of the offset mean", lambda wn, r, A, n, b, h: abs(val(wn, r, A, n, b, h))),
                       ("largest |error| over A and single offsets", lambda wn, r, A, n, b, h: max(np.abs(acc[(wn, r, A, n, b, h[0], h[1])])))):
        out.append("\n== %s ==" % title); out.append(head)
        for n, b, h in order:
            v = [max(fun(wn, r, A, n, b, h) for A in ANG) for wn, r in cols]
            out.append("%-20s" % label(n, b, h)+"".join("%14.1f" % e for e in v)+"%8.1f" % max(v))
    out.append("\n== theta bounds over region cells (theta_I=0, theta_inf=1): largest cell value, smallest cell value, largest modeled face value, at ==")
    for n, b, h in order:
        s = [x for x in allrows if x[5] == n and x[6] == b and (x[7], x[8]) == h]
        hi = max(s, key=lambda x: x[11]); lo = min(s, key=lambda x: x[10]); fm = [x[12] for x in s if np.isfinite(x[12])]
        out.append("%-20s max %.4f (%s r=%g A=%d k=%d)  min %.3e  face max %s  cells above 1.001 in %d of %d geometries" %
                   (label(n, b, h), hi[11], hi[0], hi[2], hi[3], hi[4], lo[10], "%.4f" % max(fm) if fm else "-",
                    len(set((x[0], x[2], x[3], x[4]) for x in s if x[11] > 1.001)), len(set((x[0], x[2], x[3], x[4]) for x in s))))
    out.append("\n== tangential gas speed over exact after the correction (flux/w averaged to the cells): interfacial / layer 1 / layer 2 / layer 3 ==")
    agg = {}
    for x in lay+lay2:
        key = (x[0], x[1], x[2], x[3], x[4], x[5], x[6]); a = agg.setdefault(key, np.zeros((4, 2))); a += np.array(x[7])
    sp = [("M0", b, HH) for b in BB]+[(n, b, HH) for n in ("B1", "B2", "B3", "B4", "B4r") for b in BB]+[(n, b, h) for n in ("B1", "B4") for h in HVAR for b in BB]
    for wn, r in cols:
        out.append("\n-- %s r=%g --" % (wn, r))
        out.append("%-30s" % "flux \\ A"+"".join("%8d" % A for A in ANG))
        for n, b, h in sp:
            for i, ln in enumerate(("interf", "layer1", "layer2", "layer3")):
                out.append("%-30s" % (label(n, b, h)+" "+ln)+"".join("%8.3f" % (agg[(wn, r, A, b, n, h[0], h[1])][i, 0]/agg[(wn, r, A, b, n, h[0], h[1])][i, 1]) for A in ANG))
    out.append("\n== speed ratio, range over windows, r, A and b (default h) ==")
    for n in ("M0", "B1", "B2", "B3", "B4", "B4r"):
        line = "%-6s" % n
        for i, ln in enumerate(("interf", "layer1", "layer2", "layer3")):
            v = [a[i, 0]/a[i, 1] for k, a in agg.items() if k[4] == n and (k[5], k[6]) == HH]
            line += "  %s %.3f..%.3f (mean %.3f)" % (ln, min(v), max(v), np.mean(v))
        out.append(line)
    out.append("")
    nsf = sorted(set(inf["nsflag"]))
    out.append("NS solves %d, not converged with WENO (1st-order upwind used): %d  %s" % (2*len(jobs_all()), len(nsf), nsf))
    for tag, rr_ in (("matrix", rows), ("h variation", rows2)):
        keys = {(x[0], x[2], x[3], x[4], x[5], x[6], x[7], x[8]): x[13] for x in rr_}
        ne = [k for k, f in keys.items() if "E" in f.replace("U1X", "")]
        byc = {}
        for k in ne: byc[label(k[4], k[5], (k[6], k[7]))] = byc.get(label(k[4], k[5], (k[6], k[7])), 0)+1
        out.append("%s: energy solves %d, not converged %d  %s" % (tag, len(keys), len(ne), byc))
    out.append("max relative conservation defect over all energy solves %.2e" % max(inf["cons"], inf2["cons"]))
    out.append("max change of the net flux of a region cell by the corrections %.2e; path independence %.2e" % (max(inf["divchg"], inf2["divchg"]), max(inf["path"], inf2["path"])))
    out.append("fit failures %d of %d region interfacial cell-fields" % (inf["fitbad"], inf["fitn"]))
    out.append("fitted 1/lu = 0 (S with L<=0; zero model profile in that cell): %d of %d region interfacial cell-fields" % (inf["noLu"], inf["noLun"]))
    out.append("nodes with no fitted cell within 2.5 (nearest used), matrix / h runs: %d / %d" % (inf["lone"], inf2["lone"]))
    out.append("exact face theta outside [0,1] (M1): %d of %d faces in the set" % (inf["thexout"], inf["thexn"]))
    out.append("largest <Theta>_f/<Theta>_U %.3f" % max(inf["rmax"], inf2["rmax"]))
    open(HERE+"/results.txt", "w").write("\n".join(out)+"\n")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "checks"): checks()
    if what in ("all", "run"): run()
    if what in ("all", "run", "report"): report()
