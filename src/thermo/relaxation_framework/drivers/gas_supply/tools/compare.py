"""Reference inputs for gs_driver and the comparison. Usage: python compare.py write|check <name>  (name: prof fit strip edge ratio donor)"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import pickle, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.special import erf, gammainc, gamma
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = HERE+"/data"
GS = HERE+"/../gas_supply"
for p in ("dropfit", "missflow", "modflux", "oblique", "lowgas"): sys.path.insert(0, GS+"/"+p)
C3 = gamma(4/3)**3
P13 = lambda x: gammainc(1/3, C3*np.maximum(x, 0.0)**3)
os.makedirs(DATA, exist_ok=True)


class W:
    def __init__(s, name): s.f = open(DATA+"/"+name+".in", "wb")
    def i(s, *a): np.array(a, np.int32).tofile(s.f)
    def r(s, *a):
        for x in a: np.asarray(x, np.float64).ravel(order="F").tofile(s.f)
    def ia(s, x): np.asarray(x, np.int32).ravel(order="F").tofile(s.f)


def rd(name): return np.fromfile(DATA+"/"+name+".out", np.float64)


def save(name, obj): pickle.dump(obj, open(DATA+"/"+name+".pkl", "wb"))


def load(name): return pickle.load(open(DATA+"/"+name+".pkl", "rb"))


def mx(a): return float(np.max(np.abs(a))) if np.size(a) else 0.0


# ================================================================ profiles
def w_prof():
    x = np.concatenate([np.logspace(-9, 0, 200), np.linspace(1.0, 4.5, 3001), [0.0, -1.0, 3.75, 10.0, 1e3]])
    w = W("prof"); w.i(len(x)); w.r(x); save("prof", x)


def c_prof():
    import mpmath as mp
    mp.mp.dps = 30
    x = load("prof"); o = rd("prof").reshape(-1, 3)
    C = mp.gamma(mp.mpf(4)/3)**3
    psi = lambda t: mp.gammainc(mp.mpf(1)/3, 0, C*t**3, regularized=True)
    J = lambda t: mp.gamma(mp.mpf(2)/3)/(3*C**(mp.mpf(2)/3))*mp.gammainc(mp.mpf(2)/3, 0, C*t**3, regularized=True)
    e = np.zeros(3)
    for k in range(0, len(x)):
        t = float(x[k])
        if t <= 0: e = np.maximum(e, np.abs(o[k])); continue
        p = psi(t); I = t*p-J(t)
        ref = (float(p), float(I), float(I/t))
        e = np.maximum(e, [abs(o[k, j]/ref[j]-1) for j in range(3)])
    print("prof: %d points in [1e-9,1e3], max rel. error psi %.1e  Ipsi %.1e  G %.1e (mpmath 30 digits)" % (len(x), *e))


# ================================================================ fit
def drop_cells():
    import dropfit as d
    pick = []
    for it in range(5):
        S = d.load("Re1000_cpd10_mod_cfm", it); cells, _, _ = d.cells_of(S)
        th = np.array([c["theta"] for c in cells]); order = np.argsort(th)
        for j in order[np.linspace(0, len(order)-1, 10).astype(int)]:
            pick.append((it, int(j)))
    return pick


def superset(d, S, face_pure, ic0, st=6):
    """all pure faces within st cells: (direction, face index)"""
    E = []; F = []
    for q in range(3):
        fp = face_pure[q]
        lo = np.maximum(ic0-st, 0); hi = np.minimum(ic0+st+1, np.array(fp.shape)-1)
        w = np.argwhere(fp[tuple(slice(lo[k], hi[k]+1) for k in range(3))])+lo
        E.append(np.full(len(w), q)); F.append(w)
    return np.concatenate(E), np.concatenate(F)


def face_pure_of(d, S):
    pure = S["A"]["VF"] < d.VFLO; sh = pure.shape; out = []
    for q in range(3):
        s = list(sh); s[q] += 1; fp = np.zeros(s, bool)
        a = [slice(None)]*3; b = [slice(None)]*3; c = [slice(None)]*3
        a[q] = slice(1, sh[q]); b[q] = slice(0, sh[q]-1); c[q] = slice(1, sh[q])
        fp[tuple(a)] = pure[tuple(c)] & pure[tuple(b)]; out.append(fp)
    return out


def ref_fit(d, S, face_pure, C, kappa_dx, exact):
    """F4 of dropfit on the cell C; kappa override [1/dx], h=1 if kappa<=0; returns dict"""
    dx = S["dx"]
    kap = C["kappa"] if kappa_dx is None else kappa_dx/dx
    C2 = dict(C)
    smp = d.samples(S, face_pure, np.array(C["t"]), C["n"], C["xI"], kap)
    if kappa_dx is not None:
        if kappa_dx < 0:
            # physical arc coordinate on the concave side (dropfit/lr_fit have s of opposite sign there)
            smp["s1"] = -smp["s1"]; smp["s2"] = -smp["s2"]
        if kap == 0.0: kap = 1e-9/dx
        C2["kappa"] = kap; C2["L"] = max(2.0/abs(kap), dx) if kappa_dx != 0 else 1e300
    C2.update(smp)
    last = {}
    keep = (d.chol_solve, d.shape, d.hfun, d.psi_lam, d.Ipsi_lam)

    def rec(M, rhs):
        last["x"] = keep[0](M, rhs); return last["x"]

    def shp(prof, hk, eta, R, dx_, q):
        if prof == "lam": last["q"] = q
        return keep[1](prof, hk, eta, R, dx_, q)
    d.chol_solve = rec; d.shape = shp
    if kap*dx <= 0 or (kappa_dx is not None and kappa_dx <= 0): d.hfun = lambda h, eta, R: np.ones_like(eta)
    if exact:
        d.psi_lam = P13
        d.Ipsi_lam = lambda x: np.where(x > 0, x*P13(x)-gamma(2/3)*gammainc(2/3, C3*np.maximum(x, 0)**3)/(3*C3**(2/3)), 0.0)
    uf = d.face_vel(S, C2)
    r = d.fit(C2, "F4", uf, np.array([S["udrop"], 0.0, 0.0]), S["R"] if kappa_dx is None else 2.0/kap, dx)
    d.chol_solve, d.shape, d.hfun, d.psi_lam, d.Ipsi_lam = keep
    us, a, trL, iell, nfit, ok, conv = r
    ok = ok and conv
    out = {"ok": ok, "nfit": nfit}
    if ok:
        x = last["x"]
        out.update(us=np.array(x[:2]), La=np.array(x[2:5]), trL=trL*dx, q=last["q"]*dx, iell=iell*dx)
        out["reach"] = int(np.abs(C2["F"][(C2["eta"] > 1.5*dx)]-np.array(C["t"])).max())
    return out


KAPS = (None, 0.0, -0.2, -0.6)


def w_fit():
    import dropfit as d
    pick = drop_cells(); recs = []; inp = []
    cache = {}
    for it, j in pick:
        if it not in cache:
            S = d.load("Re1000_cpd10_mod_cfm", it); cells, _, _ = d.cells_of(S); cache[it] = (S, cells, face_pure_of(d, S))
        S, cells, fp = cache[it]; C = cells[j]; dx = S["dx"]; xlo = S["xlo"]; wlo = S["wlo"]
        ic0 = np.array(C["t"]); E, F = superset(d, S, fp, ic0)
        fm = np.eye(3)[E]
        xf = F-0.5*fm+0.5            # index frame of the window: face centre
        uf = np.empty(len(E))
        for q, key in enumerate("UVW"):
            m = E == q; uf[m] = S["A"][key][tuple(F[m].T)]
        xI = (C["xI"]-xlo)/dx-wlo
        for kk in KAPS:
            kap = C["kappa"]*dx if kk is None else kk
            inp.append((len(E), xf.T, E+1, uf, [S["udrop"], 0, 0], C["n"], xI, kap, C["nu"]/dx, C["Pr"]))
            recs.append({"kk": kk, "kap": kap, "ref": ref_fit(d, S, fp, C, kk, False), "exa": ref_fit(d, S, fp, C, kk, True), "cell": (it, j), "theta": C["theta"],
                         "n": C["n"], "xI": xI, "t": np.array(C["t"]), "nu": C["nu"]/dx})
    w = W("fit"); w.i(len(inp))
    for ns, xf, ef, uf, ul, n, xI, kap, nu, Pr in inp:
        w.i(ns); w.r(xf); w.ia(ef); w.r(uf, ul, n, xI, [kap, nu, Pr])
    save("fit", recs)


def c_fit():
    recs = load("fit"); o = rd("fit").reshape(-1, 14)
    for kk in KAPS:
        lab = "drop kappa*dx=%.3f (F4)" % recs[0]["kap"] if kk is None else "override kappa*dx=%g, h=1" % kk
        for key, tag in (("ref", "dropfit as is"), ("exa", "dropfit, exact psi")):
            e = np.zeros(5); n = 0; nok = 0; bad = 0; reach = 0
            for r, v in zip(recs, o):
                if r["kk"] != kk: continue
                n += 1; q = r[key]
                if bool(v[13]) != q["ok"] or int(v[12]) != q["nfit"]: bad += 1; continue
                if not q["ok"]: continue
                nok += 1; reach = max(reach, q["reach"])
                us = v[0:2]; La = v[2:5]; scale = np.linalg.norm(q["us"])
                e = np.maximum(e, [mx(us-q["us"])/scale, mx(La-q["La"])/scale, abs(v[5]-q["trL"])/scale, abs(v[6]/q["q"]-1), abs(v[7]/q["iell"]-1)])
            print("fit %-30s vs %-18s: %2d cells, %2d fitted, flag/nfit mismatch %d | max rel us %.1e La %.1e trL %.1e 1/lu %.1e 1/ell %.1e" % (lab, tag, n, nok, bad, *e))
        if kk is None:
            r0 = [r for r in recs if r["kk"] is None and r["exa"]["ok"]]
            print("     nfit %d..%d; fit samples reach %d cell indices from the interfacial cell" % (min(r["exa"]["nfit"] for r in r0), max(r["exa"]["nfit"] for r in r0), max(r["exa"]["reach"] for r in r0)))


# ================================================================ strips
def sphere_fields():
    import missflow as m
    rng = np.random.default_rng(200)
    nc = (2*m.HALF,)*3; c = m.HALF+rng.uniform(-0.5, 0.5, 3)
    X = np.stack(np.meshgrid(*[np.arange(k+1.0) for k in nc], indexing="ij"), -1)
    rr = np.sqrt(((X-c)**2).sum(-1)); eta = rr-m.RS_
    normals = (X-c)/rr[..., None]
    gx, gw = m.gauss01(12); Aex = []
    for d in range(3):
        xa = np.stack([m.node_to_edge(X[..., k], d)[0] for k in range(3)], -1)
        ea, eb = m.node_to_edge(eta, d); w = (ea > 0) | (eb > 0)
        iw = np.nonzero(w); P0 = xa[iw]-c
        b = P0[:, d]; q = (P0**2).sum(1)-b**2; disc = m.RS_**2-q; sq = np.sqrt(np.maximum(disc, 0.0))
        r0 = np.clip(np.where(disc > 0, -b-sq, 1.0), 0, 1); r1 = np.clip(np.where(disc > 0, -b+sq, 1.0), 0, 1)
        acc = np.zeros(len(b))
        for s0, s1 in ((np.zeros(len(b)), r0), (r1, np.ones(len(b)))):
            for g, ww in zip(gx, gw):
                P = xa[iw].copy(); P[:, d] += s0+(s1-s0)*g
                acc += ww*(s1-s0)*m.Avec(P, c)[:, d]
        F = np.zeros(ea.shape+(1,)); F[iw] = acc[:, None]; Aex.append(F)
    phi = m.curl(Aex)
    return phi, normals, eta


def drop_strip_fields():
    import dropfit as d
    import missflow as m
    from scipy.spatial import cKDTree
    S = d.load("Re1000_cpd10_mod_cfm", 2); cells, _, _ = d.cells_of(S)
    phi, alpha, _ = m.drop_fields(S)
    sh = S["A"]["VF"].shape; dx = S["dx"]; wlo = S["wlo"]; off = -wlo
    xI = np.array([(C["xI"]-S["xlo"])/dx-wlo for C in cells]); nI = np.array([C["n"] for C in cells]); Sig = np.array([C["Sig"] for C in cells])
    cen = [xI]; nor = [nI]; sg = [Sig]
    for my, mz in ((1, 0), (0, 1), (1, 1)):
        x = xI.copy(); nn = nI.copy()
        for k, flag in ((1, my), (2, mz)):
            if flag: x[:, k] = 2*off[k]-x[:, k]; nn[:, k] *= -1
        cen.append(x); nor.append(nn); sg.append(Sig)
    cen = np.vstack(cen); nor = np.vstack(nor); sg = np.concatenate(sg)
    return phi, cen, nor, sg, cells, S


def pick_edges(n, rng, num, ok):
    """num random edges (axis, node) with ok(node_a,node_b) true"""
    out = []
    while len(out) < num:
        d = rng.integers(3); a = np.array([rng.integers(0, n[k]+(1 if k != d else 0)) for k in range(3)])
        b = a.copy(); b[d] += 1
        if ok(a, b): out.append((a, b))
    return np.array([o[0] for o in out]), np.array([o[1] for o in out])


def w_strip():
    import missflow as m
    from scipy.spatial import cKDTree
    rng = np.random.default_rng(5)
    sets = []
    # sphere, radial normals
    phi, normals, eta = sphere_fields()
    n = tuple(k-1 for k in eta.shape)
    ok = lambda a, b: (max(eta[tuple(a)], eta[tuple(b)]) > 0) and (0.5*(eta[tuple(a)]+eta[tuple(b)]) < 4)
    a, b = pick_edges(n, rng, 200, ok)
    na = normals[tuple(a.T)]; nb = normals[tuple(b.T)]
    T = np.maximum(0, np.maximum(eta[tuple(a.T)], eta[tuple(b.T)])+2.5)
    sets.append(("sphere R=5", phi, n, a, b, na, nb, T))
    # stored drop, smoothed PLIC normals
    phi, cen, nor, sg, cells, S = drop_strip_fields()
    n = S["A"]["VF"].shape
    tree = cKDTree(cen)
    ic = np.array([C["t"] for C in cells])
    near = np.zeros(tuple(k+1 for k in n), bool)
    for t in ic:
        near[tuple(slice(max(t[k]-1, 0), t[k]+3) for k in range(3))] = True
    a, b = pick_edges(n, rng, 200, lambda a, b: near[tuple(a)] and near[tuple(b)])

    def normal(x):
        lst = tree.query_ball_point(x.astype(float), 2.5)
        if lst:
            w = (1-np.linalg.norm(cen[lst]-x, axis=1)/2.5)*sg[lst]; v = w@nor[lst]
        else:
            v = nor[tree.query(x.astype(float))[1]]
        return v/np.linalg.norm(v)
    na = np.array([normal(x) for x in a]); nb = np.array([normal(x) for x in b])
    sets.append(("drop Re1000 t3", phi, n, a, b, na, nb, np.full(200, 5.0)))
    w = W("strip"); w.i(len(sets)); refs = []
    for name, phi, n, a, b, na, nb, T in sets:
        K = phi[0].shape[-1]
        p = [phi[d][..., 0:1] for d in range(3)]
        if K > 1: p = [phi[d][..., -1:] for d in range(3)]
        w.i(*n); w.r(p[0][..., 0], p[1][..., 0], p[2][..., 0]); w.i(len(a))
        w.r(a.T.astype(float), b.T.astype(float), na.T, nb.T, T)
        ref = {ms: m.strips(p, a.astype(float), b.astype(float), na, nb, T, ms)[0][:, 0] for ms in (4, 6, 8)}
        fm = max(np.abs(q).max() for q in p)
        refs.append((name, ref, fm, T))
    save("strip", refs)


def c_strip():
    refs = load("strip"); o = rd("strip"); k = 0
    for name, ref, fm, T in refs:
        for ms in (4, 6, 8):
            v = o[k:k+200]; k += 200
            print("strip %-15s m=%d: 200 edges, max|A_F-A_py| %.1e, max|A| %.2e, max|phi| %.2e, rel. %.1e" % (name, ms, mx(v-ref[ms]), mx(ref[ms]), fm, mx(v-ref[ms])/mx(ref[ms])))
        flag = o[k:k+200]; k += 200
        print("     rays leaving the box (inside=.false.): %d of 200; |A(m=6)-A(m=8)|/max|A| rms %.1e max %.1e" % (
            int((flag == 0).sum()), np.sqrt(np.mean((ref[6]-ref[8])**2))/mx(ref[8]), mx(ref[6]-ref[8])/mx(ref[8])))


# ================================================================ edge model
def surf_py(x, n, xI, kap, t1, t2):
    """independent surface coordinates: eta, s1, s2, tf1, tf2"""
    if kap == 0.0:
        r = x-xI; return r@n, r@t1, r@t2, t1, t2
    Rc = 2.0/kap; xc = xI-Rc*n; sg = np.sign(Rc); v = x-xc; rho = np.linalg.norm(v); nf = sg*v/rho; eta = sg*(rho-abs(Rc))
    cr = np.cross(n, nf); sp = np.linalg.norm(cr); cp = nf@n; ph = np.arctan2(sp, cp)
    if sp < 1e-14: return eta, 0.0, 0.0, t1, t2
    kk = cr/sp; dd = (nf-cp*n)/sp
    rot = lambda a: a*np.cos(ph)+np.cross(kk, a)*np.sin(ph)+kk*(kk@a)*(1-np.cos(ph))
    s = abs(Rc)*ph*sg
    return eta, s*(dd@t1), s*(dd@t2), rot(t1), rot(t2)


def layer_py(eta, q, hk, wmin=0.05):
    if eta <= 0: return 0.0
    e = eta if hk >= 0 else min(eta, (1-wmin)/(-hk))
    if hk > 0: wgt = lambda x: (1+hk*x)*(2/3)*(1+1/(2*(1+hk*x)**3))
    else: wgt = lambda x: 1+hk*x
    pts = [p for p in (1/q, 2/q) if p < e]
    v = quad(lambda x: wgt(x)*P13(q*x), 0, e, points=pts or None, epsabs=0, epsrel=2e-14, limit=200)[0]
    return v/(1+hk*e)


def edge_py(xa, xb, n, xI, kap, Us, La, q):
    """int over the gas part of (U x nf).dl by adaptive quadrature"""
    from dropfit import CORN
    h = np.zeros(3); h[np.argmin(np.abs(n))] = 1.0; t1 = h-(h@n)*n; t1 /= np.linalg.norm(t1); t2 = np.cross(n, t1)
    u = np.array([Us@t1, Us@t2]); d = xb-xa; hk = 0.5*kap

    def f(al):
        x = xa+al*d; eta, s1, s2, tf1, tf2 = surf_py(x, n, xI, kap, t1, t2)
        U = (u+La@np.array([s1, s2]))*layer_py(eta, q, hk)
        v = U[0]*tf1+U[1]*tf2
        nf = np.cross(tf1, tf2)
        return np.cross(v, nf)@d
    # break points where the edge crosses the surface
    p = xa-xI; c0 = n@p+0.5*hk*(p@p); c1 = n@d+hk*(p@d); c2 = 0.5*hk*(d@d)
    r = np.roots([c2, c1, c0]) if (c2 != 0 or c1 != 0) else []
    br = sorted([0.0, 1.0]+[float(z.real) for z in r if abs(z.imag) < 1e-12 and 0 < z.real < 1])
    tot = 0.0
    for a, b in zip(br[:-1], br[1:]):
        m = 0.5*(a+b)
        if c0+m*(c1+m*c2) > 0: tot += quad(f, a, b, epsabs=1e-13, epsrel=1e-12, limit=100)[0]
    return tot


def w_edge():
    rng = np.random.default_rng(9)
    recs = load("fit")
    good = [r for r in recs if r["kk"] is None and r["exa"]["ok"]][::5]
    cases = []
    for r in good:
        n = r["n"]; xI = r["xI"]; e = r["exa"]
        h = np.zeros(3); h[np.argmin(np.abs(n))] = 1.0; t1 = h-(h@n)*n; t1 /= np.linalg.norm(t1); t2 = np.cross(n, t1)
        Us = e["us"][0]*t1+e["us"][1]*t2
        La = np.array([[e["La"][0], e["La"][1]], [e["La"][1], e["La"][2]]])
        for kap in (r["kap"], 0.0, -0.2, -0.6):
            cnt = 0
            while cnt < 6:
                d = rng.integers(3); xa = np.floor(xI)+rng.integers(-2, 3, 3); xb = xa.copy(); xb[d] += 1
                ea = (xa-xI)@n; eb = (xb-xI)@n
                if max(ea, eb) <= 0 or 0.5*(ea+eb) > 4: continue
                if cnt < 2 and ea*eb > 0: continue    # first two edges of each set cross the plane
                cnt += 1
                cases.append((xa, xb.astype(float), n, xI, kap, Us, La, e["q"]))
    w = W("edge"); w.i(len(cases))
    for c in cases: w.r(c[0], c[1], c[2], c[3], [c[4], c[7]], c[5], c[6])
    # pointwise gs_Umod
    pts = []
    for k in range(300):
        kap = [0.4, 0.05, 1e-10, 0.0, -1e-10, -0.2, -0.6, 1.5][k % 8]
        eta = rng.uniform(0, 5); q = 10**rng.uniform(-2, 0.9)
        pts.append((eta, rng.uniform(-2, 2), rng.uniform(-2, 2), kap, q))
    us = rng.standard_normal(2); La = rng.standard_normal((2, 2)); La = 0.5*(La+La.T)
    w.i(len(pts))
    for p in pts: w.r(p[:5])
    w.r(us, La)
    # plane: circulation of edge values against the flux of the model velocity
    pl = []
    for k in range(40):
        n = rng.standard_normal(3); n /= np.linalg.norm(n)
        if k % 8 == 0: n = np.array([0.0, 0.0, 1.0])
        xI = rng.uniform(0, 1, 3); d = rng.integers(3)
        cen = xI+rng.uniform(0.2, 2.5)*n if k % 2 else xI+rng.uniform(-0.3, 0.3, 3)
        x0 = np.floor(cen)
        a = rng.standard_normal(3); us3 = a-(a@n)*n
        h = np.zeros(3); h[np.argmin(np.abs(n))] = 1.0; t1 = h-(h@n)*n; t1 /= np.linalg.norm(t1); t2 = np.cross(n, t1)
        M = 0.3*rng.standard_normal((2, 2)); M = 0.5*(M+M.T)
        pl.append((d, x0, n, xI, us3, M, [0.5, 1.0, 2.0, 4.0][k % 4], t1, t2))
    w.i(len(pl))
    for d, x0, n, xI, us3, M, q, t1, t2 in pl:
        w.i(int(d)+1); w.r(x0, n, xI, [0.0, q], us3, M)
    save("edge", (cases, pts, us, La, pl))


def c_edge():
    cases, pts, us, La, pl = load("edge"); o = rd("edge")
    nc = len(cases); A = o[:nc]; U = o[nc:nc+2*len(pts)].reshape(-1, 2); E = o[nc+2*len(pts):].reshape(-1, 5)
    t0 = time.time()
    ref = np.array([edge_py(c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]) for c in cases])
    scale = np.array([np.linalg.norm(c[5]) for c in cases])
    err = np.abs(A-ref)/scale
    kap = np.array([c[4] for c in cases])
    cross = np.array([((c[0]-c[3])@c[2])*((c[1]-c[3])@c[2]) < 0 for c in cases])
    qq = np.array([c[7] for c in cases])
    for lab, s in (("kappa>0 (drop)", kap > 0), ("kappa=0", kap == 0), ("kappa*dx=-0.2", kap == -0.2), ("kappa*dx=-0.6", kap == -0.6)):
        print("edge model %-15s 4 Gauss vs adaptive: %3d edges (%2d crossing), |dA|/|us| median %.1e max %.1e" % (lab, s.sum(), (s & cross).sum(), np.median(err[s]), err[s].max()))
    print("     1/lu of these cells %.2f..%.2f per dx" % (qq.min(), qq.max()))
    eU = 0.0
    for p, v in zip(pts, U):
        eta, s1, s2, k, q = p
        F = layer_py(eta, q, 0.5*k)
        r = (us+La@np.array([s1, s2]))*F
        eU = max(eU, mx(v-r)/(mx(r)+1e-30))
    print("gs_Umod pointwise, 300 points, kappa*dx in {-0.6..1.5, +-1e-10, 0}, 1/lu 0.01..8, eta 0..5: max rel. error %.1e" % eU)
    # plane identity
    g, gw = np.polynomial.legendre.leggauss(40)
    e1 = []; e2 = []
    for (d, x0, n, xI, us3, M, q, t1, t2), v in zip(pl, E):
        j, k = (d+1) % 3, (d+2) % 3
        trL = M[0, 0]+M[1, 1]
        u2 = np.array([us3@t1, us3@t2])

        def vel(p):
            r = p-xI; eta = r@n
            if eta <= 0: return 0.0
            s = np.array([r@t1, r@t2]); ut = u2+M@s
            I = quad(lambda x: P13(q*x), 0, eta, epsabs=0, epsrel=1e-13)[0]
            return (ut[0]*t1[d]+ut[1]*t2[d])*P13(q*eta)-n[d]*trL*I

        def inner(a):
            p = x0.copy(); p[j] += a
            br = [0.0, 1.0]
            if n[k] != 0:
                b = -((p-xI)@n)/n[k]
                if 0 < b < 1: br = [0.0, b, 1.0]
            tot = 0.0
            for lo, hi in zip(br[:-1], br[1:]):
                for gg, ww in zip(g[::2] if False else g, gw):
                    pp = p.copy(); pp[k] += lo+(hi-lo)*0.5*(1+gg); tot += 0.5*(hi-lo)*ww*vel(pp)
            return tot
        br = [0.0, 1.0]
        if n[j] != 0:
            for kk_ in (0.0, 1.0):
                p = x0.copy(); p[k] += kk_
                a = -((p-xI)@n)/n[j]
                if 0 < a < 1: br.append(a)
        br = sorted(br)
        flux = sum(quad(inner, lo, hi, epsabs=1e-12, epsrel=1e-12, limit=50)[0] for lo, hi in zip(br[:-1], br[1:]))
        circ_f = v[0]+v[1]-v[2]-v[3]
        xn = lambda a, b: x0+a*np.eye(3)[j]+b*np.eye(3)[k]
        ed = [(xn(0, 0), xn(1, 0)), (xn(1, 0), xn(1, 1)), (xn(0, 1), xn(1, 1)), (xn(0, 0), xn(0, 1))]
        Lam = np.array([[M[0, 0], M[0, 1]], [M[1, 0], M[1, 1]]])
        circ_r = sum(sg*edge_py(a, b, n, xI, 0.0, us3, Lam, q) for sg, (a, b) in zip((1, 1, -1, -1), ed))
        scale = np.linalg.norm(us3)
        e1.append(abs(circ_r-flux)/scale); e2.append(abs(circ_f-flux)/scale)
    print("plane, 40 faces (1/lu 0.5..4, many cut): circulation of exact edge values - flux of model velocity: max %.1e /|us|" % max(e1))
    print("     circulation of gs_edge_model - flux: median %.1e max %.1e /|us| (edge quadrature, 4 points)" % (np.median(e2), max(e2)))
    print("     (edge check %.0f s)" % (time.time()-t0))


# ================================================================ ratio
class NS: pass


def w_ratio():
    rng = np.random.default_rng(21)
    cases = []
    for k in range(400):
        an = rng.uniform(0, 2*np.pi); n = np.array([np.cos(an), np.sin(an), 0.0])
        if k % 20 == 0: n = np.array([0.0, 1.0, 0.0])
        xI = np.array([rng.uniform(0, 1), rng.uniform(0, 1), 0.3])
        d = int(rng.integers(2))
        ix = np.floor(xI+rng.uniform(-0.2, 2.5)*n+rng.uniform(-0.5, 0.5, 3)*[1, 1, 0])
        xc = ix+0.5; ec = (xc-xI)@n
        inter = rng.random() < 0.4
        dg = rng.uniform(0.01, 0.8)
        if not inter and ec <= 0: ec = rng.uniform(0.0, 0.5); xc = xI+ec*n; ix = xc-0.5
        xf = xc.copy(); xf[d] += 0.5*rng.choice([-1, 1])
        ell = 10**rng.uniform(-1, 1); lu = 10**rng.uniform(-1, 1)
        cases.append((d, xf, n, xI, bool(inter), dg if inter else ec, 1/ell, 1/lu))
    w = W("ratio"); w.i(len(cases))
    for d, xf, n, xI, inter, hU, q, qu in cases:
        w.i(d+1, int(inter)); w.r(xf, n, xI, [hU, q, qu])
    save("ratio", cases)


def py_ratio(mf, c, pts, wgt):
    d, xf, n, xI, inter, hU, q, qu = c
    j, k = (d+1) % 3, (d+2) % 3
    # the face is a segment along the in-plane tangential axis (eta does not depend on z)
    ax = 1-d
    P = np.array([xf+np.eye(3)[ax]*(s-0.5) for s in pts])
    F = NS(); G = NS()
    F.e = np.maximum((P-xI)@n, 0.0)[None, :]; F.gw = wgt
    G.ec = np.array([hU]); G.dg = np.array([hU]); G.inter = np.array([inter])
    return float(mf.Faces.ratio(F, G, np.array([0]), np.array([1/q]), np.array([1/qu]))[0])


def c_ratio():
    import modflux as mf
    cases = load("ratio"); o = rd("ratio")
    mid = (np.arange(6)+0.5)/6; gx, gw = np.polynomial.legendre.leggauss(10); g10 = 0.5*(1+gx)
    r6 = np.array([py_ratio(mf, c, mid, np.ones(6)/6) for c in cases])
    r10 = np.array([py_ratio(mf, c, g10, gw/2) for c in cases])
    big = lambda s: s/np.maximum(np.abs(r6), 1)
    inter = np.array([c[4] for c in cases])
    cut = np.array([(lambda e: e.min() < 0 < e.max())(np.array([(c[1]+np.eye(3)[1-c[0]]*s-c[3])@c[2] for s in (-0.5, 0.5)])) for c in cases])
    print("ratio 400 faces (%d interfacial U, %d cut by the plane) vs modflux.Faces.ratio at the same 6 midpoints: max |dr|/max(1,r) %.1e" % (inter.sum(), cut.sum(), mx(big(o-r6))))
    d = np.abs(big(o-r10))
    print("     vs modflux with its 10 Gauss points (quadrature difference): uncut median %.1e max %.1e; cut median %.1e max %.1e; r up to %.2f" % (
        np.median(d[~cut]), d[~cut].max(), np.median(d[cut]), d[cut].max(), r10.max()))


# ================================================================ donor rules
def w_donor():
    import lowgas_rule2 as lg
    rng = np.random.default_rng(31)
    kinds = ["divfree"]*6+["open"]*6+["dag"]*4+["chain"]*2+["loops"]*2
    nets = []
    for kind in kinds:
        while True:
            m0, m1, M = lg.network(kind, rng)
            if m1.min() >= 0: break
        R = rng.uniform(0, 1.5, M.shape); R2 = rng.uniform(0, 1.5, M.shape); y0 = rng.random(lg.N)
        T0 = rng.uniform(300, 900, lg.N); NE = m0*(1.0+rng.random(lg.N))*5e5
        nets.append((kind, m0, m1, M, R, R2, y0, T0, NE))
    np.concatenate([n[7] for n in nets]).astype(np.float64).tofile(DATA+"/donor.T0")
    w = W("donor"); w.i(len(nets), lg.N)
    for kind, m0, m1, M, R, R2, y0, T0, NE in nets: w.r(m0, m1, M.T, R.T, R2.T, y0, NE)
    save("donor", nets)


def c_donor():
    import lowgas_rule2 as lg
    nets = load("donor"); o = rd("donor"); N = lg.N; k = 0
    res = {}
    YI = 0.3; TI = 350.0
    e0 = np.array([2.0e6, 0.0]); cv = np.array([1400.0, 717.5]); h0 = e0; cp = np.array([1900.0, 1004.5])
    worst = np.zeros(6); uni = np.zeros(2); nlow = 0; nmis = 0; passes = {}; neq = 0.0; nold = 0
    for kind, m0, m1, M, R, R2, y0, T0, NE in nets:
        low = o[k:k+N] > 0.5; yb = o[k+N:k+2*N]; Y1m = o[k+2*N:k+3*N]; Tb = o[k+3*N:k+4*N]; npass = int(o[k+4*N]); Tu = o[k+4*N+1:k+5*N+1]; Yu = o[k+5*N+1:k+6*N+1]; Yn = o[k+6*N+1:k+7*N+1]; k += 7*N+1
        neq = max(neq, mx(Yn-0.42))
        lowr = (M*np.maximum(1.0, R)).sum(1) > np.minimum(m0, m1)
        nold += int((lowr != (((M*R).sum(1) > m0) | (M.sum(1) > np.minimum(m0, m1)))).sum())
        nmis += int((low != lowr).sum()); nlow += int(lowr.sum())
        G = M*R
        ref = lg.limit(lowr, m0, m1, G, y0)
        has = (m1+G.sum(1)) > 0
        y = yb-YI
        d = np.abs(y-ref)[has]
        worst[0] = max(worst[0], mx(d)) if kind != "loops" else worst[0]
        worst[1] = max(worst[1], mx(d)) if kind == "loops" else worst[1]
        C = lg.step(m0[None], m1[None], G[None], y0[None], y[None])[0]   # content m1*y1 in the frame of Y_I
        worst[2] = max(worst[2], mx(Y1m-YI*m1-C)/max(mx(m0), 1e-300))
        passes.setdefault(kind, []).append(npass)
        # donor temperature: residual of eq. (7)
        # each cell: its own end value Tb, start values of the neighbours on the inflow faces
        Yc = R*yb[:, None]+(1-R)*YI
        hf = lambda T: (h0[1]+Yc*(h0[0]-h0[1]))+(cp[1]+Yc*(cp[0]-cp[1]))*(R2*T[:, None]+(1-R2)*TI)
        h_out = hf(Tb); h_in = hf(T0)
        e = (e0[1]+yb*(e0[0]-e0[1]))+(cv[1]+yb*(cv[0]-cv[1]))*Tb
        lhs = m1*e+(M*h_out).sum(1); rhs = NE+(M*h_in).sum(0)
        scale = np.abs(m1*e)+(M*np.abs(h_out)).sum(1)+np.abs(NE)+(M*np.abs(h_in)).sum(0)
        s = (m1+(M*R2).sum(1)) > 0
        worst[3] = max(worst[3], mx((lhs-rhs)[s]/scale[s]))
        worst[4] = max(worst[4], mx(y.min()) if y.min() < 0 else 0.0)
        uni[0] = max(uni[0], mx(Yu-0.42)); uni[1] = max(uni[1], mx(Tu-512.0)/512.0)
    print("donor 20 networks of 50 cells (6 divfree, 6 open, 4 dag, 2 chain, 2 loops): %d low cells, gs_donor_test vs tex (amp): %d mismatches" % (nlow, nmis))
    print("     cells classed differently by the criterion coded in lowgas_rule2.py (weaker than (amp)): %d" % nold)
    print("     max passes per kind: %s" % {k_: max(v) for k_, v in passes.items()})
    print("     |Yb - limit()| no loops %.1e, loops %.1e; content m*Y1 vs step(): %.1e of max m0; most negative Yb-Y_I %.1e" % (worst[0], worst[1], worst[2], -worst[4]))
    print("     gs_donor_T: residual of (7) evaluated in python %.1e (rel.); uniform Y=Y_I,T=T_I: max |dY| %.1e, |dT|/T %.1e" % (worst[3], uni[0], uni[1]))
    print("     uniform Y=0.42 but Y_I=0.3 (random r): max |Yb-0.42| %.2e" % neq)


if __name__ == "__main__":
    what, name = sys.argv[1], sys.argv[2]
    globals()[("w_" if what == "write" else "c_")+name]()
