"""Strip potential of the solver's face fluxes (SPEC.md). Usage: python missflow.py [A|C|B|D|report|all]
dx=1 in mesh-index coordinates; node (i,j,k) sits at (i,j,k), face flux positive along +x,+y,+z.
Sign: A_e = int int w.(N x dX/dal) dt dal, i.e. minus the formula as written in SPEC 1 (required by its SIGN statement)."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import time, pickle, warnings
from multiprocessing import Pool
import numpy as np
from scipy.special import erf, gammainc, gamma

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE+"/../modflux"); sys.path.insert(0, HERE+"/../dropfit")
NPROC = 8
DEPTH = 2.5          # strip ends this far below the higher end of the edge
ROOT = 3.5           # nodes with eta<-ROOT have all edges with A=0 (start of the dry walk)
MS = (2, 4, 8, 16)
C3 = gamma(4/3)**3
Th = lambda x: gammainc(1/3, C3*np.maximum(x, 0.0)**3)


def Ith(x):
    """int_0^x Th (x*G_lev(x) of the Leveque profile), zero for x<=0."""
    y = np.where(x > 0, x, 1.0)
    return np.where(x > 0, y*gammainc(1/3, C3*y**3)-gamma(2/3)*gammainc(2/3, C3*y**3)/(3*C3**(2/3)), 0.0)


def gauss01(m):
    x, w = np.polynomial.legendre.leggauss(m)
    return 0.5*(x+1), 0.5*w


# ---------------------------------------------------------------- mesh fields
def eshape(n, d):
    s = [n[0]+1, n[1]+1, n[2]+1]; s[d] -= 1
    return tuple(s)


def curl(E):
    """Face fluxes = signed sum of the edge values round each face."""
    Ex, Ey, Ez = E
    return [np.diff(Ez, axis=1)-np.diff(Ey, axis=2), np.diff(Ex, axis=2)-np.diff(Ez, axis=0), np.diff(Ey, axis=0)-np.diff(Ex, axis=1)]


def div(f):
    return np.diff(f[0], axis=0)+np.diff(f[1], axis=1)+np.diff(f[2], axis=2)


def fmax(f):
    """Largest magnitude over the three face arrays, per flow."""
    return np.max([np.abs(a).max(axis=(0, 1, 2)) for a in f], 0)


def zero_cells(phi):
    """Cells whose six faces carry no flux in any flow."""
    a = [np.abs(p).max(-1) for p in phi]
    return (a[0][1:]+a[0][:-1]+a[1][:, 1:]+a[1][:, :-1]+a[2][:, :, 1:]+a[2][:, :, :-1]) == 0


# ---------------------------------------------------------------- strip integral
def strips(phi, xa, xb, na, nb, T, m, zc=None, reach=None, chunk=20000):
    """A_e for edges xa->xb with node normals na, nb and strip length T; phi = 3 face arrays with a trailing flow axis.
    Exact in t (split at every cell crossing, quadratic per piece), Gauss m points in alpha.
    reach: mask of edges over which the furthest touched non-zero cell (layers from the edge) is recorded."""
    K = phi[0].shape[-1]; n = (phi[1].shape[0], phi[0].shape[1], phi[0].shape[2])
    flat = [p.reshape(-1, K) for p in phi]
    stride = [phi[d].shape[1]*phi[d].shape[2] if d == 0 else (phi[d].shape[2] if d == 1 else 1) for d in range(3)]
    al, wa = gauss01(m) if np.isscalar(m) else m
    m = len(al); E = len(xa); out = np.zeros((E, K)); info = {"endbad": 0, "rays": 0, "reach": np.zeros(3, int)}
    step = max(1, chunk//m)
    for i0 in range(0, E, step):
        s = slice(i0, i0+step); e = len(xa[s]); R = e*m
        P = (xa[s][:, None, :]*(1-al)[None, :, None]+xb[s][:, None, :]*al[None, :, None]).reshape(R, 3)
        N = (na[s][:, None, :]*(1-al)[None, :, None]+nb[s][:, None, :]*al[None, :, None]).reshape(R, 3)
        D = np.repeat(xb[s]-xa[s], m, 0); E1 = np.repeat(nb[s]-na[s], m, 0); TT = np.repeat(T[s], m)
        ts = [np.zeros((R, 1))]
        for d in range(3):
            Nd = N[:, d]; end = P[:, d]-TT*Nd
            k0 = np.floor(np.minimum(P[:, d], end))+1; k1 = np.ceil(np.maximum(P[:, d], end))-1
            cnt = np.where(Nd != 0, np.maximum(k1-k0+1, 0), 0).astype(int); nmax = cnt.max(initial=0)
            if nmax:
                j = np.arange(nmax)
                t = (P[:, d, None]-(k0[:, None]+j))/np.where(Nd != 0, Nd, 1.0)[:, None]
                ts.append(np.where(j < cnt[:, None], t, TT[:, None]))
        ts.append(TT[:, None]); ts = np.sort(np.clip(np.concatenate(ts, 1), 0.0, TT[:, None]), 1)
        dt = np.diff(ts, axis=1); r, p = np.nonzero(dt > 1e-12)
        if zc is not None:
            live = TT > 0
            ie = np.floor(P[live]-TT[live, None]*N[live]).astype(int)
            info["rays"] += int(live.sum()); info["endbad"] += int((~zc[ie[:, 0], ie[:, 1], ie[:, 2]]).sum())
        if not len(r): continue
        h = dt[r, p]; tm = ts[r, p]+0.5*h
        Nr = N[r]; X = P[r]-tm[:, None]*Nr; ic = np.floor(X).astype(int)
        assert ic.min() >= 0 and (ic.max(0) < np.array(n)).all(), "strip leaves the box"
        xi = X-ic
        M = np.cross(Nr, D[r]-tm[:, None]*E1[r]); dM = -h[:, None]*np.cross(Nr, E1[r])
        val = np.zeros((len(r), K))
        for d in range(3):
            lin = np.ravel_multi_index((ic[:, 0], ic[:, 1], ic[:, 2]), phi[d].shape[:3])
            lo = flat[d][lin]; de = flat[d][lin+stride[d]]-lo
            val += (lo+de*xi[:, d, None])*M[:, d, None]+de*(-h*Nr[:, d]*dM[:, d]/12)[:, None]
        val *= h[:, None]
        u, start = np.unique(r, return_index=True)
        G = np.zeros((R, K)); G[u] = np.add.reduceat(val, start, axis=0)
        out[s] = (G.reshape(e, m, K)*wa[None, :, None]).sum(1)
        if reach is not None and zc is not None:
            er = r//m; sel = reach[s][er] & ~zc[ic[:, 0], ic[:, 1], ic[:, 2]]
            if sel.any():
                a = xa[s][er[sel]]; b = xb[s][er[sel]]
                dist = np.maximum(a-ic[sel], ic[sel]+1-b)
                info["reach"] = np.maximum(info["reach"], np.ceil(dist.max(0)-1e-9).astype(int))
    return out, info


def edge_list(need, d, normals, eta, depth=DEPTH, T=None):
    idx = np.argwhere(need); jdx = idx.copy(); jdx[:, d] += 1
    ta, tb = tuple(idx.T), tuple(jdx.T)
    Te = np.maximum(0.0, np.maximum(eta[ta], eta[tb])+depth) if T is None else np.full(len(idx), T)
    return idx.astype(float), jdx.astype(float), normals[ta], normals[tb], Te, ta


def edge_field(phi, need, normals, eta, m, zc=None, reach=None, depth=DEPTH, T=None):
    """A on the needed edges (zero elsewhere), per axis."""
    n = (phi[1].shape[0], phi[0].shape[1], phi[0].shape[2]); K = phi[0].shape[-1]
    E = []; info = {"endbad": 0, "rays": 0, "reach": np.zeros(3, int)}
    for d in range(3):
        xa, xb, na, nb, Te, ta = edge_list(need[d], d, normals, eta, depth, T)
        rule = split_rule(na[0], d, Te.max()) if (isinstance(m, str) and len(Te)) else m
        A, inf = strips(phi, xa, xb, na, nb, Te, rule, zc=zc, reach=None if reach is None else reach[d][ta])
        F = np.zeros(eshape(n, d)+(K,)); F[ta] = A; E.append(F)
        for k in ("endbad", "rays"): info[k] += inf[k]
        info["reach"] = np.maximum(info["reach"], inf["reach"])
    return E, info


def split_rule(n, d, Tmax):
    """Extra diagnostic, constant normal: alpha split where crossing order changes along an edge of axis d, 2-point Gauss per part."""
    br = [0.0, 1.0]
    for e in range(3):
        if e != d and n[e] != 0:
            k = np.arange(-int(Tmax*abs(n[e]))-2, int(Tmax*abs(n[e]))+3)
            br += list(np.mod(n[d]*k/n[e], 1.0))
    br = np.unique(np.round(br, 13)); g, w = gauss01(2); h = np.diff(br)
    return (br[:-1, None]+h[:, None]*g).ravel(), (h[:, None]*w).ravel()


# ---------------------------------------------------------------- dry-edge step
def walk(start, normals, eta):
    """Paths from liquid nodes to a deep node along the axis of the largest |n| of each node passed: parent map."""
    par = {}
    for node in start:
        a = tuple(int(q) for q in node); hops = 0
        while a not in par:
            if eta[a] < -ROOT: break
            k = int(np.argmax(np.abs(normals[a]))); s = 1 if normals[a][k] > 0 else -1
            b = list(a); b[k] -= s; b = tuple(b)
            par[a] = (b, k, s); a = b; hops += 1
            assert hops < 60, "dry walk does not reach a deep node"
    return par


def walk_edges(par, need):
    for a, (b, k, s) in par.items():
        need[k][b if s > 0 else a] = True


def gauge(par, E, nshape, K):
    """c = sum of A along the dry path from the deep node; zero at gas nodes (not in par)."""
    c = np.zeros(nshape+(K,)); done = set(); steps = {}
    for a in par:
        chain = []
        while a in par and a not in done:
            chain.append(a); a = par[a][0]
        base = steps.get(a, 0)
        for q in reversed(chain):
            b, k, s = par[q]
            c[q] = c[b]+(E[k][b] if s > 0 else -E[k][q])
            base += 1; steps[q] = base; done.add(q)
    return c


def grad(c):
    return [np.diff(c, axis=0), np.diff(c, axis=1), np.diff(c, axis=2)]


def block(a, lo, size, kind, d):
    """Slice of the central box out of an edge (kind 'e'), face ('f') or node ('n') array."""
    s = []
    for q in range(3):
        extra = 1 if (kind == "n" or (kind == "e" and q != d) or (kind == "f" and q == d)) else 0
        s.append(slice(lo[q], lo[q]+size[q]+extra))
    return a[tuple(s)]


def node_to_edge(v, d):
    """End values of a node array on the edges of axis d."""
    n = v.shape[d]
    return np.take(v, range(n-1), axis=d), np.take(v, range(1, n), axis=d)


def node_to_face(v, d):
    """Values of a node array at the four corners of the faces normal to d, stacked on a last axis."""
    q = [i for i in range(3) if i != d]
    out = []
    for i in (0, 1):
        for j in (0, 1):
            s = [slice(None)]*3
            s[q[0]] = slice(i, v.shape[q[0]]-1+i); s[q[1]] = slice(j, v.shape[q[1]]-1+j)
            out.append(v[tuple(s)])
    return np.stack(out, -1)


def face_edges(Ed, d):
    """The four edge values of every face normal to d, stacked on a last axis."""
    q = [i for i in range(3) if i != d]; out = []
    for own, oth in ((q[0], q[1]), (q[1], q[0])):
        for j in (0, 1):
            s = [slice(None)]*3; s[oth] = slice(j, Ed[own].shape[oth]-1+j)
            out.append(Ed[own][tuple(s)])
    return np.stack(out, -1)


def vp_of(eta_mid):
    return np.where(eta_mid <= 2, 1.0, np.where(eta_mid >= 4, 0.0, 0.5*(1+np.cos(np.pi*(eta_mid-2)/2))))


def face_sets(cen_eta, eta_nodes_c, inter_cells, wet):
    """Masks per face direction: faces of interfacial cells, all edges at eta<=2, ramp (centre 2<eta<4), all wet."""
    out = {"int": [], "near": [], "ramp": [], "wet": []}
    mid = [0.5*sum(node_to_edge(eta_nodes_c, d)) for d in range(3)]
    for d in range(3):
        fwet = face_edges(wet, d).any(-1)
        pad = [(0, 0)]*3; pad[d] = (1, 1); ic = np.pad(inter_cells, pad)
        s0 = [slice(None)]*3; s1 = [slice(None)]*3; s0[d] = slice(0, -1); s1[d] = slice(1, None)
        out["int"].append((ic[tuple(s0)] | ic[tuple(s1)]) & fwet)
        out["near"].append((face_edges(mid, d) <= 2).all(-1) & fwet)
        fc = node_to_face(eta_nodes_c, d).mean(-1)
        out["ramp"].append((fc > 2) & (fc < 4) & fwet)
        out["wet"].append(fwet)
    return out


def err_norm(err, ref, sets):
    """rms and max of err over a face set, relative to rms of ref there; per flow."""
    e = np.concatenate([err[d][sets[d]] for d in range(3)]); r = np.concatenate([ref[d][sets[d]] for d in range(3)])
    nr = np.sqrt((r**2).mean(0))
    return np.sqrt((e**2).mean(0))/nr, np.abs(e).max(0)/nr


def corrections(A, c, Aex, phi, phiex, dry, vp, sets, fields):
    """A2/A3 errors for the zeroed and the gauged edge field; returns dict and the net flux change."""
    out = {}; net = 0.0
    g = grad(c)
    Ap = [A[d]-g[d] for d in range(3)]
    Az = [np.where(dry[d][..., None], 0.0, A[d]) for d in range(3)]
    for tag, Av in (("zeroed", Az), ("gauged", Ap)):
        cor = curl([vp[d][..., None]*(Aex[d]-Av[d]) for d in range(3)])
        err = [phi[d]+cor[d]-phiex[d] for d in range(3)]
        net = max(net, np.abs(div(cor)).max()/fmax(phi).max())
        for s in fields:
            out[(tag, s)] = err_norm(err, phiex, sets[s])
    return out, net, Ap


# ================================================================ check A: flat interface
NL = 3; LUI = (0.5, 1.5, 4.0)
NC, PAD = 14, 12


def normals_A():
    rng = np.random.default_rng(11)
    v = rng.standard_normal((12, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    extra = np.array([[0, 0, 1], [0, 1/np.sqrt(2), 1/np.sqrt(2)], np.ones(3)/np.sqrt(3)])
    return np.vstack([v, extra])


def job_A(i):
    n = normals_A()[i]; rng = np.random.default_rng(100+i)
    x0 = PAD+NC/2+rng.uniform(-0.5, 0.5, 3)
    h = np.zeros(3); h[np.argmin(np.abs(n))] = 1.0
    t1 = h-(h@n)*n; t1 /= np.linalg.norm(t1); t2 = np.cross(n, t1)
    an = rng.uniform(0, 2*np.pi); us = np.array([np.cos(an), np.sin(an)])
    q = rng.standard_normal(3); La = np.array([[q[0], q[1]], [q[1], q[2]]]); La *= 0.2/np.linalg.norm(La)
    nc = (NC+2*PAD,)*3
    X = np.stack(np.meshgrid(*[np.arange(k+1.0) for k in nc], indexing="ij"), -1)
    eta = (X-x0)@n; eta[np.abs(eta) < 1e-11] = 0.0
    normals = np.broadcast_to(n, X.shape)
    # exact edge values over the gas part of every edge
    gx, gw = gauss01(12); Aex = []; mids = []; wet = []; ends = []
    for d in range(3):
        ea, eb = node_to_edge(eta, d); xa = node_to_edge(X[..., 0], d)[0].copy()
        xa = np.stack([node_to_edge(X[..., k], d)[0] for k in range(3)], -1)
        w = (ea > 0) | (eb > 0)
        cut = np.where((ea > 0) != (eb > 0), ea/np.where(ea != eb, ea-eb, 1.0), 0.0)
        s0 = np.where(ea > 0, 0.0, cut); s1 = np.where(eb > 0, 1.0, cut); s1 = np.where(w, s1, 0.0); s0 = np.where(w, s0, 0.0)
        F = np.zeros(ea.shape+(NL,))
        iw = np.nonzero(w); P0 = xa[iw]; L = (s1-s0)[iw]
        acc = np.zeros((len(L), NL))
        mt = np.array([t1@np.cross(n, np.eye(3)[d]), t2@np.cross(n, np.eye(3)[d])])
        for g, ww in zip(gx, gw):
            P = P0.copy(); P[:, d] += s0[iw]+L*g
            y = P-x0; et = y@n; s = np.stack([y@t1, y@t2], -1)
            amp = (us+s@La)@mt
            for l, li in enumerate(LUI):
                acc[:, l] += ww*amp*Ith(et*li)/li
        F[iw] = acc*L[:, None]
        Aex.append(F); mids.append(0.5*(ea+eb)); wet.append(w); ends.append((ea, eb))
    # interfacial cells and their edges
    cmin = np.full(nc, np.inf); cmax = -cmin
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                v = eta[a:a+nc[0], b:b+nc[1], c:c+nc[2]]; cmin = np.minimum(cmin, v); cmax = np.maximum(cmax, v)
    inter = (cmin < 0) & (cmax > 0)
    iedge = []
    for d in range(3):
        q_ = [k for k in range(3) if k != d]; mk = np.zeros(eshape(nc, d), bool)
        for a in (0, 1):
            for b in (0, 1):
                s = [slice(0, nc[0]), slice(0, nc[1]), slice(0, nc[2])]; s[q_[0]] = slice(a, a+nc[q_[0]]); s[q_[1]] = slice(b, b+nc[q_[1]])
                mk[tuple(s)] |= inter
        iedge.append(mk)
    # solver edge fields S1, S2, S3 and their fluxes
    S2 = [np.where(iedge[d][..., None], 0.25*Aex[d], Aex[d]) for d in range(3)]
    S3 = []
    for d in range(3):
        pert = rng.uniform(-0.1, 0.1, Aex[d].shape)*(np.abs(Aex[d])+0.05)
        S3.append(S2[d]+np.where((wet[d] & (mids[d] < 3))[..., None], pert, 0.0))
    phi = curl([np.concatenate([Aex[d], S2[d], S3[d]], -1) for d in range(3)])
    zc = zero_cells(phi)
    # central box and the edges of the dry walks
    lo = (PAD,)*3; size = (NC,)*3
    need = [np.zeros(eshape(nc, d), bool) for d in range(3)]
    for d in range(3): block(need[d], lo, size, "e", d)[...] = True
    liq = np.argwhere(block(eta, lo, size, "n", 0) <= 0)+PAD
    par = walk(liq, normals, eta); walk_edges(par, need)
    wetR = [np.zeros_like(need[d]) for d in range(3)]; dryR = [np.zeros_like(need[d]) for d in range(3)]
    for d in range(3):
        block(wetR[d], lo, size, "e", d)[...] = block(wet[d] & (mids[d] < 4), lo, size, "e", d)
        dryR[d][...] = need[d] & ~wet[d]
    eta_c = block(eta, lo, size, "n", 0)
    Aex_c = [block(Aex[d], lo, size, "e", d) for d in range(3)]
    wet_c = [block(wet[d], lo, size, "e", d) for d in range(3)]
    dry = [~w for w in wet_c]
    vp = [np.where(wet_c[d], vp_of(block(mids[d], lo, size, "e", d)), 0.0) for d in range(3)]
    phi_c = [block(phi[d], lo, size, "f", d) for d in range(3)]
    phiex = [np.tile(a[..., :NL], 3) for a in phi_c]
    sets = face_sets(None, eta_c, block(inter, lo, size, "c", 0), wet_c)
    res = {"i": i, "n": n, "A1": {}, "A1p": {}, "dryres": {}, "cor": {}, "net": 0.0}
    mx = fmax(phi_c)
    for m in MS+("split",):
        E, info = edge_field(phi, need, normals, eta, m, zc=zc)
        c = gauge(par, E, eta.shape, 3*NL)
        A = [block(E[d], lo, size, "e", d) for d in range(3)]
        cc = block(c, lo, size, "n", 0)
        cor, net, Ap = corrections(A, cc, [np.tile(a, 3) for a in Aex_c], phi_c, phiex, dry, vp, sets, ("int", "near", "ramp"))
        cu = curl(A); cp = curl(Ap)
        res["A1"][m] = fmax([cu[d]-phi_c[d] for d in range(3)])/mx
        res["A1p"][m] = fmax([cp[d]-phi_c[d] for d in range(3)])/mx
        res["dryres"][m] = max(np.abs(np.where(dry[d][..., None], Ap[d], 0.0)).max() for d in range(3))/mx.max()
        res["cor"][m] = cor; res["net"] = max(res["net"], net)
        res["endbad"] = res.get("endbad", 0)+info["endbad"]; res["rays"] = res.get("rays", 0)+info["rays"]
        if m == 4:
            _, iw_ = edge_field(phi, wetR, normals, eta, m, zc=zc, reach=wetR)
            _, id_ = edge_field(phi, dryR, normals, eta, m, zc=zc, reach=dryR)
            res["reach_wet"] = iw_["reach"]; res["reach_dry"] = id_["reach"]
            hop = 0
            for a in par:
                if not all(lo[k] <= a[k] <= lo[k]+NC for k in range(3)): continue
                h_ = 0; b = a
                while b in par and any(np.abs(E[d][tuple(np.subtract(b, np.eye(3, dtype=int)[d]*s))]).max() > 0 for d in range(3) for s in (0, 1)):
                    b = par[b][0]; h_ += 1
                hop = max(hop, h_)
            res["hops"] = hop
            E2, _ = edge_field(phi, need, normals, eta, m, depth=DEPTH+2.0)
            res["Tdep"] = max(np.abs(E2[d]-E[d])[need[d]].max() for d in range(3))/mx.max()
    return res


def sign_check():
    """w=(1,0,0) above z=0, normal (0,0,1): y edge at height eta must give (U x n).dl = -eta."""
    nc = (4, 4, 8); z0 = 3
    phi = [np.zeros((5, 4, 8, 1)), np.zeros((4, 5, 8, 1)), np.zeros((4, 4, 9, 1))]
    phi[0][:, :, z0:] = 1.0
    xa = np.array([[2.0, 1.0, z0+2.0]]); xb = xa+[0, 1, 0]; nn = np.array([[0.0, 0.0, 1.0]])
    A, _ = strips(phi, xa, xb, nn, nn, np.array([4.0]), 4)
    return float(A[0, 0])


def run_A():
    t0 = time.time(); out = []
    with Pool(NPROC) as p: res = p.map(job_A, range(15), chunksize=1)
    pickle.dump(res, open(HERE+"/resA.pkl", "wb"))
    out.append("== A. flat interface, 3D, box %d^3 (padded by %d for the strips), 15 normals; every entry is the max over the normals" % (NC, PAD))
    out.append("check A: sign, w=(1,0,0) above z=0, y edge at eta=2: A_e = %.12f ((U x n).dl = -2; SPEC 1 formula as written gives +2)" % sign_check())
    out.append("check A: strip ends in a cell with a non-zero face: %d of %d rays; max change of A when T is 2 longer: %.1e (rel. max|phi|)" % (sum(r["endbad"] for r in res), sum(r["rays"] for r in res), max(r["Tdep"] for r in res)))
    mx = lambda f: np.max([f(r) for r in res], 0)
    out.append("('split' = extra, not in SPEC: alpha integral cut where the order of the cell crossings changes, 2-point Gauss per part)")
    out.append("A1  max|curl A - phi|/max|phi|        flow   1/lu     "+"  ".join("m=%-7d" % m for m in MS)+"  split")
    for key, lab in (("A1", "A_e"), ("A1p", "A'")):
        for s, sn in enumerate(("S1", "S2", "S3")):
            for l, li in enumerate(LUI):
                out.append("    %-30s %-6s %-6g " % (lab, sn, li)+"  ".join("%.2e " % mx(lambda r: r[key][m])[3*s+l] for m in MS+("split",)))
    out.append("    max over normals, flows: median over the 15 normals "+"  ".join("%.2e " % np.median([r["A1"][m].max() for r in res]) for m in MS+("split",)))
    out.append("    per normal at m=16 (12 random, (001), (011), (111)): "+" ".join("%.0e" % r["A1"][16].max() for r in res))
    out.append("    max|A'| on dry edges/max|phi|: "+"  ".join("m=%s %.2e" % (m, max(r["dryres"][m] for r in res)) for m in MS+("split",)))
    out.append("A2  error of phi_c on faces, over rms phi_exact of the set; rms / max (max over the normals)")
    out.append("    flow 1/lu  set    |      zeroed A, m=4       gauged A', m=4      gauged A', m=8      gauged A', m=16     gauged A', split")
    for s, sn in ((1, "S2"), (2, "S3")):
        for l, li in enumerate(LUI):
            for st, lab in (("int", "interf"), ("near", "eta<=2")):
                cells = []
                for tag, m in (("zeroed", 4), ("gauged", 4), ("gauged", 8), ("gauged", 16), ("gauged", "split")):
                    a = mx(lambda r: r["cor"][m][(tag, st)][0])[3*s+l]; b = mx(lambda r: r["cor"][m][(tag, st)][1])[3*s+l]
                    cells.append("%.2e /%.2e" % (a, b))
                out.append("    %-4s %-5g %-6s | " % (sn, li, lab)+"   ".join(cells))
    out.append("    max net flux change of a cell/max|phi|: %.1e" % max(r["net"] for r in res))
    out.append("A3  S1 (exact flux), ramp faces 2<eta<4: spurious error of phi_c over rms phi_exact there; rms / max (max over normals)")
    out.append("    1/lu  |      zeroed A, m=4       gauged A', m=4      gauged A', m=16     gauged A', split  | median over normals of rms, split")
    for l, li in enumerate(LUI):
        cells = []
        for tag, m in (("zeroed", 4), ("gauged", 4), ("gauged", 16), ("gauged", "split")):
            cells.append("%.2e /%.2e" % (mx(lambda r: r["cor"][m][(tag, "ramp")][0])[l], mx(lambda r: r["cor"][m][(tag, "ramp")][1])[l]))
        out.append("    %-5g | " % li+"   ".join(cells)+"   | %.2e" % np.median([r["cor"]["split"][("gauged", "ramp")][0][l] for r in res]))
    out.append("A4  furthest non-zero cell touched, in cell layers from the edge (x y z), max over normals")
    out.append("    strips of wet edges with eta<4: %s   strips of the dry edges used (central + walk): %s   walk steps to a node with all A=0: %d" % (mx(lambda r: r["reach_wet"]), mx(lambda r: r["reach_dry"]), max(r["hops"] for r in res)))
    out.append("    per normal (wet edges, max of x,y,z): "+" ".join("%d" % r["reach_wet"].max() for r in res))
    out.append("(A run time %.0f s)" % (time.time()-t0))
    save("A", out)


def save(tag, out):
    s = "\n".join(out)+"\n"
    open(HERE+"/res_%s.txt" % tag, "w").write(s); print(s, flush=True)


# ================================================================ check C: 2D rays against the stream function
def ray2d(G, phix, phiy, P, n, T):
    """int_0^T w x n dt along X=P-t n; returns value and the cells crossed (index coordinates)."""
    ts = [0.0, T]
    for d in range(2):
        if n[d] != 0:
            a, b = sorted((P[d], P[d]-T*n[d]))
            ts += [(P[d]-k)/n[d] for k in range(int(np.floor(a))+1, int(np.ceil(b)))]
    ts = np.unique(np.clip(ts, 0, T))
    h = np.diff(ts); tm = ts[:-1]+0.5*h; X = P-tm[:, None]*n; ic = np.floor(X).astype(int); xi = X-ic
    i, j = ic[:, 0], ic[:, 1]
    wx = phix[i, j]*(1-xi[:, 0])+phix[i+1, j]*xi[:, 0]
    wy = phiy[i, j]*(1-xi[:, 1])+phiy[i, j+1]*xi[:, 1]
    cells = i[h > 1e-10]*G.ny+j[h > 1e-10]
    return float(((wx*n[1]-wy*n[0])*h).sum()), cells


def job_C(key):
    import modflux as mf
    o = mf.o
    flow, r, A, k = key
    fl, G = o.setup(flow, r, A, o.offsets(A)[k])
    N = mf.Nodes(G); lo = G.xc[0]-0.5; X = N.x-lo
    okcell = G.reg | ~G.gas
    out = []
    for b in mf.BB:
        vel, flag, dv = mf.ns_vel(G, fl, key, b); phi = vel*G.w
        psi, res, liq = N.psi_solver(phi)
        phix = phi[:G.nfx].reshape(G.nx+1, G.ny); phiy = phi[G.nfx:].reshape(G.nx, G.ny+1)
        zc = (np.abs(phix[1:])+np.abs(phix[:-1])+np.abs(phiy[:, 1:])+np.abs(phiy[:, :-1])).ravel() == 0
        sel = np.where(N.seen & (N.eta > 0) & (N.eta < 4))[0]
        dmax = 0.0; pmax = 0.0; nuse = 0; nskip = 0; endbad = 0
        for a in sel:
            val, cells = ray2d(G, phix, phiy, X[a], G.n, N.eta[a]+DEPTH)
            if not okcell[cells].all():
                nskip += 1; continue
            e = np.floor(X[a]-(N.eta[a]+DEPTH)*G.n).astype(int); endbad += int(not zc[e[0]*G.ny+e[1]])
            nuse += 1; dmax = max(dmax, abs(val-psi[a])); pmax = max(pmax, abs(psi[a]))
        out.append((flow, r, A, k, b, dmax/pmax, nuse, nskip, endbad, res, dv, flag))
    return out


def run_C():
    import modflux as mf
    t0 = time.time(); os.makedirs(mf.CACHE, exist_ok=True)
    jobs = mf.jobs_all()
    with Pool(NPROC) as p: res = [x for q in p.map(job_C, jobs, chunksize=1) for x in q]
    out = ["== C. 2D: ray value int w x n dt against psi (sum of the solver's fluxes), gas nodes 0<eta<4; %d geometries x b in {0, 0.25}" % len(jobs),
           "flow  b     | max |ray-psi|/max|psi|   median over geometries   nodes used   skipped (ray leaves region)"]
    for flow in ("S", "P"):
        for b in mf.BB:
            q = [x for x in res if x[0] == flow and x[4] == b]
            out.append("%-5s %-5g | %.2e                 %.2e                 %-10d   %d" % (flow, b, max(x[5] for x in q), np.median([x[5] for x in q]), sum(x[6] for x in q), sum(x[7] for x in q)))
    out.append("check C: rays ending in a cell with non-zero flux: %d; path independence of psi (max): %.1e; max |div| of the solver fluxes: %.1e; NS runs with a flag: %d" % (sum(x[8] for x in res), max(x[9] for x in res), max(x[10] for x in res), sum(bool(x[11]) for x in res)))
    out.append("(C run time %.0f s)" % (time.time()-t0))
    save("C", out)


# ================================================================ check B: sphere
RS_, HALF = 5.0, 12
AX = np.array([-1.0, 0.0, 0.0])   # from the centre to the front stagnation point


def K_table():
    """K(eta)=int_0^eta (R+x) h psi(x) dx for lu=1, h of F4."""
    x = np.linspace(0.0, 30.0, 6001); g, w = gauss01(8); dx = x[1]-x[0]
    p = x[:-1, None]+dx*g[None, :]
    f = (RS_+p)*(2/3)*(1+RS_**3/(2*(RS_+p)**3))*Th(p)
    return x, np.concatenate([[0.0], np.cumsum(f@w*dx)])


def K_of(eta):
    """Table value at the last node plus a Gauss rule over the remainder."""
    x, K = K_table(); e = np.maximum(eta, 0.0)
    j = np.minimum((e/x[1]).astype(int), len(x)-2); g, w = gauss01(8); r = e-x[j]
    p = x[j][..., None]+r[..., None]*g
    f = (RS_+p)*(2/3)*(1+RS_**3/(2*(RS_+p)**3))*Th(p)
    return K[j]+r*(f@w)


def Avec(P, c):
    """Exact vector potential -1.5 K(eta)/(R+eta) (e_axis x rhat), zero inside."""
    y = P-c; rr = np.sqrt((y**2).sum(-1)); eta = rr-RS_
    return np.where(eta[..., None] > 0, -1.5*(K_of(eta)/rr**2)[..., None]*np.cross(AX, y), 0.0)


def u_exact(P, c):
    """Velocity of the same flow, for the check of the edge values: curl of Avec by central differences."""
    e = 1e-5; J = [(Avec(P+e*np.eye(3)[k], c)-Avec(P-e*np.eye(3)[k], c))/(2*e) for k in range(3)]
    return np.stack([J[1][..., 2]-J[2][..., 1], J[2][..., 0]-J[0][..., 2], J[0][..., 1]-J[1][..., 0]], -1)


def job_B(args):
    i, tilt = args
    rng = np.random.default_rng(200+i)
    nc = (2*HALF,)*3; c = HALF+rng.uniform(-0.5, 0.5, 3)
    X = np.stack(np.meshgrid(*[np.arange(k+1.0) for k in nc], indexing="ij"), -1)
    rr = np.sqrt(((X-c)**2).sum(-1)); eta = rr-RS_
    normals = (X-c)/rr[..., None]
    if tilt:
        v = rng.standard_normal(X.shape); v -= (v*normals).sum(-1)[..., None]*normals; v /= np.linalg.norm(v, axis=-1)[..., None]
        a = np.radians(tilt); normals = np.cos(a)*normals+np.sin(a)*v
    # exact edge values over the part of each edge outside the sphere (split at the crossings)
    gx, gw = gauss01(12); Aex = []; wet = []; mids = []
    for d in range(3):
        xa = np.stack([node_to_edge(X[..., k], d)[0] for k in range(3)], -1)
        ea, eb = node_to_edge(eta, d); w = (ea > 0) | (eb > 0)
        iw = np.nonzero(w); P0 = xa[iw]-c
        b = P0[:, d]; q = (P0**2).sum(1)-b**2; disc = RS_**2-q; sq = np.sqrt(np.maximum(disc, 0.0))
        r0 = np.clip(np.where(disc > 0, -b-sq, 1.0), 0, 1); r1 = np.clip(np.where(disc > 0, -b+sq, 1.0), 0, 1)
        acc = np.zeros(len(b))
        for s0, s1 in ((np.zeros(len(b)), r0), (r1, np.ones(len(b)))):
            for g, ww in zip(gx, gw):
                P = xa[iw].copy(); P[:, d] += s0+(s1-s0)*g
                acc += ww*(s1-s0)*Avec(P, c)[:, d]
        F = np.zeros(ea.shape+(1,)); F[iw] = acc[:, None]
        Aex.append(F); wet.append(w); mids.append(np.sqrt(((xa+0.5*np.eye(3)[d]-c)**2).sum(-1))-RS_)
    cmin = np.full(nc, np.inf)
    for a in (0, 1):
        for b_ in (0, 1):
            for e_ in (0, 1): cmin = np.minimum(cmin, eta[a:a+nc[0], b_:b_+nc[1], e_:e_+nc[2]])
    near = np.clip(c, X[:-1, :-1, :-1], X[1:, 1:, 1:])-c
    dmin = np.sqrt((near**2).sum(-1))
    cmax = np.full(nc, -np.inf)
    for a in (0, 1):
        for b_ in (0, 1):
            for e_ in (0, 1): cmax = np.maximum(cmax, eta[a:a+nc[0], b_:b_+nc[1], e_:e_+nc[2]])
    inter = (dmin < RS_) & (cmax > 0)
    iedge = []
    for d in range(3):
        q_ = [k for k in range(3) if k != d]; mk = np.zeros(eshape(nc, d), bool)
        for a in (0, 1):
            for b_ in (0, 1):
                s = [slice(0, nc[0]), slice(0, nc[1]), slice(0, nc[2])]; s[q_[0]] = slice(a, a+nc[q_[0]]); s[q_[1]] = slice(b_, b_+nc[q_[1]])
                mk[tuple(s)] |= inter
        iedge.append(mk)
    S2 = [np.where(iedge[d][..., None], 0.25*Aex[d], Aex[d]) for d in range(3)]
    phi = curl([np.concatenate([Aex[d], S2[d]], -1) for d in range(3)])
    zc = zero_cells(phi)
    need = [mids[d] < 5.5 for d in range(3)]
    ends = [node_to_edge(np.arange(X[..., 0].size).reshape(X.shape[:3]), d) for d in range(3)]
    nodes = np.unique(np.concatenate([np.concatenate([ends[d][0][need[d]], ends[d][1][need[d]]]) for d in range(3)]))
    nodes = np.array(np.unravel_index(nodes, eta.shape)).T
    liq = nodes[eta[tuple(nodes.T)] <= 0]
    par = walk(liq, normals, eta)
    bad_path = sum(int(wet[k][b if s > 0 else a]) for a, (b, k, s) in par.items())
    walk_edges(par, need)
    dry = [~w for w in wet]
    vp = [np.where(wet[d], vp_of(mids[d]), 0.0) for d in range(3)]
    phiex = [np.tile(a[..., :1], 2) for a in phi]
    sets = face_sets(None, eta, inter, wet)
    mid = [mids[d] for d in range(3)]
    inner = [(face_edges(mid, d) < 5).all(-1) for d in range(3)]
    res = {"i": i, "tilt": tilt, "A1": {}, "A1p": {}, "cor": {}, "gap": {}, "dryres": {}, "bad_path": bad_path, "net": 0.0}
    for d in range(3):
        for s in ("int", "near", "ramp"): sets[s][d] &= inner[d]
    mx = fmax(phi)
    for m in MS:
        E, info = edge_field(phi, need, normals, eta, m, zc=zc)
        cc = gauge(par, E, eta.shape, 2)
        g = grad(cc)
        # only faces whose edges were all computed are compared
        cor, net, Ap = corrections(E, cc, [np.tile(a, 2) for a in Aex], phi, phiex, dry, [vp[d]*need[d] for d in range(3)], sets, ("int", "near", "ramp"))
        cu = curl(E); cp = curl(Ap)
        res["A1"][m] = np.max([np.abs((cu[d]-phi[d])[inner[d]]).max(0) for d in range(3)], 0)/mx
        res["A1p"][m] = np.max([np.abs((cp[d]-phi[d])[inner[d]]).max(0) for d in range(3)], 0)/mx
        sel = [wet[d] & (mids[d] < 4) for d in range(3)]
        amax = np.max([np.abs(Aex[d][sel[d]]).max() for d in range(3)])
        res["gap"][m] = np.max([np.abs(Ap[d] - np.tile(Aex[d], 2))[sel[d]].max(0) for d in range(3)], 0)/amax
        res["dryres"][m] = max(np.abs(np.where((dry[d] & (mids[d] < 4))[..., None], Ap[d], 0.0)).max() for d in range(3))/mx.max()
        res["cor"][m] = cor; res["net"] = max(res["net"], net)
        res["endbad"] = res.get("endbad", 0)+info["endbad"]; res["rays"] = res.get("rays", 0)+info["rays"]
        res["dryraw"] = max(np.abs(np.where((dry[d] & (mids[d] < 4))[..., None], E[d], 0.0)).max() for d in range(3))/mx.max()
        if m == 16:
            # extra: A_e against Aex-(h_b-h_a), h = line integral of the exact potential along the node ray
            gq, wq = gauss01(400)
            tt = np.maximum(eta, 0.0)+DEPTH; h_ = np.zeros(eta.shape)
            for a, wa in zip(gq, wq):
                h_ += wa*tt*(Avec(X-(a*tt)[..., None]*normals, c)*normals).sum(-1)
            gh = grad(h_)
            res["hid"] = max(np.abs(E[d][..., 0]-(Aex[d][..., 0]-gh[d]))[sel[d]].max() for d in range(3))/amax
    # extra: more alpha points for A1
    for m in (64, 256):
        E, _ = edge_field(phi, need, normals, eta, m)
        cu = curl(E)
        res["A1"][m] = np.max([np.abs((cu[d]-phi[d])[inner[d]]).max(0) for d in range(3)], 0)/mx
    # edge values against the flux of the exact velocity through a few whole gas faces
    f0 = np.argwhere((node_to_face(eta, 0) > 0.3).all(-1) & (node_to_face(eta, 0) < 3).all(-1))
    f0 = f0[rng.choice(len(f0), 40, replace=False)]
    g6, w6 = gauss01(8); acc = 0.0
    for a, wa in zip(g6, w6):
        for b_, wb in zip(g6, w6):
            acc = acc+wa*wb*u_exact(f0+np.array([0.0, a, b_]), c)[:, 0]
    res["curlchk"] = float(np.abs(acc-phi[0][tuple(f0.T)+(0,)]).max()/mx[0])
    return res


def run_B():
    t0 = time.time()
    jobs = [(i, t) for t in (0.0, 5.0) for i in range(4)]
    with Pool(NPROC) as p: res = p.map(job_B, jobs, chunksize=1)
    pickle.dump(res, open(HERE+"/resB.pkl", "wb"))
    out = ["== B. sphere R=5 at rest, 4 random centres; every entry is the max over the centres",
           "check B: phi (curl of the edge values) against int u.e_x over 40 whole gas faces: %.1e (rel. max|phi|)" % max(r["curlchk"] for r in res),
           "check B: strip ends in a cell with a non-zero face: %d of %d rays; wet edges on the dry walks: %d" % (sum(r["endbad"] for r in res), sum(r["rays"] for r in res), sum(r["bad_path"] for r in res))]
    for tilt, lab in ((0.0, "(i) radial normals"), (5.0, "(ii) radial + random 5 deg tilt")):
        q = [r for r in res if r["tilt"] == tilt]; mx = lambda f: np.max([f(r) for r in q], 0)
        out.append("--- "+lab+"   "+" ".join("m=%-9d" % m for m in MS))
        for s, sn in enumerate(("S1", "S2")):
            out.append("extra: A1 A_e %s with m=64, 256:           %.2e  %.2e" % (sn, mx(lambda r: r["A1"][64])[s], mx(lambda r: r["A1"][256])[s]))
        out.append("max|A_e| on dry edges before the gauge (eta<4)/max|phi|, m=16: %.2e" % max(r["dryraw"] for r in q))
        out.append("extra: max|A_e-(Aex-(h_b-h_a))|/max|Aex|, S1, m=16, h = int A_exact.n dt on the node ray: %.2e" % max(r["hid"] for r in q))
        for s, sn in enumerate(("S1", "S2")):
            out.append("A1  max|curl A_e-phi|/max|phi| %s      " % sn+"  ".join("%.2e " % mx(lambda r: r["A1"][m])[s] for m in MS))
            out.append("A1  max|curl A'-phi|/max|phi|  %s      " % sn+"  ".join("%.2e " % mx(lambda r: r["A1p"][m])[s] for m in MS))
        out.append("max|A'| on dry edges (eta<4)/max|phi|    "+"  ".join("%.2e " % max(r["dryres"][m] for r in q) for m in MS))
        for s, sn in enumerate(("S1", "S2")):
            out.append("max|A'-Aex|/max|Aex|, eta<4, %s         " % sn+"  ".join("%.2e " % mx(lambda r: r["gap"][m])[s] for m in MS))
        for st, sl in (("int", "interf faces"), ("near", "eta<=2 faces")):
            for tag in ("zeroed", "gauged"):
                out.append("A2 S2 %-12s %-6s A, rms/max      " % (sl, tag)+"  ".join("%.1e/%.1e" % (mx(lambda r: r["cor"][m][(tag, st)][0])[1], mx(lambda r: r["cor"][m][(tag, st)][1])[1]) for m in MS))
        for tag in ("zeroed", "gauged"):
            out.append("A3 S1 ramp 2<eta<4    %-6s A, rms/max   " % tag+"  ".join("%.1e/%.1e" % (mx(lambda r: r["cor"][m][(tag, "ramp")][0])[0], mx(lambda r: r["cor"][m][(tag, "ramp")][1])[0]) for m in MS))
        out.append("max net flux change of a cell/max|phi|: %.1e" % max(r["net"] for r in q))
    out.append("(B run time %.0f s)" % (time.time()-t0))
    save("B", out)


# ================================================================ check D: stored drops
CASES_D = ("Re100_cpd10_res_cfm", "Re1000_cpd10_mod_cfm", "Re10000_cpd10_mod_cfm")
ETAS = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0)
BIND = ((15, 45), (45, 75))


def mirror(a, off, comp=None):
    """Fill the layers below the symmetry planes y=0, z=0 (cell arrays); comp: negate that vector component."""
    a = a.copy()
    for d in (1, 2):
        v = np.moveaxis(a, d, 0); o = off[d]
        for g in range(1, o+1):
            v[o-g] = v[o+g-1]
            if comp is not None: v[o-g, ..., d] *= -1
    return a


def square_fraction(f0, a, b):
    """Area fraction of the unit square where f0+a*u+b*v>0."""
    f0 = f0+np.minimum(a, 0)+np.minimum(b, 0); a = np.abs(a); b = np.abs(b)
    a, b = np.minimum(a, b), np.maximum(a, b)
    al = -f0; small = a <= 1e-10*np.maximum(b, 1e-300)
    pos = lambda x: np.maximum(x, 0.0)**2
    with np.errstate(divide="ignore", invalid="ignore"):
        gen = (pos(al)-pos(al-a)-pos(al-b)+pos(al-a-b))/(2*a*b)
        lin = np.where(b > 0, np.clip((al-0.5*a)/np.where(b > 0, b, 1.0), 0, 1), (al >= 0)*1.0)
    return 1-np.clip(np.where(small, lin, gen), 0, 1)


def drop_fields(S):
    """Gas volume flux (over dx^2) on every face in the liquid frame, and the data it is made of."""
    import dropfit as d
    A = S["A"]; dx = S["dx"]; wlo = S["wlo"]; off = -wlo
    VF = A["VF"]; sh = VF.shape
    PL = A["PLIC"].copy(); PL = mirror_plic(PL, off); CG = mirror(A["CG"], off, comp=True); CL = mirror(A["CL"], off, comp=True)
    I = np.stack(np.meshgrid(*[np.arange(k) for k in sh], indexing="ij"), -1)
    corner = S["xlo"]+(I+wlo)*dx
    gas = VF < d.VFLO; liq = VF >= 1-d.VFLO
    n = PL[..., :3]; dist = PL[..., 3]
    nn = np.sqrt((n**2).sum(-1))
    planed = ~gas & ~liq & (np.abs(dist) < 1e9) & (nn > 0)
    sg = np.copysign(1.0, (n*(CG-CL)).sum(-1))
    no = sg[..., None]*n; do = sg*dist
    alpha = []
    for q in range(3):
        u, v = [k for k in range(3) if k != q]
        vals = []
        for side in (0, 1):
            fr = np.where(gas, 1.0, np.where(liq, 0.0, 1-VF))
            P = corner[planed].copy(); P[:, q] += side*dx
            nm = no[planed]
            fr[planed] = square_fraction((nm*P).sum(1)-do[planed], nm[:, u]*dx, nm[:, v]*dx)
            vals.append(fr)
        low = np.moveaxis(vals[0], q, 0); high = np.moveaxis(vals[1], q, 0)
        face = np.concatenate([low[:1], 0.5*(high[:-1]+low[1:]), high[-1:]], 0)
        alpha.append(np.moveaxis(face, 0, q))
    ud = (S["udrop"], 0.0, 0.0)
    phi = [((A["UVW"[q]]-ud[q])*alpha[q])[..., None] for q in range(3)]
    return phi, alpha, int((~gas & ~liq & ~planed).sum())


def mirror_plic(a, off):
    a = a.copy()
    for d in (1, 2):
        v = np.moveaxis(a, d, 0); o = off[d]
        for g in range(1, o+1):
            v[o-g] = v[o+g-1]; v[o-g, ..., d] *= -1
    return a


def job_D(key):
    import dropfit as d
    from scipy.spatial import cKDTree
    case, it = key
    S = d.load(case, it); cells, _, _ = d.cells_of(S)
    dx = S["dx"]; wlo = S["wlo"]; off = -wlo; R = S["R"]; Ur = S["Urel"]; VF = S["A"]["VF"]
    phi, alpha, nplane = drop_fields(S)
    sh = VF.shape
    have = mirror(S["have"], off)
    zc = zero_cells(phi)
    ic = np.array([C["t"] for C in cells])
    xI = np.array([(C["xI"]-S["xlo"])/dx-wlo for C in cells]); nI = np.array([C["n"] for C in cells])
    Sig = np.array([C["Sig"] for C in cells]); theta = np.array([C["theta"] for C in cells])
    # D1: net flux of interfacial cells and of the first gas cells
    inter = np.zeros(sh, bool); inter[tuple(ic.T)] = True
    nb = np.zeros(sh, bool)
    for q in range(3):
        nb |= np.roll(inter, 1, q) | np.roll(inter, -1, q)
    valid = np.zeros(sh, bool); valid[:, off[1]:, off[2]:] = True
    first = nb & valid & (VF < d.VFLO) & ~inter
    dv = div(phi)[..., 0]/Ur
    out = {"key": key, "n": len(cells), "D1": (np.sqrt((dv[inter]**2).mean()), np.sqrt((dv[first]**2).mean()), int(inter.sum()), int(first.sum())),
           "noplane": nplane, "uncovered": 0, "startbad": 0, "fitbad": 0, "usgap": 0.0}
    # D2: flow above the plane point from the face fluxes against the F4 model
    last = {}
    chol = d.chol_solve

    def rec(M, rhs):
        last["x"] = chol(M, rhs)
        return last["x"]
    d.chol_solve = rec
    ud = np.array([S["udrop"], 0.0, 0.0])
    gx, gw = gauss01(96)
    U = np.full((len(cells), len(ETAS), 4), np.nan)
    px, py, pz = [p[..., 0] for p in phi]
    for i, C in enumerate(cells):
        us, a, trL, iell, nfit, ok, conv = d.fit(C, "F4", d.face_vel(S, C), ud, R, dx)
        if not ok:
            out["fitbad"] += 1; continue
        n = C["n"]; h = np.zeros(3); h[np.argmin(np.abs(n))] = 1.0
        t1 = h-(h@n)*n; t1 /= np.sqrt(t1@t1); t2 = np.cross(n, t1)
        uvec = last["x"][0]*t1+last["x"][1]*t2; out["usgap"] = max(out["usgap"], abs(np.linalg.norm(uvec)-us)/us)
        s = uvec/np.linalg.norm(uvec)
        q = d.inv_lu(max(trL, 0.0), us, C["nu"], C["L"]); Rm = 2.0/C["kappa"]
        T = 3.0; P = xI[i]
        ts = [-T]+list(ETAS)
        for k in range(3):
            if n[k] != 0:
                lo_, hi_ = sorted((P[k]-T*n[k], P[k]+ETAS[-1]*n[k]))
                ts += [(j-P[k])/n[k] for j in range(int(np.floor(lo_))+1, int(np.ceil(hi_)))]
        ts = np.unique(np.clip(ts, -T, ETAS[-1]))
        hh = np.diff(ts); tm = ts[:-1]+0.5*hh; X = P+tm[:, None]*n; j = np.floor(X).astype(int); xi = X-j
        a0, a1, a2 = j[:, 0], j[:, 1], j[:, 2]
        out["uncovered"] += int((~have[a0, a1, a2]).sum())
        out["startbad"] += int(not zc[a0[0], a1[0], a2[0]])
        wv = np.stack([px[a0, a1, a2]*(1-xi[:, 0])+px[a0+1, a1, a2]*xi[:, 0],
                       py[a0, a1, a2]*(1-xi[:, 1])+py[a0, a1+1, a2]*xi[:, 1],
                       pz[a0, a1, a2]*(1-xi[:, 2])+pz[a0, a1, a2+1]*xi[:, 2]], 1)
        cum = np.concatenate([[0.0], np.cumsum((wv@s)*hh)])
        ref = 1.5*Ur*np.sin(np.radians(theta[i]))
        for l, e in enumerate(ETAS):
            et = e*dx*gx; hf = d.hfun("h4", et, Rm)
            mod = us*e*np.sum(gw*hf*d.psi_lam(et*q)); er = us*e*np.sum(gw*hf*erf(et/(2*dx)))
            sol = cum[np.argmin(np.abs(ts-e))]
            U[i, l] = sol, mod, mod-sol, max(0.0, mod-er)
            U[i, l] /= 1.0
        U[i, :, :] = U[i, :, :]
        C["ref"] = ref
    d.chol_solve = chol
    ref = np.array([C.get("ref", np.nan) for C in cells])
    tab = np.full((2, len(ETAS), 5), np.nan); clip = np.zeros(2); ncell = np.zeros(2, int)
    for b, (lo_, hi_) in enumerate(BIND):
        w = (theta >= lo_) & (theta < hi_) & np.isfinite(U[:, 0, 0])
        ncell[b] = w.sum(); den = (Sig[w]*ref[w]).sum()
        tab[b, :, :4] = (Sig[w, None, None]*U[w]).sum(0)/den
        tab[b, :, 4] = tab[b, :, 2]/tab[b, :, 3]
        clip[b] = np.mean(U[w, :, 3] == 0)
    out["D2"] = tab; out["ncell"] = ncell; out["clip"] = clip
    # D3: curl of the strip values against phi on the faces of the interfacial cells
    cen = [xI]; nor = [nI]; sg_ = [Sig]
    for my, mz in ((1, 0), (0, 1), (1, 1)):
        x = xI.copy(); nn = nI.copy()
        for k, flag in ((1, my), (2, mz)):
            if flag: x[:, k] = 2*off[k]-x[:, k]; nn[:, k] *= -1
        cen.append(x); nor.append(nn); sg_.append(Sig)
    cen = np.vstack(cen); nor = np.vstack(nor); sg_ = np.concatenate(sg_)
    need = [np.zeros(eshape(sh, q), bool) for q in range(3)]
    fsel = [np.zeros(alpha[q].shape, bool) for q in range(3)]
    for t in ic:
        for q in range(3):
            for side in (0, 1):
                f = list(t); f[q] += side; fsel[q][tuple(f)] = True
                for e in (k for k in range(3) if k != q):
                    o_ = 3-q-e
                    for s_ in (0, 1):
                        g = list(f); g[o_] += s_; need[e][tuple(g)] = True
    tree = cKDTree(cen)
    used = np.zeros(tuple(k+1 for k in sh), bool)
    for q in range(3):
        idx = np.argwhere(need[q]); used[tuple(idx.T)] = True; idx[:, q] += 1; used[tuple(idx.T)] = True
    nodes = np.argwhere(used); normals = np.zeros(used.shape+(3,)); lone = 0
    for x, lst in zip(nodes, tree.query_ball_point(nodes.astype(float), 2.5)):
        if lst:
            w = (1-np.linalg.norm(cen[lst]-x, axis=1)/2.5)*sg_[lst]; v = w@nor[lst]
        else:
            v = nor[tree.query(x.astype(float))[1]]; lone += 1
        normals[tuple(x)] = v/np.linalg.norm(v)
    out["lone"] = lone
    # control with a divergence-free field on the same geometry: curl of a smooth edge field that vanishes on dry edges
    syn = []
    for q in range(3):
        n_ = eshape(sh, q)
        g = np.indices(n_).astype(float); g[q] += 0.5
        wet = np.zeros(n_, bool)
        for k in (m_ for m_ in range(3) if m_ != q):
            oth = 3-q-k
            pad = [(0, 0)]*3; pad[oth] = (1, 1); fw = np.pad(alpha[k] > 0, pad)
            s0 = [slice(None)]*3; s1 = [slice(None)]*3; s0[oth] = slice(0, -1); s1[oth] = slice(1, None)
            wet |= fw[tuple(s0)] | fw[tuple(s1)]
        syn.append(np.where(wet, np.sin(0.7*g[(q+1) % 3]+0.4*g[(q+2) % 3]+q), 0.0)[..., None])
    ps = curl(syn)
    both = [np.concatenate([phi[q], ps[q]], -1) for q in range(3)]
    zb = zero_cells(both)
    eta = np.zeros(used.shape)
    out["D3"] = {}
    for m in (4, 8):
        E, info = edge_field(both, need, normals, eta, m, zc=zb, T=5.0)
        cu = curl(E)
        err = np.concatenate([(cu[q]-both[q])[fsel[q] & (alpha[q] > 0)] for q in range(3)])
        ref_ = np.concatenate([both[q][fsel[q] & (alpha[q] > 0)] for q in range(3)])
        nr = np.sqrt((ref_**2).mean(0))
        out["D3"][m] = (np.sqrt((err**2).mean(0))/nr, np.abs(err).max(0)/nr, np.median(np.abs(err), 0)/nr)
        out["endbad"] = info["endbad"]; out["rays"] = info["rays"]
    out["phirms"] = np.sqrt((np.concatenate([phi[q][fsel[q] & (alpha[q] > 0)] for q in range(3)])**2).mean())/Ur
    return out


def run_D():
    import dropfit as d
    t0 = time.time(); os.makedirs(d.CACHE, exist_ok=True)
    keys = [(c, i) for c in CASES_D for i in range(5)]
    with Pool(NPROC) as p: res = p.map(job_D, keys, chunksize=1)
    pickle.dump(res, open(HERE+"/resD.pkl", "wb"))
    O = {r["key"]: r for r in res}
    out = ["== D. stored drops, 10 cells per diameter, five times; phi = (face velocity - drop velocity) x gas area fraction",
           "check D: cells without a plane set to 1-VF: %d; line points outside the finest level: %d; lines starting in a non-zero cell: %d; strips ending in a non-zero cell: %d of %d; fit failures: %d; |us vector|/us-1: %.0e; nodes with no interfacial cell within 2.5: %d"
           % (sum(r["noplane"] for r in res), sum(r["uncovered"] for r in res), sum(r["startbad"] for r in res), sum(r["endbad"] for r in res), sum(r["rays"] for r in res), sum(r["fitbad"] for r in res), max(r["usgap"] for r in res), sum(r["lone"] for r in res)),
           "D1  rms net flux of a cell over U_rel dx^2, mean(rms) over times        interfacial cells    first gas cells     n_int  n_first  | rms face flux of interf. faces/(U_rel dx^2)"]
    for c in CASES_D:
        q = [O[(c, i)] for i in range(5)]; v = np.array([r["D1"] for r in q], float)
        out.append("    %-66s %.4f(%.4f)       %.4f(%.4f)      %-6.0f %-6.0f   | %.4f" % (c, v[:, 0].mean(), v[:, 0].std(), v[:, 1].mean(), v[:, 1].std(), v[:, 2].mean(), v[:, 3].mean(), np.mean([r["phirms"] for r in q])))
    out.append("D2  area-weighted, over 1.5 U_rel sin(th) dx (ratio of means); mean(rms) over 5 times; dU/dUerf = ratio of the means")
    out.append("    %-34s" % "case / theta bin / quantity"+"".join("  eta/dx=%-6g" % e for e in ETAS))
    for c in CASES_D:
        tab = np.array([O[(c, i)]["D2"] for i in range(5)]); nc = np.mean([O[(c, i)]["ncell"] for i in range(5)], 0); cl = np.mean([O[(c, i)]["clip"] for i in range(5)], 0)
        for b, (lo, hi) in enumerate(BIND):
            out.append("    %s  th %d-%d  (cells %.0f, dUerf clipped to 0 in %.0f %% of cell-levels)" % (c, lo, hi, nc[b], 100*cl[b]))
            for j, lab in enumerate(("Usol", "Umod", "dU", "dUerf", "dU/dUerf")):
                out.append("    %-34s" % ("   "+lab)+"".join("  %6.3f(%5.3f)" % (tab[:, b, l, j].mean(), tab[:, b, l, j].std()) for l in range(len(ETAS))))
    out.append("D3  (curl A' - phi) on faces of interfacial cells over rms phi there; mean over times (max over times)")
    out.append("    case                       m   rms               median abs        max               | control, div-free phi on the same geometry: rms / max")
    for c in CASES_D:
        q = [O[(c, i)] for i in range(5)]
        for m in (4, 8):
            v = np.array([[r["D3"][m][k] for k in range(3)] for r in q])
            out.append("    %-24s %-3d %.4f(%.4f)    %.4f(%.4f)    %.3f(%.3f)      | %.1e / %.1e" % (c, m, v[:, 0, 0].mean(), v[:, 0, 0].max(), v[:, 2, 0].mean(), v[:, 2, 0].max(), v[:, 1, 0].mean(), v[:, 1, 0].max(), v[:, 0, 1].max(), v[:, 1, 1].max()))
    out.append("(D run time %.0f s)" % (time.time()-t0))
    save("D", out)


DEPARTURES = """Departures from SPEC.md
1 sign: A_e uses N x dX/dalpha (the formula as written is minus the SIGN statement).
2 T per edge = max(0, max(eta_a,eta_b)+2.5); c starts at nodes with eta<-3.5. D: T=5 (strips), 3 (lines).
3 A: flux field built on a box padded by 12 cells; faces evaluated in the central 14^3. Normalisation max|phi| of the same flow.
4 A: |La| is the Frobenius norm, S3 noise uniform in +-0.1; eta of an edge = midpoint; face sets hold faces with gas; ramp = face centre 2<eta<4.
5 B: flow axis along x; max|phi| over the padded box; A3 also given.
6 C: modflux.ns_vel called directly (modflux.py checks not run); rays kept if every cell is in the region or liquid; max|psi| over the same nodes.
7 D: D3 is curl A_e (curl of the gauge is identically zero, so no gauge applied); PLIC, CG, CL mirrored here;
  node weights (1-r/2.5)*Sigma, r to the plane point; first gas cells = face neighbours; dUerf=max(0,.); area weighting as ratio of means.
Extras, not in SPEC: split-alpha rule (A), m=64,256 and the ray identity (B), div-free control (D).
"""


def report():
    checks = []; tables = []
    for t in "ABCD":
        fn = HERE+"/res_%s.txt" % t
        if not os.path.exists(fn): continue
        lines = open(fn).read().rstrip("\n").split("\n")
        checks += [l for l in lines if l.startswith("check ")]
        tables.append("\n".join(l for l in lines if not l.startswith("check ")))
    head = "missflow.py results (SPEC.md). Sign of A_e from the SIGN statement: A_e = int int w.(N x dX/dal) dt dal.\n\n== checks\n"
    open(HERE+"/results.txt", "w").write(head+"\n".join(checks)+"\n\n"+"\n\n".join(tables)+"\n\n"+DEPARTURES)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    for tag, f in (("A", run_A), ("C", run_C), ("B", run_B), ("D", run_D)):
        if what in (tag, "all"): f()
    report()
    print("total %.0f s" % (time.time()-t0))
