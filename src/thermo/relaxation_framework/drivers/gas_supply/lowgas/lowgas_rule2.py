"""Donor value of cells that pass more gas in a step than they hold (SPEC.md). Usage: python lowgas.py [A|B|all]"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import time, pickle
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE+"/../modflux"); sys.path.insert(0, HERE+"/../oblique")

N = 50; QT = 2.0**-44   # quantum of m0 and M: continuity is exact in double (dt=1)
KS = (1, 2, 3, 10, 100, 1000)


# ================= part A: random networks =================
def quant(x): return np.maximum(np.round(x/QT), 1.0)*QT


def network(kind, rng):
    """Flux M[i,j] from i to j as a sum of cycles and paths; m0, m1 = m0+in-out >= 0 exactly."""
    m0 = quant(10.0**rng.uniform(-12, 0, N)); m0[rng.random(N) < 0.15] = 0.0
    M = np.zeros((N, N)); left = m0.copy()
    w_ = lambda: float(quant(10.0**rng.uniform(-3, 0)))

    def cycle(c, w):
        M[c, np.roll(c, -1)] += w

    def path(c, w):
        M[c[:-1], c[1:]] += w; left[c[0]] -= w

    if kind in ("divfree", "open"):
        for _ in range(rng.integers(3, 30)):
            cycle(rng.permutation(N)[:rng.integers(2, 13)], w_())
    if kind in ("open", "dag"):
        order = rng.permutation(N); rank = np.argsort(order)
        for _ in range(rng.integers(3, 30)):
            w = w_(); full = rng.random() < 0.3
            src = np.where(left >= (QT if full else w))[0]
            if kind == "dag": src = src[rank[src] < N-1]
            if not len(src): continue
            s = rng.choice(src)
            if full: w = left[s]
            ln = rng.integers(1, 15)
            if kind == "dag":
                later = order[rank[s]+1:]
                rest = later[np.sort(rng.choice(len(later), min(ln, len(later)), replace=False))]
            else:
                rest = rng.permutation(np.delete(np.arange(N), s))[:ln]
            path(np.concatenate([[s], rest]), w)
    if kind == "loops":   # closed loops of low cells, holding little; some fed or drained
        p = rng.permutation(N); i = 0
        for _ in range(rng.integers(1, 4)):
            ln = int(rng.integers(2, 13)); c = p[i:i+ln]; i += ln; w = w_()
            cycle(c, w)
            m0[c] = quant(w*10.0**rng.uniform(-12, -0.5, ln)); m0[c[rng.random(ln) < 0.3]] = 0.0
            if m0[c].max() == 0: m0[c[0]] = QT
        left = m0.copy()
        for _ in range(rng.integers(0, 4)):
            src = np.where(left > 0)[0]; s = rng.choice(src)
            path(np.concatenate([[s], rng.permutation(np.delete(np.arange(N), s))[:rng.integers(1, 6)]]), left[s] if rng.random() < 0.5 else quant(left[s]*rng.random()))
    if kind == "chain":   # one source feeding a chain of L cells that hold less than passes
        L = int(rng.integers(1, N-1)); p = rng.permutation(N); w = w_()
        m0[p[0]] = quant(w*(1+rng.random()))   # ample source
        m0[p[1:L+1]] = quant(w*10.0**rng.uniform(-12, -0.5, L)); m0[p[1:L+1][rng.random(L) < 0.3]] = 0.0
        left = m0.copy(); path(p[:L+2], w)
    np.fill_diagonal(M, 0.0)
    m1 = m0+M.sum(0)-M.sum(1)
    return m0, m1, M


def chain_length(low, G):
    """Low cells in the longest chain; -1 if the low cells hold a loop."""
    adj = (G > 0) & low[:, None] & low[None, :]
    d = np.where(low, 1, 0)
    for _ in range(N+1):
        new = np.where(low, 1+np.where(adj, d[:, None], 0).max(0), 0)
        if np.array_equal(new, d): return int(d.max())
        d = new
    return -1


def limit(low, m0, m1, G, y0):
    """Jacobi limit from zero of the low cells, by subtraction-free (GTH) elimination for the contents w=(m1+Gout)*yb."""
    Gout = G.sum(1); yb = np.where(low, 0.0, y0)
    il = np.where(low)[0]
    if not len(il): return yb
    den = m1[il]+Gout[il]
    src = m0[il]*y0[il]+(yb @ G)[il]
    B = (G[np.ix_(il, il)]/den[:, None]).T           # w_i = src_i + sum_j B[i,j] w_j
    out = (m1[il]+G[np.ix_(il, np.where(~low)[0])].sum(1))/den   # column deficit of B
    reach = src > 0
    for _ in range(len(il)):
        reach = reach | ((B > 0) & reach[None, :]).any(1)
    r = np.where(reach)[0]
    if not len(r): return yb
    out = out[r]+B[np.ix_(np.where(~reach)[0], r)].sum(0)
    B = B[np.ix_(r, r)].copy(); b = src[r].copy(); n = len(r); piv = np.zeros(n)
    np.fill_diagonal(B, 0.0)
    for k in range(n):
        piv[k] = out[k]+B[k+1:, k].sum()             # 1 - B[k,k] without subtraction
        f = B[k+1:, k]/piv[k]
        B[k+1:, k+1:] += f[:, None]*B[k, k+1:][None, :]; b[k+1:] += f*b[k]
        out[k+1:] += B[k, k+1:]*out[k]/piv[k]
        B[np.arange(k+1, n), np.arange(k+1, n)] = 0.0
    w = np.zeros(n)
    for k in range(n-1, -1, -1):
        w[k] = (b[k]+B[k, k+1:] @ w[k+1:])/piv[k]
    yb[il[r]] = w/den[r]
    return yb


def step(m0, m1, G, y0, yb):
    """Flux form: content m1*y1."""
    return m0*y0+np.einsum("ni,nij->nj", yb, G)-G.sum(2)*yb


def block(args):
    seed, kinds = args; rng = np.random.default_rng(seed); n = len(kinds)
    m0 = np.zeros((n, N)); m1 = m0.copy(); M = np.zeros((n, N, N)); y0 = rng.random((n, N))
    rej = 0
    for k, kind in enumerate(kinds):
        while True:
            m0[k], m1[k], M[k] = network(kind, rng)
            if m1[k].min() >= 0: break
            rej += 1
    R = rng.uniform(0, 1.5, (n, N, N))
    kinds = np.array(kinds); out = {"rej": rej, "n": n}
    full = m1 > 0
    for rn, G in (("r", M*R), ("1", M)):
        Gout = G.sum(2); low = (Gout > m0) | (M.sum(2) > np.minimum(m0, m1))
        o = out[rn] = {}
        o["nlow"] = int(low.sum()); o["empty"] = int((~full).sum()); o["m0zero"] = int((m0 == 0).sum())
        L = np.array([chain_length(low[k], G[k]) for k in range(n)]); o["L"] = L
        inflow = lambda yb: np.einsum("ni,nij->nj", yb, G)
        ybc = np.array([limit(low[k], m0[k], m1[k], G[k], y0[k]) for k in range(n)])
        den = np.where(low, m1+Gout, 1.0)
        # fixed-point residual of the limit
        o["limres"] = float(np.abs(np.where(low, ybc-(m0*y0+inflow(ybc))/den, 0.0)).max())
        lows = low & full

        def measure(yb, key, ylist):
            C = step(m0, m1, G, ylist, yb)
            src = m0*ylist
            cons = np.abs(C.sum(1)-src.sum(1))/src.sum(1)
            y1 = np.where(full, C/np.where(full, m1, 1.0), 0.0)
            scale = m0*ylist+inflow(yb)+Gout*yb
            d = dict(cons=float(cons.max()), ymin=float(y1[full].min()), ymax=float(y1[full].max()),
                     nneg=int((y1[full] < -1e-12).sum()), Crel=float((C/np.where(scale > 0, scale, 1.0)).min()),
                     ymin6=float(y1[m1 > 1e-6*(Gout+m1)].min()), ymax6=float(y1[m1 > 1e-6*(Gout+m1)].max()),
                     Cempty=float(np.abs(np.where(full, 0.0, C)).max()), ybmax=float(yb.max()), ybmin=float(yb.min()))
            res = np.where(lows, np.abs(y1-yb), 0.0); mres = np.where(low, np.abs(C-m1*yb), 0.0)
            d["res"] = res.max(1); d["mres"] = mres.max(1)
            d["res6"] = np.where(lows & (m1 > 1e-6*(Gout+m1)), np.abs(y1-yb), 0.0).max(1)
            o[key] = d
            return d

        yb = np.where(low, 0.0, y0); prev = None
        atL = {j: np.zeros(n) for j in ("Lm1", "L", "Lm1m", "Lm", "Lm1_6", "L_6")}
        for K in range(1, KS[-1]+1):
            yb = np.where(low, (m0*y0+inflow(yb))/den, y0)
            need = K <= 50 or K in KS
            if need:
                d = measure(yb, K, y0)
                for k_, a, b, c in (("Lm1", "Lm1m", "Lm1_6", K == L-1), ("L", "Lm", "L_6", K == L)):
                    atL[k_][c] = d["res"][c]; atL[a][c] = d["mres"][c]; atL[b][c] = d["res6"][c]
        o["atL"] = atL
        measure(ybc, "conv", y0)
        o["K1000_vs_limit"] = float(np.abs(yb-ybc).max())
        o["K1000_slow"] = int((np.abs(yb-ybc).max(1) > 1e-10).sum())
        # uniform start value 1
        one = np.ones((n, N))
        ybu = np.array([limit(low[k], m0[k], m1[k], G[k], one[k]) for k in range(n)])
        C = step(m0, m1, G, one, ybu)
        u = np.where(full, C/np.where(full, m1, 1.0)-1.0, 0.0)
        big = m1 > 1e-6*(Gout+m1)
        o["uni"] = (float(np.abs(u).max()), float(np.abs(u[big]).max()), float(np.abs(np.where(lows, ybu-1, 0)).max()), float(np.abs(np.where(low, ybu-1, 0)).max()))
        # naive explicit donor
        C = step(m0, m1, G, y0, y0)
        neg = C < -1e-13*(m0*y0+inflow(y0)+Gout*y0)
        y1 = np.where(full, C/np.where(full, m1, 1.0), 0.0)
        o["naive"] = (int(neg.any(1).sum()), float(y1.min()), int((neg & ~full).sum()), float(C.min()), int((y1.min(1) < -1.0).sum()),
                      {k: (int(neg.any(1)[kinds == k].sum()), int((kinds == k).sum())) for k in np.unique(kinds)})
    out["kinds"] = kinds
    return out


def examples():
    """Smallest cases: round-off of y1 in a nearly empty cell, content in an empty cell, slow loop."""
    def run(m0, edges, y0, K):
        n = len(m0); m0 = np.array(m0, float); y0 = np.array(y0, float); G = np.zeros((n, n)); M = G.copy()
        for i, j, f, r in edges: M[i, j] = f; G[i, j] = f*r
        m1 = m0+M.sum(0)-M.sum(1); Gout = G.sum(1); low = Gout > m0; yb = np.where(low, 0.0, y0)
        for _ in range(K): yb = np.where(low, (m0*y0+yb@G)/np.where(low, m1+Gout, 1.0), y0)
        C = m0*y0+yb@G-Gout*yb
        return C, m1, yb
    e = 2.0**-40; out = ["-- smallest examples (cells numbered from 0, dt=1)"]
    C, m1, yb = run([1.0, e, 0.0], [(0, 1, 0.3, 1), (1, 2, 0.3, 1)], [0.7, 0.1, 0.0], 1)
    out.append("   chain 0->1->2, M=0.3, m0=(1, 2^-40, 0), y0=(0.7,0.1,0), K=L=1: y1-yb of cell 1 = %.2e (exact 0), content error %.1e" % (C[1]/m1[1]-yb[1], C[1]-m1[1]*yb[1]))
    C, m1, yb = run([1.0, 0.0], [(0, 1, 1.0, 0.5)], [1.0, 0.0], 1)
    out.append("   one face, m0=(1,0), M=1, r=0.5 (ample donor drains): m1 of cell 0 = %g, content left there = %g" % (m1[0], C[0]))
    C, m1, yb = run([1.0, 0.0, 0.0, 0.0], [(0, 1, 1.0, 1), (1, 2, 1.0, 1), (2, 3, 1.0, 1)], [1.0, 0.0, 0.0, 0.0], 1)
    out.append("   chain 0->1->2->3, M=1, m0=(1,0,0,0), r=1, K=1 < L=2: m1 = %s, content = %s (empty cell 2 holds it)" % (m1.tolist(), C.tolist()))
    for K in (10, 1000):
        C, m1, yb = run([e, e], [(0, 1, 1.0, 1), (1, 0, 1.0, 1)], [1.0, 0.0], K)
        out.append("   loop of 2 low cells, M=1, m0=m1=2^-40, y0=(1,0), K=%d: yb = (%.2e, %.2e) (limit 0.5,0.5), y1 = (%.3f, %.3f)" % (K, yb[0], yb[1], C[0]/m1[0], C[1]/m1[1]))
    return out


def partA(nproc=8):
    t0 = time.time()
    mix = ["divfree"]*30+["open"]*30+["dag"]*20+["loops"]*10+["chain"]*10
    jobs = [(100+i, mix) for i in range(100)]
    with Pool(nproc) as p: R = p.map(block, jobs, chunksize=1)
    out = []
    def pr(s): out.append(s); print(s, flush=True)
    kinds = np.concatenate([q["kinds"] for q in R]); ntot = len(kinds)
    pr("== part A: %d networks of %d cells (%s), rejected m1<0: %d" % (ntot, N, ", ".join("%s %d" % (k, (kinds == k).sum()) for k in np.unique(kinds)), sum(q["rej"] for q in R)))
    for rn, lab in (("r", "r uniform 0..1.5"), ("1", "r = 1")):
        cat = lambda f: [f(q[rn]) for q in R]
        L = np.concatenate(cat(lambda o: o["L"]))
        pr("-- %s: low cells %d of %d, empty-after cells %d, m0=0 cells %d; networks with a low loop %d, longest acyclic low chain %d" % (
            lab, sum(cat(lambda o: o["nlow"])), ntot*N, sum(cat(lambda o: o["empty"])), sum(cat(lambda o: o["m0zero"])), (L < 0).sum(), L.max()))
        pr("   K       cons(rel)  max y1(m1>0)  min y1(m1>0)  cells<-1e-12  min C/scale  min y1*   max|y1-yb|  max|y1-yb|*  max m1|y1-yb|  max |C| in empty")
        for K in KS+("conv",):
            g = lambda k, f: f(cat(lambda o: o[K][k]))
            pr("   %-6s %10.1e %12.2e %12.2e %12d %12.1e %10.1e %10.1e %12.1e %12.1e %14.2e" % (
                K, g("cons", max), g("ymax", max), g("ymin", min), g("nneg", sum), g("Crel", min), g("ymin6", min), np.concatenate(cat(lambda o: o[K]["res"])).max(),
                np.concatenate(cat(lambda o: o[K]["res6"])).max(), np.concatenate(cat(lambda o: o[K]["mres"])).max(), g("Cempty", max)))
        pr("   (* cells with m1 > 1e-6 of m1+dt*Gout)   limit (GTH solve): fixed-point residual %.1e; Jacobi K=1000 differs from limit by up to %.1e, %d networks off > 1e-10" % (
            max(cat(lambda o: o["limres"])), max(cat(lambda o: o["K1000_vs_limit"])), sum(cat(lambda o: o["K1000_slow"]))))
        pr("   converged: max y1 = %.12g (cells*: %.12g), max yb = %.12g" % (max(cat(lambda o: o["conv"]["ymax"])), max(cat(lambda o: o["conv"]["ymax6"])), max(cat(lambda o: o["conv"]["ybmax"]))))
        u = np.array(cat(lambda o: o["uni"])).max(0)
        pr("   uniform y0=1, converged: max|y1-1| = %.1e (cells*: %.1e); low cells |yb-1|: m1>0 %.1e, incl. m1=0 %.1e" % tuple(u))
        a = {k: np.concatenate(cat(lambda o: o["atL"][k])) for k in ("Lm1", "L", "Lm1m", "Lm", "Lm1_6", "L_6")}
        for lo, hi in ((1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, 49)):
            s = (L >= lo) & (L <= hi)
            if s.any(): pr("   acyclic L=%2d..%-2d (%4d nets): at K=L-1 max|y1-yb| %.1e (m1-weighted %.1e); at K=L max|y1-yb| %.1e (cells* %.1e, m1-weighted %.1e)" % (
                lo, hi, s.sum(), a["Lm1"][s].max() if lo > 1 else np.nan, a["Lm1m"][s].max() if lo > 1 else np.nan, a["L"][s].max(), a["L_6"][s].max(), a["Lm"][s].max()))
        nv = cat(lambda o: o["naive"])
        kk = {}
        for x in nv:
            for k, (i, j) in x[5].items(): a_ = kk.setdefault(k, [0, 0]); a_[0] += i; a_[1] += j
        pr("   naive explicit: networks with y1<0 %.1f %% (%s); worst y1 %.2e; empty cells with negative content %d, worst content %.2e" % (
            100*sum(x[0] for x in nv)/ntot, ", ".join("%s %.0f%%" % (k, 100*i/j) for k, (i, j) in kk.items()), min(x[1] for x in nv), sum(x[2] for x in nv), min(x[3] for x in nv)))
    for line in examples(): pr(line)
    pr("part A run time %.0f s" % (time.time()-t0))
    open(HERE+"/results_A.txt", "w").write("\n".join(out)+"\n")


# ================= part B: time marching in 2D =================
ANGB = (10, 22, 37, 52); RRB = (0.6, 1.2, 3.1, 5.0); NPOS = 24; CFL = (0.035, 0.1, 0.35); CFLX = (0.7,); VAR = ("V1", "V2", "V3")


def operators(key):
    """Geometry, steady reference and the linear operators on the vector [region cells, known cells]."""
    import modflux as m, oblique as o
    flow, r, A, k = key
    a_ = np.radians(A); c = k/NPOS*(abs(np.sin(a_))+abs(np.cos(a_)))+o.DELTA
    fl, G = o.setup(flow, r, A, c); E = o.Energy(G, fl); F = m.Faces(G, fl, E)
    phi = G.fluxes(fl); deff = o.deffs(G, fl)["Leveque"]
    ell, lu = m.cell_profile(G, m.cell_data(G, fl, "true", None))
    a, b, n, ntot, idx = E.a, E.b, E.n, E.ntot, E.idx
    ph = phi[E.f]; mask = F.set["I+1"]; pos = ph > 0
    U = np.where(pos, a, b); D = np.where(pos, b, a); UU = np.where(pos, E.am, E.bp)
    cov = np.where(mask, F.ratio(G, U, ell, lu), 0.0)
    th, conv, err, cons, thf = m.solve(E, G, fl, phi, deff, mask, cov, np.zeros(len(E.f)))
    donor = ~G.gas[UU]; UU = np.where(donor, U, UU)
    iU, iD, iUU, ia, ib = idx[U], idx[D], idx[UU], idx[a], idx[b]
    q = th[np.concatenate([E.cells, E.kn])]
    vw = o.sw((np.abs(q[iUU]-q[iU])+1e-15)/(np.abs(q[iU]-q[iD])+1e-15))   # frozen weights
    cU = np.where(donor, 1.0, 0.5*(1+2*vw)); cD = np.where(donor, 0.0, 0.5*(1-vw)); cUU = np.where(donor, 0.0, -0.5*vw)
    W = np.zeros((ntot, ntot)); Gr = np.zeros((ntot, ntot)); Lc = np.zeros((ntot, ntot))
    w = ~mask
    for col, cf in ((iU, cU), (iD, cD), (iUU, cUU)):
        np.add.at(W, (ia[w], col[w]), -ph[w]*cf[w]); np.add.at(W, (ib[w], col[w]), ph[w]*cf[w])
    Gf = np.abs(ph)*cov
    assert cov.min() >= 0
    np.add.at(Gr, (iD[mask], iU[mask]), Gf[mask])
    K = E.Gc
    for r_, s_ in ((ia, ib), (ib, ia)):
        np.add.at(Lc, (r_, r_), K); np.add.at(Lc, (r_, s_), -K)
    Gout = Gr.sum(0)[:n]; W = W[:n]; Gr = Gr[:n]; Lc = Lc[:n]
    mass = G.V[E.cells].copy()
    ex = np.zeros(n); ci = E.icell; ex[idx[ci]] = fl.D*G.AI[ci]/deff[ci]
    # divergence and steady residual of the reference
    div = np.zeros(ntot); np.add.at(div, ia, ph); np.add.at(div, ib, -ph)
    res = np.abs(W@q+Gr@q-Gout*q[:n]-Lc@q-ex*q[:n]).max()
    # windows: interfacial cells (indices in the region vector), weight of theta in the plane flux
    ii = idx[ci]; sm = G.mid[ci]@G.t
    wins = []
    for wn, lo, hi in o.WIN[flow]:
        s = (sm >= lo) & (sm <= hi); wins.append((wn, ii[s], ex[ii[s]], G.AI[ci][s]))
    # largest speed on wetted faces within 4 cells of the plane
    mid = 0.5*(G.A_[E.f]+G.B_[E.f]); eta = (mid-G.P0)@G.n; s = eta <= 4.0
    Umax = float((np.abs(ph[s])/G.w[E.f][s]).max())
    ref = dict(conv=conv, cons=cons, res=float(res), div=float(np.abs(div[:n]).max()), thmin=float(q[:n].min()), thmax=float(q[:n].max()), rmax=float(cov.max()), mmin=float(mass.min()))
    return n, mass, q, W, Gr, Gout, Lc, ex, wins, Umax, ref


def build(variant, dt, n, mass, q, W, Gr, Gout, Lc, ex):
    """Affine map of one step, y' = T y + c."""
    ntot = len(q); kn = q[n:]
    Q = np.zeros((ntot, n+1)); Q[:n, :n] = np.eye(n); Q[n:, n] = kn
    Y0 = Q[:n]
    Yb = Q.copy()
    low = dt*Gout > mass if variant != "V2" else np.zeros(n, bool)
    il = np.where(low)[0]; info = {}
    if len(il):
        rest = np.ones(ntot, bool); rest[il] = False
        S = np.diag(mass[il]+dt*Gout[il])-dt*Gr[np.ix_(il, il)]
        rhs = mass[il, None]*Y0[il]+dt*(Gr[il][:, rest]@Q[rest]+W[il]@Q)
        Yb[il] = np.linalg.solve(S, rhs)
    rhs = (mass/dt)[:, None]*Y0+Gr@Yb-Gout[:, None]*Yb[:n]+W@Q      # m*y1/dt
    Amat = np.diag(mass/dt+ex)+Lc[:, :n]
    r2 = rhs.copy(); r2[:, n] -= Lc[:, n:]@kn
    y1 = rhs*(dt/mass)[:, None]
    if variant == "V3":
        lowrec = ((Gr[:, :n] > 0) & low[:, None]).any(0)   # donors that feed a low cell
        for i in np.where(low & ~lowrec)[0]:
            Amat[i, i] += Gout[i]; r2[i] += Gout[i]*y1[i]
            j = np.where(Gr[:, i] > 0)[0]
            Amat[j, i] -= Gr[j, i]; r2[j] -= Gr[j, i, None]*y1[i]
    Tc = np.linalg.solve(Amat, r2)
    x = np.append(q[:n], 1.0)
    info["y1yb"] = float(np.abs(y1[il]@x-Yb[il]@x).max()) if len(il) else 0.0
    return Tc[:, :n], Tc[:, n], low, info


def depth(low, Gr, n):
    adj = (Gr[:, :n] > 0) & low[:, None] & low[None, :]   # [receiver, donor]
    d = np.where(low, 1, 0)
    for _ in range(n+1):
        new = np.where(low, 1+np.where(adj, d[None, :], 0).max(1), 0)
        if np.array_equal(new, d): return int(d.max())
        d = new
    return -1


def jobB(key):
    n, mass, q, W, Gr, Gout, Lc, ex, wins, Umax, ref = operators(key)
    y_ref = q[:n]; rng = np.random.default_rng([int(10*key[1]), key[2], key[3], int(key[0] == "S")])
    res = {"ref": ref, "n": n, "U": Umax}
    for cfl in CFL+CFLX:
        dt = cfl/Umax
        low = dt*Gout > mass
        base = dict(nlow=int(low.sum()), nu=float((dt*Gout/mass).max()), L=depth(low, Gr, n),
                    lowrec=int((low & ((Gr[:, :n] > 0) & low[:, None]).any(0)).sum()),
                    lowweno=int((np.abs(W[low]).sum(1) > 0).sum()),
                    AIlow=sum(float(w[3][low[w[1]]].sum()) for w in wins), AIall=sum(float(w[3].sum()) for w in wins),
                    nupure=float((dt*Gout/mass)[mass >= 1-1e-9].max()))
        res[cfl] = base
        for var in VAR:
            T, c, _, info = build(var, dt, n, mass, q, W, Gr, Gout, Lc, ex)
            nper = int(np.ceil(1/cfl)); nmax = int(round(60/cfl))
            flux = lambda y: np.array([w[2]@y[w[1]] for w in wins])
            y = y_ref.copy(); prev = flux(y); ymin = y.min(); status = "cap"
            for it in range(1, nmax+1):
                y = T@y+c
                lo = y.min(); ymin = min(ymin, lo)
                if not (np.abs(y).max() < 1e3): status = "blow"; break
                if it % nper == 0:
                    f = flux(y)
                    if np.all(np.abs(f-prev) <= 1e-9*np.abs(prev)): status = "conv"; break
                    prev = f
            d = dict(status=status, ymin=float(ymin), ymax=float(y.max()), steps=it, y1yb=info["y1yb"])
            d["rho"] = float(np.abs(np.linalg.eigvals(T)).max())
            d["err"] = []; d["errlow"] = []; d["fp"] = 0.0
            yfp = np.linalg.solve(np.eye(n)-T, c)
            fr = flux(y_ref); f = flux(y); ff = flux(yfp)
            for j, w in enumerate(wins):
                d["err"].append(100*(f[j]/fr[j]-1))
                d["fp"] = max(d["fp"], 100*abs(f[j]-ff[j])/abs(fr[j]))
                s = low[w[1]]
                den = w[2][s]@y_ref[w[1][s]]
                d["errlow"].append(100*((w[2][s]@y[w[1][s]])/den-1) if den != 0 else np.nan)
            d["errfp"] = [100*(ff[j]/fr[j]-1) for j in range(len(wins))]
            # extra (not in the spec): positivity from a random non-negative state, full scheme and without the WENO faces
            z0 = rng.random(n); T0, c0 = build(var, dt, n, mass, q, 0*W, Gr, Gout, Lc, ex)[:2]
            d["rho0"] = float(np.abs(np.linalg.eigvals(T0)).max())
            for key_, T_, c_ in (("zmin", T, c), ("zmin0", T0, c0)):
                z = z0; zmin = 0.0
                for it in range(300):
                    z = T_@z+c_; zmin = min(zmin, z.min())
                    if not (np.abs(z).max() < 1e6): zmin = -np.inf; break
                d[key_] = float(zmin)
            res[cfl][var] = d
    return key, res


def partB(nproc=8):
    t0 = time.time()
    jobs = [(fl, r, A, k) for fl in "SP" for r in RRB for A in ANGB for k in range(NPOS)]
    with Pool(nproc) as p: R = p.map(jobB, jobs, chunksize=4)
    pickle.dump(R, open(HERE+"/rawB.pkl", "wb"))
    reportB(R, time.time()-t0)


def stats(x):
    x = np.array(x, float); x = x[np.isfinite(x)]
    if not len(x): return "      -      -      -"
    return "%+7.3f %7.3f %7.3f" % (x.mean(), np.sqrt(np.mean(x**2)), np.abs(x).max())


def reportB(R, t):
    out = []
    def pr(s): out.append(s); print(s, flush=True)
    rf = [v["ref"] for _, v in R]
    pr("== part B: %d geometries, region cells %d..%d; reference: not converged %d, max steady residual with frozen weights %.1e, max |div| %.1e, theta %.2e..%.4f, ratio max %.2f, smallest cell %.1e" % (
        len(R), min(v["n"] for _, v in R), max(v["n"] for _, v in R), sum(not x["conv"] for x in rf), max(x["res"] for x in rf), max(x["div"] for x in rf),
        min(x["thmin"] for x in rf), max(x["thmax"] for x in rf), max(x["rmax"] for x in rf), min(x["mmin"] for x in rf)))
    for cfl in CFL+CFLX:
        S = [v[cfl] for _, v in R]
        pr("CFL %-5g: low cells %d (%.2f per geometry, max %d, in %d geometries), share of plane length %.2f %% (max %.1f %%), largest nu %.2e (pure cells %.2f); longest low chain %d (loops %d), low cells with low receivers %d, low cells on a WENO face %d" % (
            cfl, sum(x["nlow"] for x in S), np.mean([x["nlow"] for x in S]), max(x["nlow"] for x in S), sum(x["nlow"] > 0 for x in S), 100*sum(x["AIlow"] for x in S)/sum(x["AIall"] for x in S),
            100*max(x["AIlow"]/x["AIall"] for x in S), max(x["nu"] for x in S), max(x["nupure"] for x in S), max(x["L"] for x in S), sum(x["L"] < 0 for x in S),
            sum(x["lowrec"] for x in S), sum(x["lowweno"] for x in S)))
    pr("flux error vs reference [%]: mean rms max over (geometry, window); unstable = blow-up or theta<-1e-10 (excluded from the errors)")
    pr("CFL   var | blow neg  cap | plane: mean    rms     max | low cells: mean rms   max | min theta  rho>1+1e-8 (max rho) | max|march-fixed point| % | random start neg, min: full / without WENO faces")
    for cfl in CFL+CFLX:
        for var in VAR:
            S = [v[cfl][var] for _, v in R]
            blow = sum(x["status"] == "blow" for x in S); neg = sum(x["ymin"] < -1e-10 for x in S); cap = sum(x["status"] == "cap" for x in S)
            good = [x for x in S if x["status"] != "blow" and x["ymin"] >= -1e-10]
            pr("%-5g %-3s | %4d %4d %4d | %s | %s | %9.2e %4d (%.6f) | %8.1e | %4d %9.2e / %4d %9.2e" % (
                cfl, var, blow, neg, cap, stats([e for x in good for e in x["err"]]), stats([e for x in good for e in x["errlow"]]),
                min(x["ymin"] for x in S), sum(x["rho"] > 1+1e-8 for x in S), max(x["rho"] for x in S), max(x["fp"] for x in good) if good else np.nan,
                sum(x["zmin"] < -1e-10 for x in S), min(x["zmin"] for x in S), sum(x["zmin0"] < -1e-10 for x in S), min(x["zmin0"] for x in S)))
    pr("largest |plane error| by flow and r [%] (V1 | V2 | V3), and largest |low-cell error| (V1 | V3)")
    for cfl in CFL+CFLX:
        line = "CFL %-5g" % cfl
        for fl in "SP":
            for r in RRB:
                sel = [v[cfl] for k, v in R if k[0] == fl and k[1] == r]
                def mx(var, key):
                    e = np.abs(np.array([e for x in sel for e in x[var][key]], float)); e = e[np.isfinite(e)]; return e.max() if len(e) else np.nan
                line += " | %s %g: %.3f %.3f %.3f (low %.2f %.2f)" % (fl, r, mx("V1", "err"), mx("V2", "err"), mx("V3", "err"), mx("V1", "errlow"), mx("V3", "errlow"))
        pr(line)
    for var in ("V1", "V3"):
        for cfl in (CFL[-1], CFLX[-1]):
            worst = max(((abs(e), k, j) for k, v in R for j, e in enumerate(v[cfl][var]["err"])), key=lambda x: x[0])
            pr("worst %s CFL %g: |plane error| %.3f %% at flow %s r=%g A=%d position %d window %d" % ((var, cfl, worst[0])+worst[1]+(worst[2],)))
    pr("max |y1-yb| of low cells at the reference state (flux form): %.1e; U range %.2f..%.2f" % (max(v[c]["V1"]["y1yb"] for _, v in R for c in CFL+CFLX), min(v["U"] for _, v in R), max(v["U"] for _, v in R)))
    pr("CFL 0.7 lines are extra (not in the spec). Without the WENO faces max rho at CFL 0.7: V1 %.6f, V3 %.6f. Fixed-point errors of the geometries with rho<=1:" % tuple(max(v[0.7][x]["rho0"] for _, v in R) for x in ("V1", "V3")))
    for var in ("V1", "V3"):
        for lab, f in (("longest low chain<=1", lambda L: L <= 1), ("longest low chain>1", lambda L: L > 1)):
            sel = [v[0.7][var] for _, v in R if v[0.7][var]["rho"] <= 1+1e-8 and f(v[0.7]["L"])]
            el = [e for x in sel for e in x["errlow"]]
            pr("   %s %-22s %3d geometries | plane mean rms max %s | low cells (march) %s" % (var, lab, len(sel), stats([e for x in sel for e in x["errfp"]]), stats(el)))
    pr("part B run time %.0f s" % t)
    open(HERE+"/results_B.txt", "w").write("\n".join(out)+"\n")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("A", "all"): partA()
    if what in ("B", "all"): partB()
    if what == "reportB": reportB(pickle.load(open(HERE+"/rawB.pkl", "rb")), 0.0)
    open(HERE+"/results_rule2.txt", "w").write("".join(open(HERE+"/results_%s.txt" % p).read() for p in "AB" if os.path.exists(HERE+"/results_%s.txt" % p)))
