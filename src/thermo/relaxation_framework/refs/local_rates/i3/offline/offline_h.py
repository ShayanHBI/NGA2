#!/usr/bin/env python
"""Independent offline estimator of the local film relaxation rate R_T (cylinder in imposed analytic field)."""
import argparse, glob, os, sys, tempfile
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import erf

GAMMA, CV = 1.4, 718.0
CP = GAMMA * CV
RGAS = CP - CV
CPL, PHI_L = 4070.0, 1.0760
QMAX = 0.99
COLS = ['x','y','dx','VF','SD','nx','ny','nz','dplane','sig','RHOL','RHOG','TL','TG','PL','PG','ucx','ucy','R_T']

# ---------------------------------------------------------------- similarity solutions
def _rhs(eta, s, pr, beta, hiem):
    f, fp, fpp, F, I = s
    fppp = -f*fpp + (fp*fp - 1.0 if hiem else 0.0)
    return [fp, fpp, fppp, f, np.exp(-pr*F)]

def _integrate(a, pr, hiem, eta_max, **kw):
    return solve_ivp(_rhs, [0.0, eta_max], [0.0, 0.0, a, 0.0, 0.0], args=(pr, 0.0, hiem),
                     method='DOP853', rtol=1e-13, atol=1e-14, **kw)

_cache = {}
def blasius(pr=0.7):
    """Returns f''(0), theta'(0), and a spline eta(f') for Blasius f'''+ff''=0."""
    key = ('B', pr)
    if key in _cache: return _cache[key]
    g = solve_ivp(lambda e, s: [s[1], s[2], -s[0]*s[2]], [0, 20], [0, 0, 1.0], method='DOP853', rtol=1e-13, atol=1e-14)
    ginf = g.y[1, -1]
    a = ginf**-1.5                       # f(eta)=lam g(lam eta), lam=ginf^-1/2
    ev = _integrate(a, pr, False, 12.0, dense_output=True)
    th = 1.0/ev.y[4, -1]
    et = np.linspace(0, 12, 24001)
    fp = ev.sol(et)[1]
    keep = fp <= 0.99999
    spl = CubicSpline(fp[keep], et[keep])
    _cache[key] = (a, th, spl, ev.sol)
    return _cache[key]

def hiemenz(pr=0.7):
    key = ('H', pr)
    if key in _cache: return _cache[key]
    def sign(a):
        e1 = lambda e, s, *args: s[1]-1.0      # f' reaches 1: a too large
        e1.terminal, e1.direction = True, 1
        e2 = lambda e, s, *args: s[2]          # f'' reaches 0 below 1: a too small
        e2.terminal, e2.direction = True, -1
        r = solve_ivp(_rhs, [0, 8], [0, 0, a, 0, 0], args=(pr, 0.0, True), method='DOP853', rtol=1e-13, atol=1e-14, events=[e1, e2])
        return -1.0 if len(r.t_events[1]) else 1.0
    lo, hi = 1.0, 1.5
    for _ in range(80):
        mid = 0.5*(lo+hi)
        if sign(mid) < 0: lo = mid
        else: hi = mid
    a = 0.5*(lo+hi)
    r = _integrate(a, pr, True, 8.0)
    out = (a, 1.0/r.y[4, -1])
    _cache[key] = out
    return out

THETA_B = lambda: blasius(0.7)[1]
C0 = lambda: hiemenz(0.7)[1]      # C(0)=theta'(0)/sqrt(1+0)

def eta_of_q(q):
    return blasius(0.7)[2](np.clip(q, 0.0, QMAX))

# ---------------------------------------------------------------- imposed field
def field(x, y, xc, yc, R, U, lam):
    """Return u, v and G=[[ux,uy],[vx,vy]] (G_ij=du_i/dx_j) of the imposed field; zero for r<=R."""
    xi, et = x-xc, y-yc
    r2 = xi*xi+et*et
    r = np.sqrt(r2)
    gas = r > R
    r2s = np.where(gas, r2, 1.0); rs = np.sqrt(r2s)
    r4, r6 = r2s**2, r2s**3
    A = U*(1.0 - R*R*(xi*xi-et*et)/r4)
    B = -U*2.0*R*R*xi*et/r4
    Ax = -U*R*R*(2*xi/r4 - 4*xi*(xi*xi-et*et)/r6)
    Ay = -U*R*R*(-2*et/r4 - 4*et*(xi*xi-et*et)/r6)
    Bx = -2*U*R*R*(et/r4 - 4*xi*xi*et/r6)
    By = -2*U*R*R*(xi/r4 - 4*xi*et*et/r6)
    z = (rs-R)/lam
    F = erf(z)
    Fp = 2.0/(np.sqrt(np.pi)*lam)*np.exp(-z*z)
    Fx, Fy = Fp*xi/rs, Fp*et/rs
    m = np.where(gas, 1.0, 0.0)
    u, v = m*A*F, m*B*F
    G = np.array([[m*(Ax*F+A*Fx), m*(Ay*F+A*Fy)], [m*(Bx*F+B*Fx), m*(By*F+B*Fy)]])
    return u, v, G

# ---------------------------------------------------------------- exact geometry
def arc_in_cell(xc, yc, dx, cx, cy, R):
    """Length of circle (centre cx,cy radius R) inside the square cell centred (xc,yc) of size dx; analytic."""
    x0, x1, y0, y1 = xc-dx/2, xc+dx/2, yc-dx/2, yc+dx/2
    ph = []
    for xe in (x0, x1):
        c = (xe-cx)/R
        if abs(c) < 1.0-1e-14:
            a = np.arctan2(np.sqrt((1-c)*(1+c)), c); ph += [a, -a]
    for ye in (y0, y1):
        s = (ye-cy)/R
        if abs(s) < 1.0-1e-14:
            a = np.arctan2(s, np.sqrt((1-s)*(1+s))); ph += [a, np.pi-a]
    if not ph: return 0.0
    ph = np.sort(np.mod(np.array(ph), 2*np.pi))
    nxt = np.append(ph[1:], ph[0]+2*np.pi)
    mid = 0.5*(ph+nxt)
    px, py = cx+R*np.cos(mid), cy+R*np.sin(mid)
    tl = 1e-12*dx
    ins = (px >= x0-tl) & (px <= x1+tl) & (py >= y0-tl) & (py <= y1+tl)
    return float(np.sum((nxt-ph)[ins])*R)

# ---------------------------------------------------------------- input and properties
def read_input(fn):
    d = {}
    for ln in open(fn):
        if ':' in ln and not ln.strip().startswith('#'):
            k, v = ln.split(':', 1)
            d[k.strip()] = v.strip()
    P = dict(D=float(d['Drop diameter']), U=float(d['Uinf']), Tinf=float(d['Gas temperature']), p=float(d['Gas pressure']),
             Re=float(d['Reynolds number']), Pr=float(d['Prandtl number']), kl=float(d['Liquid conductivity']),
             lam=float(d['Initial layer thickness']), mur=float(d.get('Viscosity ratio', 'nan')))
    P['R'] = 0.5*P['D']; P['xc'] = 8*P['D']; P['yc'] = 0.0
    P['rho_inf'] = P['p']/(RGAS*P['Tinf'])
    P['mug'] = P['rho_inf']*P['U']*P['D']/P['Re']
    P['kg'] = CP*P['mug']/P['Pr']
    return P

def series(Al, Ag):
    with np.errstate(divide='ignore', invalid='ignore'):
        return 1.0/(1.0/Al + 1.0/Ag)

# ---------------------------------------------------------------- the estimator
def estimate(dat, P, mode, lfloor, aIsrc='exact', nsrc='exact', gsrc='exact'):
    x, y, dx, VF = dat['x'], dat['y'], dat['dx'], dat['VF']
    R, xc, yc = P['R'], P['xc'], P['yc']
    n = len(x)
    out = {}
    # exact geometry
    aI_ex = np.array([arc_in_cell(x[i], y[i], dx[i], xc, yc, R) for i in range(n)])/dx**2
    aI = aI_ex if aIsrc == 'exact' else dat['SD']
    rr = np.hypot(x-xc, y-yc)
    nex = np.stack([(x-xc)/rr, (y-yc)/rr])
    ngx, ngy = dat['sig']*dat['nx'], dat['sig']*dat['ny']
    ng = np.stack([ngx, ngy])
    nrm = np.sqrt(ngx**2+ngy**2+(dat['sig']*dat['nz'])**2)
    ns = np.stack([ngx, ngy])/nrm
    nuse = nex if nsrc == 'exact' else ns
    d = np.argmax(np.abs(ng), axis=0); sd = np.where(ng[d, np.arange(n)] >= 0, 1.0, -1.0)
    dE = np.argmax(np.abs(nex), axis=0); sdE = np.where(nex[dE, np.arange(n)] >= 0, 1.0, -1.0)
    out['stencil_diff'] = (d != dE) | (sd != sdE)
    ed = np.stack([(d == 0).astype(float), (d == 1).astype(float)])
    def row(r): return x + r*sd*dx*ed[0], y + r*sd*dx*ed[1]
    x1, y1p = row(1); x2, y2p = row(2)
    ymeas = np.hypot(x1-xc, y1p-yc) - R
    # properties
    nug = P['mug']/dat['RHOG']
    kg, Pr = P['kg'], P['Pr']
    # strain film at row 2
    def Uc(xp, yp):
        if gsrc == 'exact': return field(xp, yp, xc, yc, R, P['U'], P['lam'])[:2]
        fl = lambda a, b: field(a, b, xc, yc, R, P['U'], P['lam'])
        return 0.5*(fl(xp-dx/2, yp)[0]+fl(xp+dx/2, yp)[0]), 0.5*(fl(xp, yp-dx/2)[1]+fl(xp, yp+dx/2)[1])
    if gsrc == 'exact': _, _, G = field(x2, y2p, xc, yc, R, P['U'], P['lam'])
    else:
        G = np.zeros((2, 2, n))
        for j, (ex, ey) in enumerate(((1.0, 0.0), (0.0, 1.0))):
            up = Uc(x2+ex*dx, y2p+ey*dx); um = Uc(x2-ex*dx, y2p-ey*dx)
            for i in range(2): G[i, j] = (up[i]-um[i])/(2*dx)
    trG = G[0, 0]+G[1, 1]
    def nGn_of(nn): return nn[0]*(G[0, 0]*nn[0]+G[0, 1]*nn[1]) + nn[1]*(G[1, 0]*nn[0]+G[1, 1]*nn[1])
    Ds_e, Ds_s = trG - nGn_of(nex), trG - nGn_of(ns)
    Ds = Ds_e if nsrc == 'exact' else Ds_s
    tx, ty = -nex[1], nex[0]
    shear = tx*(G[0, 0]*nex[0]+G[0, 1]*nex[1]) + ty*(G[1, 0]*nex[0]+G[1, 1]*nex[1])
    angle = np.degrees(np.arccos(np.clip(ns[0]*nex[0]+ns[1]*nex[1], -1, 1)))
    h_str = C0()*(Pr/0.7)**0.4*kg*np.sqrt(np.maximum(Ds, 0.0)/nug)
    # inversion film
    def inv(ucx, ucy):
        u1, v1 = Uc(x1, y1p)
        u2, v2 = Uc(x2, y2p)
        def tmag(u, v):
            du, dv = u-ucx, v-ucy
            dn = du*nuse[0]+dv*nuse[1]
            return np.hypot(du-dn*nuse[0], dv-dn*nuse[1])
        t1, t2 = tmag(u1, v1), tmag(u2, v2)
        with np.errstate(divide='ignore', invalid='ignore'):
            q = np.where(t2 > 0, t1/t2, 0.0)
        q = np.minimum(q, QMAX)
        eta1 = eta_of_q(q)
        with np.errstate(divide='ignore', invalid='ignore'):
            h = THETA_B()*(Pr/0.7)**(1/3)*kg*eta1/ymeas
        h = np.where(ymeas > 1e-9*dx, h, np.nan)
        return h, q, eta1
    uce, vce = Uc(x, y)
    h_inv, q, eta1 = inv(uce, vce)
    h_inv_d, q_d, _ = inv(dat['ucx'], dat['ucy'])
    # floors
    with np.errstate(divide='ignore'):
        h_Fg = 2*kg*aI/(1.0-VF)
        h_Fl = 2*P['kl']*aI/VF
    def rate(h_inv_):
        if mode == 'inversion': hg = h_inv_
        elif mode == 'strain': hg = h_str
        else: hg = np.maximum(h_str, h_Fg)
        hl = np.maximum(0.0, h_Fl) if (lfloor == 'all' or mode == 'hybrid') else np.zeros(n)
        return aI*hl, aI*hg, series(aI*hl, aI*hg)
    Al, Ag, RT = rate(h_inv)
    _, _, RT_d = rate(h_inv_d)
    out['active'] = (h_str > 0) & ((h_str > h_Fg) if mode == 'hybrid' else True) if mode != 'inversion' else np.zeros(n, bool)
    out.update(aI=aI_ex, h_str=h_str, h_inv=h_inv, h_Fg=h_Fg, h_Fl=h_Fl, A_l=Al, A_g=Ag, R_T_off=RT, R_T_off_ucdump=RT_d,
               q=q, eta1=eta1, y1=ymeas, D_s=Ds, D_s_exactn=Ds_e, D_s_solvern=Ds_s, shear=shear, angle=angle, nex=nex, ng=ng)
    out['theta'] = np.degrees(np.arctan2(np.abs(y-yc), -(x-xc)))
    return out

# ---------------------------------------------------------------- driver
def load_dump(run_dir):
    files = sorted(glob.glob(os.path.join(run_dir, 'monitor', '*_interfacialcells_*.txt')))
    if not files: sys.exit('no cutcell dump in '+run_dir)
    arrs, fid = [], []
    for i, f in enumerate(files):
        a = np.loadtxt(f, comments='#', ndmin=2)
        if a.size == 0: continue
        arrs.append(a); fid += [i]*len(a)
    A = np.vstack(arrs)
    dat = {c: A[:, i] for i, c in enumerate(COLS)}
    dat['file'] = np.array(fid)
    return dat, files

def compare(run_dir, inp, mode, lfloor, quiet=False, csv=True, aIsrc='exact', nsrc='exact', gsrc='exact'):
    P = read_input(inp)
    dat, files = load_dump(run_dir)
    o = estimate(dat, P, mode, lfloor, aIsrc, nsrc, gsrc)
    n = len(dat['x'])
    D, R = P['D'], P['R']
    Rs, Roff, Rd = dat['R_T'], o['R_T_off'], o['R_T_off_ucdump']
    ok = np.isfinite(Roff) & (Roff > 0)
    ratio = np.abs(Rs/np.where(ok, Roff, 1.0)-1.0)
    okd = np.isfinite(Rd) & (Rd > 0)
    ratio_d = np.abs(Rs/np.where(okd, Rd, 1.0)-1.0)
    res = dict(ratio=np.where(ok, ratio, np.nan), ok=ok)
    if not quiet:
        print(f'run {run_dir}: {n} cells from {len(files)} file(s); mode={mode} liquid-floor={lfloor} aI-source={aIsrc} normal-source={nsrc} grad-source={gsrc}')
        print(f'cells where n_exact selects a different (d,sd): {int(o["stencil_diff"].sum())}')
        print(f'cells with y1<=0 (h_inv undefined, nan): {int(np.sum(~np.isfinite(o["h_inv"])))}; cells with q=0 from |u_t2|=0: {int(np.sum(o["q"]==0))}')
        hdr = f'{"theta bin":>10} {"N":>5} {"med|r-1|":>10} {"max|r-1|":>10}'
        if mode == 'inversion': hdr += f' | {"med(ucdump)":>12} {"max(ucdump)":>12}'
        hdr += f' | {"N(str)":>6} {"med(str)":>10}'
        hdr += f' | {"N(Roff=0)":>9} {"max R_T_sol":>12}'
        print(hdr)
        for b in range(18):
            m = (o['theta'] >= 10*b) & (o['theta'] < 10*(b+1) + (1e-9 if b == 17 else 0))
            mk, mz = m & ok, m & ~ok
            if m.sum() == 0: continue
            s = f'{10*b:>4}-{10*(b+1):<4} {mk.sum():>5} '
            s += f'{np.median(ratio[mk]):>10.3e} {ratio[mk].max():>10.3e}' if mk.any() else f'{"-":>10} {"-":>10}'
            if mode == 'inversion':
                mkd = m & okd
                s += f' | {np.median(ratio_d[mkd]):>12.3e} {ratio_d[mkd].max():>12.3e}' if mkd.any() else f' | {"-":>12} {"-":>12}'
            ms = mk & o['active']
            s += f' | {ms.sum():>6} ' + (f'{np.median(ratio[ms]):>10.3e}' if ms.any() else f'{"-":>10}')
            s += f' | {mz.sum():>9} ' + (f'{np.abs(Rs[mz]).max():>12.3e}' if mz.any() else f'{"-":>12}')
            print(s)
        dx = dat['dx']
        for i in range(len(files)):
            m = dat['file'] == i
            print(f'file {i}: sum SD*dx^2={np.sum(dat["SD"][m]*dx[m]**2):.9e}  sum aI_exact*dx^2={np.sum(o["aI"][m]*dx[m]**2):.9e}  (pi*D={np.pi*D:.9e})')
        ex = o['aI'] > 0
        print(f'median |SD/aI_exact-1| = {np.median(np.abs(dat["SD"][ex]/o["aI"][ex]-1)):.3e}')
        cosang = np.clip(np.sum(o['ng']*o['nex'], axis=0)/np.maximum(np.hypot(o['ng'][0], o['ng'][1]), 1e-300), -1, 1)
        ang = np.degrees(np.arccos(cosang))
        print(f'angle(sig*n, n_exact) deg: median {np.median(ang):.3f} max {ang.max():.3f}')
        ms = ok & o['active']
        print(f'strain-active cells: N={ms.sum()} median |r-1| {np.median(ratio[ms]) if ms.any() else np.nan:.3e}; others (N={(ok&~o["active"]).sum()}) median {np.median(ratio[ok&~o["active"]]) if (ok&~o["active"]).any() else np.nan:.3e}')
        if os.environ.get('LIST_STRAIN'):
            for i in np.where(ms)[0]:
                print(f'  str cell x={dat["x"][i]:.6e} y={dat["y"][i]:.6e} angle={o["angle"][i]:.3f} theta={o["theta"][i]:.2f} VF={dat["VF"][i]:.4f} shear/Ds={o["shear"][i]/o["D_s_exactn"][i]:.4f} r={Rs[i]/Roff[i]:.5f}')
        print(f'overall |r-1| (R_T_off>0, N={ok.sum()}): median {np.median(ratio[ok]) if ok.any() else np.nan:.3e} max {ratio[ok].max() if ok.any() else np.nan:.3e}')
    if csv:
        names = ['theta','aI_exact','aI_solver','h_str','h_inv','h_Fg','h_Fl','A_l','A_g','R_T_off','R_T_off_ucdump','R_T_solver','q','eta1','y1','D_s','D_s_exactn','D_s_solvern','shear_tGn','angle_ng_nex']
        cols = [o['theta'], o['aI'], dat['SD'], o['h_str'], o['h_inv'], o['h_Fg'], o['h_Fl'], o['A_l'], o['A_g'], o['R_T_off'],
                o['R_T_off_ucdump'], Rs, o['q'], o['eta1'], o['y1'], o['D_s'], o['D_s_exactn'], o['D_s_solvern'], o['shear'], o['angle']]
        head = ['x','y','dx','VF'] + names
        M = np.column_stack([dat['x'], dat['y'], dat['dx'], dat['VF']] + cols)
        np.savetxt(os.path.join(run_dir, 'offline_cells.csv'), M, delimiter=',', header=','.join(head), comments='', fmt='%.12e')
    res['o'] = o
    return res

# ---------------------------------------------------------------- self-tests
def selftest():
    allok = True
    def rep(name, cond, msg):
        nonlocal allok
        allok &= bool(cond)
        print(('PASS ' if cond else 'FAIL ')+name+': '+msg)
    aB, thB, spl, sol = blasius(0.7)
    rep('T1', abs(aB-0.4696) < 1e-4 and abs(thB-0.4139) < 1e-4, f"Blasius f''(0)={aB:.6f} (0.4696), theta'(0)={thB:.6f} (0.4139)")
    q = np.array([0.01, 0.2, 0.5, 0.9, 0.99]); e = spl(q)
    err = max(abs(sol(ei)[1]-qi) for ei, qi in zip(e, q))
    rep('T1b', err < 1e-9, f'eta1(q) spline round-trip max |f(eta1)-q|={err:.2e}; eta1(0.99)={e[-1]:.5f}')
    aH, thH = hiemenz(0.7)
    rep('T2', abs(aH-1.2326) < 1e-4 and abs(thH-0.4959) < 1e-4, f"Hiemenz f''(0)={aH:.6f} (1.2326), theta'(0)={thH:.6f} (0.4959)")
    # T3
    D = 1e-3; R = D/2; dl = D/64; cx = 8*D
    I = np.arange(int((cx-R)/dl)-2, int((cx+R)/dl)+3); J = np.arange(int(-R/dl)-2, int(R/dl)+3)
    tot = sum(arc_in_cell((i+0.5)*dl, (j+0.5)*dl, dl, cx, 0.0, R) for i in I for j in J)
    rep('T3', abs(tot/(np.pi*D)-1) < 1e-6, f'sum arcs/(pi D)-1 = {tot/(np.pi*D)-1:.2e} (sum={tot:.12e}, pi D={np.pi*D:.12e})')
    # T4 (+ gradient check by finite differences)
    U, lam = 50.0, 1.2e-5
    r = 1.1*R
    _, _, G = field(np.array([cx-r]), np.array([0.0]), cx, 0.0, R, U, lam)
    Ds = (G[0, 0]+G[1, 1] - G[0, 0])[0]       # n=(-1,0): n.G.n=G_xx
    ex = erf((r-R)/lam)*2*U*R*R/r**3
    rep('T4', abs(Ds/ex-1) < 1e-10, f'D_s={Ds:.10e} expected {ex:.10e} rel.err={abs(Ds/ex-1):.2e}')
    xs, ys, h = np.array([cx-1.3*R]), np.array([0.6*R]), 1e-9
    _, _, G = field(xs, ys, cx, 0.0, R, U, 1e-4)
    up = field(xs+h, ys, cx, 0.0, R, U, 1e-4); um = field(xs-h, ys, cx, 0.0, R, U, 1e-4)
    vp = field(xs, ys+h, cx, 0.0, R, U, 1e-4); vm = field(xs, ys-h, cx, 0.0, R, U, 1e-4)
    Gfd = np.array([[(up[0]-um[0])/(2*h), (vp[0]-vm[0])/(2*h)], [(up[1]-um[1])/(2*h), (vp[1]-vm[1])/(2*h)]])[:, :, 0]
    gerr = np.max(np.abs(Gfd-G[:, :, 0]))/np.max(np.abs(G))
    rep('T4b', gerr < 1e-6, f'analytic G vs central differences: max rel diff {gerr:.2e}')
    # T5
    tmp = tempfile.mkdtemp(prefix='t5_', dir=os.path.dirname(os.path.abspath(__file__)))
    inp = os.path.join(tmp, 'input')
    open(inp, 'w').write('Drop diameter : 1.0e-3\nUinf : 50\nGas temperature : 350\nGas pressure : 101325\nReynolds number : 3000\n'
                         'Prandtl number : 0.71\nViscosity ratio : 1e4\nLiquid conductivity : 0.6\nInitial layer thickness : 1.2e-5\n')
    P = read_input(inp)
    cells = []
    sub = (np.arange(100)+0.5)/100
    for i in I:
        for j in J:
            xc_, yc_ = (i+0.5)*dl, (j+0.5)*dl
            if arc_in_cell(xc_, yc_, dl, cx, 0.0, R) <= 0: continue
            X, Y = np.meshgrid(xc_+(sub-0.5)*dl, yc_+(sub-0.5)*dl)
            vf = np.mean(np.hypot(X-cx, Y) <= R)
            if 0.01 < vf < 0.99: cells.append((xc_, yc_, vf))
    c = np.array(cells); n = len(c)
    rr = np.hypot(c[:, 0]-cx, c[:, 1])
    nxs, nys = (c[:, 0]-cx)/rr, c[:, 1]/rr
    aI = np.array([arc_in_cell(c[i, 0], c[i, 1], dl, cx, 0.0, R) for i in range(n)])/dl**2
    u, v, _ = field(c[:, 0], c[:, 1], cx, 0.0, R, P['U'], P['lam'])
    dat = dict(x=c[:, 0], y=c[:, 1], dx=np.full(n, dl), VF=c[:, 2], SD=aI, nx=nxs, ny=nys, nz=np.zeros(n), dplane=np.zeros(n),
               sig=np.ones(n), RHOL=np.full(n, 1e3), RHOG=np.full(n, P['rho_inf']), TL=np.full(n, 300.0), TG=np.full(n, 350.0),
               PL=np.full(n, P['p']), PG=np.full(n, P['p']), ucx=u, ucy=v, R_T=np.zeros(n))
    dat['R_T'] = estimate(dat, P, 'hybrid', 'all')['R_T_off']
    os.makedirs(os.path.join(tmp, 'monitor'))
    np.savetxt(os.path.join(tmp, 'monitor', 'synth_interfacialcells_0001.txt'), np.column_stack([dat[k] for k in COLS]), header=' '.join(COLS), fmt='%.17e')
    res = compare(tmp, inp, 'hybrid', 'all', quiet=True, csv=False)
    mx = np.nanmax(res['ratio'])
    rep('T5', mx < 1e-12 and res['ok'].sum() == n, f'{n} synthetic cut cells, max|R_T_sol/R_T_off-1|={mx:.2e}, cells with R_T_off>0: {res["ok"].sum()}')
    import shutil; shutil.rmtree(tmp)
    print('ALL PASS' if allok else 'SOME FAIL')
    return allok

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--run-dir'); ap.add_argument('--input')
    ap.add_argument('--mode', choices=['strain', 'inversion', 'hybrid'], default='hybrid')
    ap.add_argument('--liquid-floor', choices=['hybrid', 'all'], default='hybrid')
    ap.add_argument('--aI-source', choices=['exact', 'solver'], default='exact')
    ap.add_argument('--normal-source', choices=['exact', 'solver'], default='exact')
    ap.add_argument('--grad-source', choices=['exact', 'discrete'], default='exact')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest: sys.exit(0 if selftest() else 1)
    if not a.run_dir or not a.input: ap.error('--run-dir and --input required')
    compare(a.run_dir, a.input, a.mode, a.liquid_floor, aIsrc=a.aI_source, nsrc=a.normal_source, gsrc=a.grad_source)
