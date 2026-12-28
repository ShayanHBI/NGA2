#!/usr/bin/env python
"""Post-processing of the theta-binned wall diagnostics: Nusselt number vs boundary-layer references."""
import argparse, glob, os, sys, tempfile, shutil
import numpy as np
from scipy.interpolate import CubicSpline, UnivariateSpline

sys.path.insert(0, os.path.expanduser('~/Desktop/local_rates/estimators'))
from bl import FS, march                      # noqa: E402

GAMMA, CV = 1.4, 718.0
CP = GAMMA*CV
RGAS = CP-CV
HEAD = ['t', 'k', 'theta', 'A', 'q_act', 'q_pre', 'TL', 'TG', 'PG', 'n']
DTH = 5.0

def read_input(fn):
    d = {}
    for ln in open(fn):
        if ':' in ln and not ln.strip().startswith('#'):
            k, v = ln.split(':', 1); d[k.strip()] = v.strip()
    P = dict(D=float(d['Drop diameter']), U=float(d['Uinf']), Tinf=float(d['Gas temperature']), p=float(d['Gas pressure']),
             Re=float(d['Reynolds number']), Pr=float(d['Prandtl number']))
    P['rho'] = P['p']/(RGAS*P['Tinf']); P['mug'] = P['rho']*P['U']*P['D']/P['Re']
    P['kg'] = CP*P['mug']/P['Pr']; P['nu'] = P['mug']/P['rho']
    return P

# ---------------------------------------------------------------- data
def load_theta(run_dir):
    files = sorted(glob.glob(os.path.join(run_dir, 'monitor', '*_theta.txt')))
    if not files: sys.exit('no *_theta.txt in '+run_dir)
    rows = []
    for f in files:
        with open(f) as fh: hdr = fh.readline().replace('#', '').split()
        new = hdr[:len(HEAD)-1] == [h for h in HEAD if h != 'q_pre']   # files written without q_pre (dropped 2026-12-14)
        if hdr[:len(HEAD)] != HEAD and not new: sys.exit(f'unexpected header in {f}: {hdr}')
        a = np.loadtxt(f, comments='#', ndmin=2)
        if new and a.size: a = np.insert(a, 5, np.nan, axis=1)
        if a.size: rows.append(a)
    A = np.vstack(rows)
    A = A[np.argsort(A[:, 0], kind='stable')]
    tt, inv = np.unique(A[:, 0], return_inverse=True)
    nb = int(A[:, 1].max())
    per = np.full((len(tt), nb, 8), np.nan)          # theta A q_act q_pre TL TG PG n per period per bin
    for r, i in zip(A, inv): per[i, int(r[1])-1] = r[2:]
    return tt, per

def period_average(tt, per, ta, tb):
    """Length-weighted average over periods with end time in [ta,tb]; first period starts at t=0."""
    length = np.diff(np.concatenate([[0.0], tt]))
    m = (tt >= ta*(1-1e-12)) & (tt <= tb*(1+1e-12))
    if not m.any(): return None
    w = length[m]/length[m].sum()
    X = per[m]
    th = X[0, :, 0]
    Av = np.einsum('p,pk->k', w, X[:, :, 1])
    def avg(c):
        num = np.einsum('p,pk->k', w, X[:, :, c]*X[:, :, 1])   # area-weighted per period (A_k as weight)
        with np.errstate(divide='ignore', invalid='ignore'): return num/Av
    return dict(theta=th, A=Av, q_act=avg(2), q_pre=avg(3), TL=avg(4), TG=avg(5), PG=avg(6), nper=int(m.sum()))

# ---------------------------------------------------------------- physics
def edge(PG, P):
    T0 = P['Tinf']+P['U']**2/(2*CP)
    p0 = P['p']*(T0/P['Tinf'])**(GAMMA/(GAMMA-1))
    with np.errstate(invalid='ignore'):
        ue2 = 2*CP*T0*(1-(PG/p0)**((GAMMA-1)/GAMMA))
    ue2 = np.where(PG > p0, 0.0, ue2)
    Taw = T0-(1-np.sqrt(P['Pr']))*ue2/(2*CP)
    return np.sqrt(np.maximum(ue2, 0.0)), Taw, T0, p0

_c0 = {}
def C0():
    if 'c' not in _c0: _c0['c'] = FS(beta=1.0, Pr=0.7).thp0       # Hiemenz theta'(0), Pr=0.7
    return _c0['c']

def bl_reference(ue, xi, due, smax, Pr):
    """March Nu_D/sqrt(Re_D)=theta'(0)*ue/sqrt(xi) (R=1,U=1 scaling); returns (spline in s, s_end, status)."""
    ds = np.radians(10.0)/64
    s = np.arange(0.0, smax+ds, ds)
    u, x, du = ue(s), xi(s), due(s)
    bad = np.where(u[1:] <= 0)[0]
    if len(bad): s, u, x, du = s[:bad[0]+1], u[:bad[0]+1], x[:bad[0]+1], du[:bad[0]+1]
    beta = np.empty_like(s); beta[0] = 1.0; beta[1:] = 2*x[1:]*du[1:]/u[1:]**2
    r = march(s, u, x, beta, Pr=Pr)
    n = len(r['s'])
    g = np.empty(n)
    g[0] = r['th1w'][0]*np.sqrt(2*du[0])
    g[1:] = r['th1w'][1:]*u[1:n]/np.sqrt(x[1:n])
    return CubicSpline(r['s'], g), r['s'][-1], r['status'], r

def potential_ref(Pr, smax=np.radians(130.0)):
    return bl_reference(lambda s: 2*np.sin(s), lambda s: 2*(1-np.cos(s)), lambda s: 2*np.cos(s), smax, Pr)

def measured_ref(th_deg, ue_over_U, Pr, smooth):
    """Odd-extended smoothing spline of U_e/U(theta) (rms tolerance `smooth` in U), then the march."""
    s = np.radians(th_deg)
    xs = np.concatenate([-s[::-1], s]); ys = np.concatenate([-ue_over_U[::-1], ue_over_U])
    spl = UnivariateSpline(xs, ys, k=3, s=len(xs)*smooth**2 if smooth > 0 else 0)
    A = spl.antiderivative(); A0 = A(0.0)
    return bl_reference(lambda t: spl(t), lambda t: A(t)-A0, lambda t: spl.derivative()(t), s.max(), Pr)

def churchill_bernstein(Re, Pr):
    return 0.3+0.62*Re**0.5*Pr**(1/3)/(1+(0.4/Pr)**(2/3))**0.25*(1+(Re/282000)**(5/8))**0.8

# ---------------------------------------------------------------- analysis
def analyse(av, P, smooth, refs=None):
    th, A = av['theta'], av['A']
    D, kg, Re = P['D'], P['kg'], P['Re']
    ue, Taw, T0, p0 = edge(av['PG'], P)
    Cp = (av['PG']-P['p'])/(0.5*P['rho']*P['U']**2)
    dT = Taw-av['TL']
    with np.errstate(divide='ignore', invalid='ignore'):
        Nu_act = av['q_act']*D/(kg*dT); Nu_pre = av['q_pre']*D/(kg*dT)
    r = dict(theta=th, A=A, Cp=Cp, ue=ue/P['U'], Taw=Taw, TL=av['TL'], TG=av['TG'], PG=av['PG'], q_act=av['q_act'], q_pre=av['q_pre'],
             Nu_act=Nu_act, Nu_pre=Nu_pre, Nu_act_sqRe=Nu_act/np.sqrt(Re), Nu_pre_sqRe=Nu_pre/np.sqrt(Re), dT=dT)
    # references
    pot = refs['pot'] if refs else potential_ref(P['Pr'])
    ok = (A > 0) & np.isfinite(av['PG'])
    # contiguous valid bins from the stagnation point
    nv = np.argmin(ok) if not ok.all() else len(ok)
    meas = measured_ref(th[:nv], r['ue'][:nv], P['Pr'], smooth) if nv >= 6 else None
    sc = np.radians(th)
    def ev(ref):
        if ref is None: return np.full(len(th), np.nan)
        spl, send = ref[0], ref[1]
        return np.where(sc <= send, spl(np.minimum(sc, send)), np.nan)
    r['ref_pot_sqRe'], r['ref_meas_sqRe'] = ev(pot), ev(meas)
    r['Nu_ref_pot'], r['Nu_ref_meas'] = r['ref_pot_sqRe']*np.sqrt(Re), r['ref_meas_sqRe']*np.sqrt(Re)
    with np.errstate(divide='ignore', invalid='ignore'):
        r['ratio_meas'] = Nu_act/r['Nu_ref_meas']; r['ratio_pot'] = Nu_act/r['Nu_ref_pot']
    r['pot'], r['meas'] = pot, meas
    # integrals
    fr = (th <= 60.0) & (A > 0) & np.isfinite(r['q_act']) & np.isfinite(dT)
    al = (A > 0) & np.isfinite(r['q_act']) & np.isfinite(dT)
    qa = r['q_act']*A
    I = {}
    I['Nu_front'] = D*qa[fr].sum()/(kg*(A*dT)[fr].sum())
    I['Nu_all_sumA'] = D*qa[al].sum()/(kg*(A*dT)[al].sum())
    I['Nu_all_piD'] = D*qa[al].sum()/(kg*(np.pi*D)*(A*dT)[al].sum()/A[al].sum())
    I['sumA'] = A[al].sum(); I['piD'] = np.pi*D
    for nm, key in (('pot', 'Nu_ref_pot'), ('meas', 'Nu_ref_meas')):
        m = fr & np.isfinite(r[key])
        I['Nu_front_ref_'+nm] = (r[key][m]*(A*dT)[m]).sum()/(A*dT)[m].sum() if m.any() else np.nan
    r['I'] = I
    # Hiemenz references
    cc = C0()*(P['Pr']/0.7)**0.4
    I['hiem_pot_sqRe'] = cc*np.sqrt(4.0)
    m20 = (th <= 20.0) & (A > 0) & np.isfinite(ue)
    if m20.any():
        s_ = 0.5*D*np.radians(th[m20])
        a_meas = (ue[m20]*s_).sum()/(s_**2).sum()
        I['a_meas'] = a_meas; I['a_pot'] = 4*P['U']/D
        I['hiem_meas_sqRe'] = cc*np.sqrt(a_meas*D/P['U'])
    else: I['a_meas'] = I['hiem_meas_sqRe'] = np.nan
    I['CB'] = churchill_bernstein(Re, P['Pr'])
    return r

def write_outputs(r, run_dir, P, tag, t1, t2):
    out = os.path.join(run_dir, 'post'); os.makedirs(out, exist_ok=True)
    keys = ['theta', 'A', 'Cp', 'ue', 'Taw', 'TL', 'TG', 'PG', 'q_act', 'q_pre', 'Nu_act', 'Nu_pre', 'Nu_act_sqRe', 'Nu_pre_sqRe',
            'Nu_ref_meas', 'Nu_ref_pot', 'ref_meas_sqRe', 'ref_pot_sqRe', 'ratio_meas', 'ratio_pot']
    np.savetxt(os.path.join(out, f'nu_theta{tag}.csv'), np.column_stack([r[k] for k in keys]), delimiter=',', header=','.join(keys), comments='', fmt='%.10e')
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    m = r['theta'] <= 180
    ax.plot(r['theta'][m], r['Nu_act_sqRe'][m], 'o', ms=3, label='act')
    ax.plot(r['theta'][m], r['Nu_pre_sqRe'][m], 's', ms=3, mfc='none', label='pre')
    ax.plot(r['theta'][m], r['ref_meas_sqRe'][m], '-', label=r'BL, measured $U_e$')
    ax.plot(r['theta'][m], r['ref_pot_sqRe'][m], '--', label=r'BL, potential $U_e$')
    ax.set_xlabel(r'$\theta$ [deg]'); ax.set_ylabel(r'$Nu_D/\sqrt{Re_D}$'); ax.set_xlim(0, 180); ax.legend(fontsize=8)
    ax.set_title(f'{os.path.basename(os.path.abspath(run_dir))}  t/(D/U) in [{t1:g},{t2:g}]', fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(out, f'nu_theta{tag}.pdf')); plt.close(fig)
    return out

def fmt(v, f='%10.3e'): return (f % v) if np.isfinite(v) else '       nan'

def report(r, P):
    print(f'{"theta":>6} {"A[m]":>10} {"Cp":>8} {"Ue/U":>7} {"Taw":>8} {"TL":>8} {"Nu_act":>8} {"Nu_pre":>8} {"Nu_ref(m)":>9} {"Nu_ref(p)":>9} {"act/ref(m)":>10} {"act/ref(p)":>10}')
    for i in np.where(r['theta'] <= 90)[0]:
        print(f'{r["theta"][i]:6.1f} {fmt(r["A"][i])} {fmt(r["Cp"][i], "%8.4f")} {fmt(r["ue"][i], "%7.4f")} {fmt(r["Taw"][i], "%8.3f")} {fmt(r["TL"][i], "%8.3f")} '
              f'{fmt(r["Nu_act"][i], "%8.2f")} {fmt(r["Nu_pre"][i], "%8.2f")} {fmt(r["Nu_ref_meas"][i], "%9.2f")} {fmt(r["Nu_ref_pot"][i], "%9.2f")} '
              f'{fmt(r["ratio_meas"][i], "%10.4f")} {fmt(r["ratio_pot"][i], "%10.4f")}')

def run(run_dir, inp, t1, t2, smooth, quiet=False, tag=''):
    P = read_input(inp)
    tt, per = load_theta(run_dir)
    tD = P['D']/P['U']
    ta, tb, tm = t1*tD, t2*tD, 0.5*(t1+t2)*tD
    av = period_average(tt, per, ta, tb)
    if av is None: sys.exit(f'no periods with t in [{t1},{t2}]*D/U; file spans [{tt[0]/tD:.4g},{tt[-1]/tD:.4g}]')
    r = analyse(av, P, smooth)
    refs = dict(pot=r['pot'])
    h1 = period_average(tt, per, ta, tm); h2 = period_average(tt, per, tm*(1+1e-9), tb)
    I = r['I']
    if not quiet:
        print(f'run {run_dir}: {len(tt)} periods in file(s), {av["nper"]} used, window [{t1:g},{t2:g}] D/U; Re={P["Re"]:g} Pr={P["Pr"]:g} k_g={P["kg"]:.4f}')
        report(r, P)
        print(f'Nu_front (th<=60, sumA-weighted) = {I["Nu_front"]:.4f}; whole surface: sumA {I["Nu_all_sumA"]:.4f}  pi*D {I["Nu_all_piD"]:.4f}  (sumA={I["sumA"]:.6e}, piD={I["piD"]:.6e})')
        print(f'reference front integrals (same weights): BL measured Ue {I["Nu_front_ref_meas"]:.4f}, potential {I["Nu_front_ref_pot"]:.4f}')
        for nm, h in (('first half', h1), ('second half', h2)):
            if h is None: print(f'drift {nm}: no periods'); continue
            rh = analyse(h, P, smooth, refs); I['Nu_front_'+nm] = rh['I']['Nu_front']
            print(f'drift {nm}: Nu_front={rh["I"]["Nu_front"]:.4f} Nu_all_sumA={rh["I"]["Nu_all_sumA"]:.4f} ({h["nper"]} periods)')
        if h1 is not None and h2 is not None:
            a, b = I['Nu_front_first half'], I['Nu_front_second half']
            print(f'drift (second-first)/mean of Nu_front = {(b-a)/(0.5*(a+b)):.3e}')
        print(f'Hiemenz: C(0)={C0():.4f}; Nu/sqrtRe = C0(Pr/0.7)^0.4 sqrt(aD/U): a_pot=4U/D -> {I["hiem_pot_sqRe"]:.4f};  a_meas={I["a_meas"]:.4g} 1/s (a_meas/a_pot={I["a_meas"]/I["a_pot"]:.4f}) -> {I["hiem_meas_sqRe"]:.4f}')
        print(f'Nu_act/sqrtRe first bin: {r["Nu_act_sqRe"][0]:.4f}; BL potential end station {np.degrees(r["pot"][1]):.2f} deg ({r["pot"][2]}); '
              f'measured {("%.2f deg (%s)" % (np.degrees(r["meas"][1]), r["meas"][2])) if r["meas"] else "n/a"}')
        print(f'Churchill-Bernstein Nu_D = {I["CB"]:.3f}  (/sqrtRe = {I["CB"]/np.sqrt(P["Re"]):.4f})')
        print('wrote', write_outputs(r, run_dir, P, tag, t1, t2))
    return r, P

# ---------------------------------------------------------------- self-test
def selftest():
    ok = True
    def rep(n, c, m):
        nonlocal ok; ok &= bool(c); print(('PASS ' if c else 'FAIL ')+n+': '+m)
    # (i)/(ii): marcher checks
    spl, send, status, res = potential_ref(0.7)
    g0 = res['th1w'][0]*np.sqrt(2*2.0)
    rep('V(i)', abs(g0/0.9917-1) < 2e-4, f'potential march Nu/sqrtRe at theta->0 = {g0:.5f} (0.9917 = 2*C0, C0={C0():.5f}); at 2.5 deg {float(spl(np.radians(2.5))):.5f}')
    print(f'INFO (ii): potential-flow march ends at {np.degrees(send):.2f} deg: {status}')
    # synthetic data from Nu_ref(potential)
    tmp = tempfile.mkdtemp(prefix='nu_', dir=os.path.dirname(os.path.abspath(__file__)))
    inp = os.path.join(tmp, 'input')
    open(inp, 'w').write('Drop diameter : 1.0e-3\nUinf : 50\nGas temperature : 350\nGas pressure : 101325\nReynolds number : 3000\nPrandtl number : 0.71\nDrop temperature : 300\n')
    P = read_input(inp)
    th = 2.5+5.0*np.arange(36); sc = np.radians(th)
    T0 = P['Tinf']+P['U']**2/(2*CP); p0 = P['p']*(T0/P['Tinf'])**(GAMMA/(GAMMA-1))
    ue = 2*P['U']*np.sin(sc)
    PG = p0*(1-ue**2/(2*CP*T0))**(GAMMA/(GAMMA-1))
    Taw = T0-(1-np.sqrt(P['Pr']))*ue**2/(2*CP)
    pot = potential_ref(P['Pr'])
    Nu = np.where(sc <= pot[1], pot[0](np.minimum(sc, pot[1]))*np.sqrt(P['Re']), 1.0)
    TL = np.full(36, 300.0)
    q = Nu*P['kg']*(Taw-TL)/P['D']
    A = np.full(36, P['D']*np.radians(DTH))
    tD = P['D']/P['U']
    fac = {2.9: 1.0, 3.2: 1.2, 3.6: 0.9, 4.0: 0.95}
    os.makedirs(os.path.join(tmp, 'monitor'))
    with open(os.path.join(tmp, 'monitor', 'syn_theta.txt'), 'w') as f:
        f.write('# t k theta A q_act q_pre TL TG PG n\n')
        for t, fc in fac.items():
            for k in range(36):
                f.write('%.15e %d %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e\n' % (t*tD, k+1, th[k], A[k], q[k]*fc, q[k]*fc, TL[k], 350.0, PG[k], 5.0))
    r, _ = run(tmp, inp, 3.0, 4.0, 5e-3, quiet=True)
    m = np.isfinite(r['ratio_pot']) & (sc <= pot[1])
    err = np.max(np.abs(r['ratio_pot'][m]-1))
    ueerr = np.max(np.abs(r['ue']*P['U']-ue)/P['U'])
    rep('SELF', err < 1e-10, f'synthetic Nu_act/Nu_ref(potential): max|r-1|={err:.2e} over {m.sum()} bins (theta<={np.degrees(pot[1]):.1f}); max|Ue-Ue_pot|/U={ueerr:.1e}')
    rm = r['ratio_meas'][m & np.isfinite(r['ratio_meas'])]
    print(f'INFO: ratio vs BL(measured, smoothed Ue): max|r-1|={np.max(np.abs(rm-1)):.2e} over {len(rm)} bins')
    shutil.rmtree(tmp)
    print('ALL PASS' if ok else 'SOME FAIL')
    return ok

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--run-dir'); ap.add_argument('--input')
    ap.add_argument('--t1', type=float, default=3.0); ap.add_argument('--t2', type=float, default=4.0)
    ap.add_argument('--smooth', type=float, default=5e-3, help='rms tolerance of the U_e/U smoothing spline (0 = interpolate)')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest: sys.exit(0 if selftest() else 1)
    if not a.run_dir: ap.error('--run-dir required')
    run(a.run_dir, a.input or os.path.join(a.run_dir, 'input_test'), a.t1, a.t2, a.smooth)
