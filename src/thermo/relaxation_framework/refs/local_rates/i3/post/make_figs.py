"""I3 verification figures: single-step film-rate check (fig_I3_singlestep) and developed hybrid CPD 64 run (fig_I3_dev_cpd64)."""
import os, glob, re
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, cumulative_trapezoid

H = os.path.expanduser('~/Desktop/local_rates/i3')
F = os.path.join(H, 'figs'); DAT = os.path.join(F, 'data')
C = ['#257de0', '#f47230', '#00b894', '#f2a600']          # fixed categorical order (validated)
MK = ['o', 's', '^', 'D']
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6, 'lines.linewidth': 1.5,
                     'legend.frameon': False, 'savefig.bbox': 'tight'})
CPD = [64, 128, 256]
D = 1e-3; R = D/2; xc = 8*D; U = 50.0; Re = 3000.; Pr = 0.71
rho_inf = 101325/(287.2*350.0); mu_g = rho_inf*U*D/Re; k_g = 1005.2*mu_g/Pr

def save(fig, name):
    for ext in ('pdf', 'png'):
        fig.savefig(os.path.join(F, name+'.'+ext), dpi=160)
    plt.close(fig)

# ---------------- Figure 1: single-step check at t=0 ----------------
def singlestep():
    var = {'impl': 'discrete G, PLIC normal (spec recipe)', 'gonly': 'discrete G, exact normal',
           'nonly': 'exact G, PLIC normal', 'exact': 'exact G, exact normal'}
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.6))
    # (a) implementation check per cell
    for i, c in enumerate(CPD):
        d = pd.read_csv(os.path.join(DAT, f'cpd{c}_impl.csv')); d = d[d.R_T_off > 0]
        r = np.maximum(np.abs(d.R_T_solver/d.R_T_off-1), 1e-17)
        ax[0].semilogy(d.theta, r, MK[i], ms=4, mfc='none', color=C[i], label=f'CPD {c}')
    ax[0].axhline(8.7e-6, color='#888888', lw=0.8, ls='--')
    ax[0].text(2, 1.6e-5, 'C(0) table rounding 0.49587 vs 0.495866', fontsize=7.5, color='#555555')
    ax[0].set(xlabel=r'$\theta$ [deg] (0 = front stagnation)', ylabel=r'$|R_T^{solver}/R_T^{offline}-1|$',
              title='(a) film_coeffs vs tex spec, same discrete input', xlim=(0, 180), ylim=(1e-17, 1e-3))
    ax[0].text(90, 3e-17, 'values $<10^{-16}$ plotted at $10^{-17}$', ha='center', fontsize=7, color='#555555')
    ax[0].legend(loc='center right')
    # (b) strain-active cells: median error per variant vs CPD
    for i, (v, lab) in enumerate(var.items()):
        med = []; n = []
        for c in CPD:
            d = pd.read_csv(os.path.join(DAT, f'cpd{c}_{v}.csv'))
            s = d[(d.h_str > d.h_Fg*d.aI_solver/d.aI_exact) & (d.R_T_off > 0)]
            med.append(np.median(np.abs(s.R_T_solver/s.R_T_off-1))); n.append(len(s))
        ax[1].loglog(CPD, med, '-'+MK[i], color=C[i], ms=6, label=lab)
    for c, nn in zip(CPD, n):
        ax[1].text(c, 2.2e-6, f'N={nn}', ha='center', fontsize=7.5, color='#555555')
    ax[1].set(xlabel='CPD', ylabel=r'median $|r-1|$, strain-active cells', xticks=CPD, ylim=(1.5e-6, 2),
              title='(b) strain film in liquid-corner cells')
    ax[1].set_xticklabels([str(c) for c in CPD]); ax[1].minorticks_off()
    ax[1].legend(fontsize=7.5, loc='center right', bbox_to_anchor=(1.0, 0.42))
    # (c) PLIC interface area vs exact arc
    for i, c in enumerate(CPD):
        d = pd.read_csv(os.path.join(DAT, f'cpd{c}_impl.csv'))
        ax[2].plot(d.theta, d.aI_solver/d.aI_exact, MK[i], ms=4, mfc='none', color=C[i],
                   label=f'CPD {c}: $\\Sigma SD\\,\\Delta^2/\\pi D$={np.sum(d.aI_solver*d.dx**2)/(np.pi*D):.4f}')
    ax[2].set(xlabel=r'$\theta$ [deg]', ylabel=r'$SD/a_I^{exact}$ per cut cell', xlim=(0, 180), ylim=(0, 2),
              title='(c) PLIC interface density vs exact circle')
    ax[2].legend(fontsize=7.5, loc='upper center')
    fig.suptitle('I3 single-step check (hybrid, imposed potential flow with erf layer $\\lambda$=12 µm, t=0): '
                 'solver R$_T$ vs offline formulas of rate_closure.tex', fontsize=9.5, y=1.03)
    save(fig, 'fig_I3_singlestep')

# ---------------- Figure 2: developed hybrid CPD 64 ----------------
def hiemenz_theta(eta_max=6.0, f2=1.2325877):
    s = solve_ivp(lambda e, y: [y[1], y[2], -y[0]*y[2]-1+y[1]**2], (0, eta_max), [0, 0, f2],
                  dense_output=True, rtol=1e-11, atol=1e-12)
    e = np.linspace(0, eta_max, 3001); f = s.sol(e)[0]
    g = np.exp(-Pr*cumulative_trapezoid(f, e, initial=0)); th = cumulative_trapezoid(g, e, initial=0)
    return e, th/th[-1]

def developed():
    import yt
    yt.set_log_level(50)
    run = os.path.join(H, 'runs', 'dev_hybrid_cpd64')
    plts = sorted(glob.glob(os.path.join(run, 'amrviz', '*', 'plt.nga2.cell.*')))
    dx = D/64; fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.6))
    # (a) stagnation-line gas temperature vs Hiemenz
    ds = yt.load(plts[-1]); ds.force_periodicity()
    r = ds.ray([xc-0.7*D, dx/2, 0.0], [xc-0.38*D, dx/2, 0.0])
    x = np.array(r[('index', 'x')]); o = np.argsort(x); x = x[o]
    VF = np.array(r[('boxlib', 'VF')])[o]; TG = np.array(r[('boxlib', 'TG')])[o]; TL = np.array(r[('boxlib', 'TL')])[o]
    ic = np.where((VF > 0) & (VF < 1))[0][0]; xI = x[ic]+dx/2-VF[ic]*dx
    gas = x < xI; y = (xI-x[gas])/dx; Ts = TL[ic]; T0 = 351.24
    nu = mu_g/rho_inf; sc = np.sqrt(4*U/D/nu)*dx
    e, th = hiemenz_theta(); yy = e/sc
    ax[0].plot(yy, Ts+(T0-Ts)*th, '-', color=C[0], label='Hiemenz, $a=4U/D$ (exact BL)')
    ax[0].plot(y, TG[gas], 'o', color=C[1], ms=6, label='solver $T_g$ (cell centres)')
    ax[0].plot([(xI-x[ic])/dx], [TG[ic]], 's', color=C[2], ms=7, label=f'cut-cell gas (VF$_l$={VF[ic]:.2f})')
    ax[0].axhline(Ts, color='#888888', lw=0.8, ls=':'); ax[0].text(0.3, Ts-3.5, '$T_l$ (cut cell)', fontsize=8, color='#555555')
    ax[0].set(xlabel=r'distance from interface $y/\Delta$', ylabel='T [K]', xlim=(-0.6, 5), ylim=(295, 356),
              title='(a) stagnation line, t = 4 D/U')
    ax[0].legend(fontsize=7.5, loc='lower right')
    # (b) local Nu: relaxation-only, total liquid uptake, BL reference
    tf = glob.glob(os.path.join(run, 'monitor', '*_theta.txt'))[0]
    a = np.loadtxt(tf, skiprows=1); a = a[(a[:, 0] >= 6e-5-1e-12)]
    k = a[:, 1].astype(int); th5 = []; nu5 = []
    for kk in range(1, 19):
        s = a[k == kk]; A = s[:, 3]; q = (s[:, 4]*A).sum()/A.sum(); tl = (s[:, 6]*A).sum()/A.sum()
        th5.append(2.5+5*(kk-1)); nu5.append(q*D/(k_g*(T0-tl)))
    nb = 12; w = 180/nb
    def ebins(f):
        ds = yt.load(f); ad = ds.all_data(); g = lambda n: np.array(ad[('boxlib', n)])
        xx = np.array(ad[('index', 'x')]); yv = np.array(ad[('index', 'y')])
        dA = np.array(ad[('index', 'dx')])*np.array(ad[('index', 'dy')])
        vf, rl, tl, pl = g('VF'), g('RHOL'), g('TL'), g('PL')
        rr = np.hypot(xx-xc, yv); tt = np.degrees(np.arctan2(np.abs(yv), -(xx-xc)))
        m = (vf > 0) & (rr > R-8*dx) & (rr < R+2*dx)
        en = vf*rl*(1.1*3700*(tl-300.0)-(pl-101325.0)/np.where(rl > 0, rl, 1))*dA
        return float(ds.current_time), np.bincount(np.minimum((tt/w).astype(int), nb-1)[m], weights=en[m], minlength=nb)
    t1, E1 = ebins(plts[-2]); t2, E2 = ebins(plts[-1])
    qt = (E2-E1)/(t2-t1)/(R*np.radians(w)*2); nut = qt*D/(k_g*(T0-300.0))
    ref = []
    for line in open(os.path.join(DAT, 'post64.log')):
        p = line.split()
        if len(p) == 12 and re.match(r'^\d+\.\d$', p[0]): ref.append((float(p[0]), float(p[9])))
    ref = np.array(ref)
    ax[1].plot(ref[:, 0], ref[:, 1], '-', color=C[0], label='BL march, potential $U_e$ (separates 104°)')
    ax[1].plot(0, 0.4959*(Pr/0.7)**0.4*2*np.sqrt(Re), '*', color=C[0], ms=10, label='Hiemenz, $a=4U/D$')
    ax[1].plot(np.array(th5), nu5, '-o', color=C[1], ms=4, label='relaxation path only (theta diagnostic, 5°)')
    ax[1].step(np.r_[np.arange(nb)*w, 180], np.r_[nut, nut[-1]], where='post', color=C[2],
               label='total liquid heat uptake (enthalpy budget, 15°)')
    ax[1].set(xlabel=r'$\theta$ [deg]', ylabel=r'Nu$_D(\theta)=qD/(k_g\,\Delta T)$', xlim=(0, 180), ylim=(0, 115),
              title='(b) local Nu, t = 3–4 D/U (hybrid + conduct_dist)')
    ax[1].legend(fontsize=7.2, loc='upper center', bbox_to_anchor=(0.5, 1.0))
    # (c) drop translation and deformation
    rows = []
    for f in plts:
        ds = yt.load(f); ds.force_periodicity(); ad = ds.all_data()
        xx = np.array(ad[('index', 'x')]); dA = np.array(ad[('index', 'dx')])*np.array(ad[('index', 'dy')])
        vf = np.array(ad[('boxlib', 'VF')]); xm = (vf*dA*xx).sum()/(vf*dA).sum()
        def ext(p0, p1, i):
            rr = ds.ray(p0, p1); cc = np.array(rr[('index', 'xyz'[i])]); v = np.array(rr[('boxlib', 'VF')])
            h = np.array(rr[('index', 'd'+'xyz'[i])]); o = np.argsort(cc); cc, v, h = cc[o], v[o], h[o]
            i0 = np.argmax(v > 0); j0 = len(v)-1-np.argmax(v[::-1] > 0)
            return cc[i0]+h[i0]/2-v[i0]*h[i0], cc[j0]-h[j0]/2+v[j0]*h[j0]
        fr, re_ = ext([xc-0.8*D, dx/2, 0], [xc+0.8*D, dx/2, 0], 0)
        _, top = ext([xc-dx/2, -0.8*D, 0], [xc-dx/2, 0.8*D, 0], 1)
        rows.append((float(ds.current_time)*U/D, (xm-xc)/D, (fr-(xc-R))/D, (top-R)/D))
    rows = np.array(rows)
    for i, lab in enumerate(['centroid shift', 'front shift', 'half-height change']):
        ax[2].plot(rows[:, 0], rows[:, i+1]*100, '-'+MK[i], color=C[i], ms=5, label=lab)
    ax[2].set(xlabel='t U/D', ylabel='displacement [% of D]', title=r'(c) drop motion and shape ($\sigma$=1 N/m)')
    ax[2].legend(fontsize=7.5)
    fig.suptitle('I3 developed run: hybrid + conduct_mixed + conduct_dist, CPD 64, Re$_D$=3000, $\\Delta/\\delta_{99}$=0.72',
                 fontsize=9.5, y=1.03)
    save(fig, 'fig_I3_dev_cpd64')

if __name__ == '__main__':
    singlestep(); developed()
    print('written', sorted(glob.glob(os.path.join(F, 'fig_I3_*'))))
