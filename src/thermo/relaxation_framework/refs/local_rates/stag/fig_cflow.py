"""Figures and run table for the counterflow_stag runs (reads the example's profiles, similarity table, logs)."""
import glob, re, json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
EX = os.path.expanduser('~/Repositories/NGA2/examples/counterflow_stag')
OUT = os.path.expanduser('~/Downloads/local_rates')
ag = 1000.0; rhog, rhol, mug, mul = 1.16, 997.0, 1.85e-5, 8.5e-4
tab = np.loadtxt(f'{EX}/similarity.dat', skiprows=1); r = float(open(f'{EX}/similarity.dat').readline().split()[0])
al = ag/r; as_ = ag*tab[0, 1]; phi = as_/al
dg = np.sqrt(mug/rhog/ag); dl = np.sqrt(mul/rhol/al)
eta = np.linspace(0, 14, tab.shape[0])
Cg, Cl, Cg_ex, Cl_ex = 0.57*0.71**-0.1, np.sqrt(2/np.pi), 0.6044, 0.7599


def last_block(f):
    b = open(f).read().split('# t=')[1:]
    first = np.array([[float(x) for x in l.split()] for l in b[0].splitlines()[2:] if l.strip()])
    last = np.array([[float(x) for x in l.split()] for l in b[-1].splitlines()[2:] if l.strip()])
    return float(b[-1].split()[0]), first, last


runs = []
for f in glob.glob(f'{EX}/profile_cflow_*_W*.txt'):
    m = re.search(r'nx(\d+)_vf([\d.]+)_W(\d+)\.txt', f)
    nx, vf, W = int(m.group(1)), float(m.group(2)), float(m.group(3))
    t, a0, a = last_block(f)
    ny = a.shape[0]; jI = ny//2; dy = a[1, 0]-a[0, 0]; ylo = a[0, 0]-0.5*dy
    yI0 = ylo+np.sum(a0[:, 1])*dy; yI = ylo+np.sum(a[:, 1])*dy
    S = a[:, 2]
    log = f'{EX}/run_W{int(W)}_nx{nx}' + ('' if vf == 0.5 else f'_vf{vf}') + '.log'
    nsteps = None
    if os.path.exists(log):
        ts = [l for l in open(log) if 'Timetracker' in l]
        nsteps = int(ts[-1].split('n=')[1].split()[0]) if ts else None
    runs.append(dict(nx=nx, ny=ny, vf=vf, W=W, dx=W/nx, t=t, y=a[:, 0], S=S, yI0=yI0, drift=(yI-yI0)/dy, nsteps=nsteps,
                     hg1=Cg*np.sqrt(max(S[jI+1]/ag, 0))/Cg_ex, hg2=Cg*np.sqrt(max(S[jI+2]/ag, 0))/Cg_ex,
                     hlI=Cl*np.sqrt(max(S[jI]/as_, 0))/Cl_ex, hl2=Cl*np.sqrt(max(S[jI-2]/al, 0))/Cl_ex))
runs.sort(key=lambda d: (d['vf'], d['dx'], d['W']))

# Figure 1: steady strain profiles, interface-cell VF 0.5, against the exact solution
yy = np.linspace(-12*dg, 12*dg, 2000)
Sex = np.where(yy >= 0, ag*np.interp(yy/dg, eta, tab[:, 1]), al*np.interp(-yy/dl, eta, tab[:, 3]))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for k, axk in enumerate(ax):
    axk.semilogy(yy/dg, Sex/ag, 'k-', lw=1.5, label='exact')
    for d, mk in zip([d for d in runs if d['vf'] == (0.5 if k == 0 else 0.25)], 'osD^v<>'):
        axk.semilogy((d['y']-d['yI0'])/dg, np.maximum(d['S'], 1e-3)/ag, mk, ms=5, mfc='none',
                     label=f"$\\Delta x/\\delta_g$={d['dx']:g}, W={d['W']:.0f}")
    axk.axhline(as_/ag, color='gray', ls=':', lw=1); axk.text(-11.5, as_/ag*1.15, '$a_s$', color='gray')
    axk.axhline(al/ag, color='gray', ls=':', lw=1); axk.text(-11.5, al/ag*0.75, '$a_l$', color='gray')
    axk.set_xlim(-12, 12); axk.set_ylim(0.02, 2); axk.set_xlabel('$(y-y_{I,0})/\\delta_g$'); axk.set_ylabel('$\\partial u/\\partial x\\,/\\,a_g$')
    axk.set_title(f"initial interface-cell VF = {0.5 if k == 0 else 0.25}", fontsize=10); axk.legend(fontsize=7, loc='lower right')
fig.tight_layout(); fig.savefig(f'{OUT}/figCF1.pdf')

# Figure 2: closure ratio vs resolution
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
for vf, mk in zip([0.25, 0.5, 0.75], 'os^'):
    sel = [d for d in runs if d['vf'] == vf]
    dx = [d['dx'] for d in sel]
    ax[0].plot(dx, [d['hg2'] for d in sel], mk+'-', label=f'2nd gas row, VF$_0$={vf}')
    ax[0].plot(dx, [d['hg1'] for d in sel], mk+'--', mfc='none', label=f'1st gas row, VF$_0$={vf}')
    ax[1].plot(dx, [d['hl2'] for d in sel], mk+'-', label=f'$\\varphi(K)\\times$2nd liquid row, VF$_0$={vf}')
    ax[1].plot(dx, [d['hlI'] for d in sel], mk+'--', mfc='none', label=f'interface row, VF$_0$={vf}')
for a_, t_ in zip(ax, ['gas: $h_g/h_g^{exact}$', 'liquid: $h_l/h_l^{exact}$']):
    a_.axhspan(0.9, 1.1, color='0.9'); a_.axhline(1, color='k', lw=0.8); a_.set_xscale('log', base=2)
    a_.set_xlabel('$\\Delta x/\\delta_g$'); a_.set_title(t_, fontsize=10); a_.legend(fontsize=6.5)
ax[1].set_yscale('log')
fig.tight_layout(); fig.savefig(f'{OUT}/figCF2.pdf')

# Run table (LaTeX rows)
with open(f'{OUT}/cflow_runs.tex', 'w') as f:
    for d in runs:
        f.write(f"{d['dx']:g} & {d['W']:.0f} & {d['nx']}$\\times${d['ny']} & {d['vf']:g} & {d['nsteps'] or '--'} & {d['drift']:+.2f} & "
                f"{d['hg1']:.2f} & {d['hg2']:.2f} & {d['hlI']:.2f} & {d['hl2']:.2f}\\\\\n")
print(f"a_l={al:.3f} a_s={as_:.3f} phi={phi:.4f} delta_g={dg:.4e} delta_l={dl:.4e}")
