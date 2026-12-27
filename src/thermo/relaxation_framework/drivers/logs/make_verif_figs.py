"""Figures of verification.tex of ~/Repositories/NGA2/src/thermo/relaxation_framework. Usage: python -I make_verif_figs.py <out_dir>
Drawn at the placed width (5.396 in = \\textwidth), so every size below is a printed size (12 pt body)."""
import sys, os, re, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

LOGS = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]
W = 5.396
TICK, LAB, LEG = 11.0, 12.0, 11.0
plt.rcParams.update({
    'font.family': 'serif', 'mathtext.fontset': 'cm',
    'font.size': TICK, 'axes.labelsize': LAB, 'axes.titlesize': LAB,
    'xtick.labelsize': TICK, 'ytick.labelsize': TICK, 'legend.fontsize': LEG,
    'axes.linewidth': 0.8, 'lines.linewidth': 1.0, 'lines.markersize': 4.5,
    'lines.markeredgewidth': 0.8,
    'xtick.major.width': 0.8, 'ytick.major.width': 0.8, 'xtick.major.size': 3.5, 'ytick.major.size': 3.5,
    'xtick.minor.width': 0.6, 'ytick.minor.width': 0.6, 'xtick.minor.size': 2.0, 'ytick.minor.size': 2.0,
    'legend.frameon': False, 'pdf.fonttype': 42,
})
COL = ['#0072B2', '#009E73', '#E69F00', '#D55E00', '#CC79A7']   # Okabe-Ito
MRK = ['o', 's', '^', 'v', 'D']


def panel_label(ax, s):
    ax.text(0.03, 0.95, s, transform=ax.transAxes, fontsize=LAB, va='top', ha='left')


# ---------------------------------------------------------------- one-step error (V1)
def read_v1(fn):
    rows = []
    for ln in open(fn):
        if ln.startswith('#') or 'failed' in ln or not ln.strip():
            continue
        t = ln.split()
        rows.append(dict(cfg=int(t[4]), s=int(t[2]), ir=int(t[5]), ierr=int(t[6]), ex=float(t[8]), flag=int(t[17])))
    return rows


def fig_onestep():
    rows = read_v1(os.path.join(LOGS, 'verif_v1_cases_r2.txt'))
    for b in (1, 2, 3):
        rows += read_v1(os.path.join(LOGS, 'verif_v1_cases_cfg4_b%d_r2.txt' % b))
    zeta = [1e-3, 1e-2, 1e-1, 0.5, 1.0]
    r = 10.0 ** (np.arange(1, 8) - 4)
    names = {1: 'all finite', 2: r'$\mathcal{I}=\{M\}$', 3: r'$\mathcal{I}=\{M,T\}$', 4: r'separated, $\mathcal{I}=\{M\}$'}
    fig, axs = plt.subplots(2, 2, figsize=(W, 5.0), sharex=True, sharey=True)
    for k, ax in zip((1, 2, 3, 4), axs.ravel()):
        for js, z in enumerate(zeta):
            y = np.full(7, np.nan)
            for ir in range(1, 8):
                v = [d['ex'] for d in rows if d['cfg'] == k and d['s'] == js + 1 and d['ir'] == ir and d['ierr'] == 0 and d['flag'] == 0]
                if v:
                    y[ir - 1] = max(v)
            lab = r'$\zeta=%s$' % ('%g' % z)
            ax.loglog(r, y, color=COL[js], marker=MRK[js], mfc='none', label=lab)
        ax.axhline(1e-3, color='0.5', lw=0.5, ls='--')
        ax.set_title(names[k], fontsize=LAB, pad=4)
        ax.minorticks_off()
    for ax in axs[1]:
        ax.set_xlabel(r'$\Delta t/\tau_k$')
    for ax in axs[:, 0]:
        ax.set_ylabel(r'$\mathrm{err}_{\mathrm{tr}}$')
    axs[0, 0].legend(loc='upper left', fontsize=LEG, handlelength=1.6, labelspacing=0.2, borderaxespad=0.2)
    ax = axs[0, 0]
    ax.set_ylim(1e-8, 1e1)
    ax.set_xticks([1e-3, 1e-1, 1e1, 1e3])
    ax.set_yticks([1e-8, 1e-5, 1e-2, 1e1])
    for ax, s in zip(axs.ravel(), '(a) (b) (c) (d)'.split()):
        ax.text(0.97, 0.06, s, transform=ax.transAxes, fontsize=LAB, va='bottom', ha='right')
    fig.subplots_adjust(left=0.15, right=0.98, bottom=0.10, top=0.94, wspace=0.08, hspace=0.20)
    fig.savefig(os.path.join(OUT, 'fig_onestep.pdf'))
    plt.close(fig)


# ---------------------------------------------------------------- global order (V4)
def read_v4(fn):
    blocks, cur = [], None
    for ln in open(fn):
        m = re.match(r'--- block base (\d) s=\s*(\S+) sg=\s*(\S+) r=\s*(\S+) cfg (\d)', ln)
        if m:
            cur = dict(base=int(m[1]), s=float(m[2]), sg=float(m[3]), r=float(m[4]), cfg=int(m[5]))
            blocks.append(cur)
        elif cur is not None and ln.strip().startswith('err_0(n=1..1024):'):
            cur['e0'] = np.array([float(x) for x in ln.split(':')[1].split()])
    return [b for b in blocks if 'e0' in b]


def fig_order():
    bl = read_v4(os.path.join(LOGS, 'verif_v4_r2.txt'))
    n = 2.0 ** np.arange(11)
    sel = [(0.1, 1.0), (0.1, 10.0), (1.0, 1.0), (1.0, 10.0)]
    names = {1: 'all finite', 2: r'$\mathcal{I}=\{M\}$'}
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.9), sharey=True)
    for k, ax in zip((1, 2), axs):
        for j, (z, r) in enumerate(sel):
            b = [d for d in bl if d['cfg'] == k and d['base'] == 2 and d['sg'] > 0 and d['s'] == z and d['r'] == r]
            if not b:
                continue
            ax.loglog(n, b[0]['e0'], color=COL[j], marker=MRK[j], mfc='none',
                      label=r'$\zeta=%g,\ \Delta t/\tau_k=%g$' % (z, r))
        for p, i0, y0 in ((1, 4, 3e-7), (2, 6, 3e-6)):
            ax.loglog(n[i0:10], y0 * (n[i0:10] / n[i0]) ** (-p), color='0.5', lw=0.5, ls='--')
            ax.text(n[9] * 1.1, y0 * (n[9] / n[i0]) ** (-p), r'$n^{-%d}$' % p, fontsize=TICK, color='0.35', va='center')
        ax.set_title(names[k], fontsize=LAB, pad=4)
        ax.set_xlabel(r'$n$')
        ax.minorticks_off()
        ax.set_ylim(1e-15, 1e-5)
        ax.set_xticks([1, 1e1, 1e2, 1e3])
        ax.set_xlim(0.7, 6e3)
    axs[0].set_ylabel(r'$\mathrm{err}_0$')
    axs[0].legend(loc='lower left', fontsize=9.5, handlelength=1.4, labelspacing=0.2, borderaxespad=0.2)
    for ax, s in zip(axs, '(a) (b)'.split()):
        ax.text(0.97, 0.94, s, transform=ax.transAxes, fontsize=LAB, va='top', ha='right')
    fig.subplots_adjust(left=0.15, right=0.98, bottom=0.17, top=0.90, wspace=0.08)
    fig.savefig(os.path.join(OUT, 'fig_order.pdf'))
    plt.close(fig)


# ---------------------------------------------------------------- Sirianni design (V3)
def fig_sirianni():
    ps = np.loadtxt(os.path.join(LOGS, 'verif_v3_psat.txt'))
    cases = [('A', 'condensation'), ('B', 'evaporation'), ('C', 'mixed')]
    fig, axs = plt.subplots(2, 3, figsize=(W, 4.4))
    for j, (c, nm) in enumerate(cases):
        h = np.loadtxt(os.path.join(LOGS, 'verif_v3_hist_%s.txt' % c))
        t, vf, tl, tg, pl, pg = h[:, 0], h[:, 1], h[:, 3], h[:, 4], h[:, 5], h[:, 6]
        ax = axs[0, j]
        ax.plot(ps[:, 0], ps[:, 1] / 1e6, color='0.5', lw=0.8, label=r'$p_{\mathrm{sat}}$')
        ax.plot(tl, pl / 1e6, color=COL[0], label='liquid')
        ax.plot(tg, pg / 1e6, color=COL[3], ls='--', label='gas')
        ax.plot(tl[0], pl[0] / 1e6, 'o', color=COL[0], mfc='none')
        ax.plot(tg[0], pg[0] / 1e6, 'o', color=COL[3], mfc='none')
        ax.set_title(nm, fontsize=LAB, pad=4)
        ax.set_xlabel(r'$T$ [K]')
        if j == 0:
            ax.set_ylabel(r'$p$ [MPa]')
        panel_label(ax, '(%s)' % 'abc'[j])
        ax = axs[1, j]
        ax.semilogx(t[1:], (vf[1:] - vf[0]) * 1e3, color=COL[0])
        ax.set_xlabel(r'$t$ [s]')
        if j == 0:
            ax.set_ylabel(r'$(\alpha-\alpha_0)\times10^{3}$')
        ax.set_xticks([1e-7, 1e-5])
        ax.xaxis.set_tick_params(labelsize=TICK)
        ax.text(0.97 if j else 0.97, 0.06 if j == 0 else 0.94, '(%s)' % 'def'[j], transform=ax.transAxes, fontsize=LAB, va='bottom' if j == 0 else 'top', ha='right')
        ax.minorticks_off()
    axs[0, 0].legend(loc='lower right', fontsize=9.5, handlelength=1.4, labelspacing=0.2, borderaxespad=0.2)
    fig.subplots_adjust(left=0.16, right=0.98, bottom=0.10, top=0.95, wspace=0.50, hspace=0.50)
    fig.savefig(os.path.join(OUT, 'fig_sirianni_hist.pdf'))
    plt.close(fig)


def read_v3_err():
    out, cur = {}, None
    for ln in open(os.path.join(LOGS, 'verif_v3.txt')):
        m = re.match(r'--- V3 case (\w):', ln)
        if m:
            cur = m[1]
            out[cur] = []
            continue
        t = ln.split()
        if cur and len(t) >= 8 and re.fullmatch(r'\d+', t[0]) and int(t[0]) <= 256 and re.fullmatch(r'\d+', t[1]):
            out[cur].append([float(x) for x in t[:8]])
    return {k: np.array(v) for k, v in out.items()}


def fig_sirianni_err():
    e = read_v3_err()
    cases = [('A', 'condensation'), ('B', 'evaporation'), ('C', 'mixed')]
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.7), sharey=True)
    q = [(2, r'$\alpha$'), (3, r'$p_l$'), (4, r'$T_l$'), (5, r'$T_g$')]
    for j, (c, nm) in enumerate(cases):
        a = e[c]
        for i, (col, lab) in enumerate(q):
            y = np.maximum(a[:, col], 1e-16)
            axs[j].loglog(a[:, 0], y, color=COL[i], marker=MRK[i], mfc='none', label=lab)
        axs[j].set_title(nm, fontsize=LAB, pad=4)
        axs[j].set_xlabel(r'$N_{\mathrm{sub}}$')
        axs[j].set_xticks([1, 1e1, 1e2])
        axs[j].minorticks_off()
        axs[j].set_ylim(1e-16, 1e0)
        axs[j].text(0.97, 0.94, '(%s)' % 'abc'[j], transform=axs[j].transAxes, fontsize=LAB, va='top', ha='right')
    axs[0].set_ylabel('relative error')
    axs[0].legend(loc='lower left', fontsize=9.5, ncol=1, handlelength=1.4, labelspacing=0.2, borderaxespad=0.2)
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.22, top=0.90, wspace=0.08)
    fig.savefig(os.path.join(OUT, 'fig_sirianni_err.pdf'))
    plt.close(fig)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    fig_onestep()
    fig_order()
    fig_sirianni()
    fig_sirianni_err()
