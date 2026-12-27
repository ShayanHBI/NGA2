"""Figures of verification.tex of ~/Repositories/NGA2/src/thermo/relaxation_framework. Usage: python -I make_verif_figs.py <out_dir>
Style nga2paper, 6.5 in wide, placed at \\textwidth. Logs of the repository class in logs/."""
import sys, os, re, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

LOGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'logs')
OUT = sys.argv[1]
W = 6.5
plt.style.use(os.path.expanduser('~/.matplotlib/stylelib/nga2paper.mplstyle'))
CM = plt.get_cmap('plasma')
def cols(n): return [CM(0.88*k/(n-1)) for k in range(n)]
MRK = ['o', 's', '^', 'v', 'D']
MK = dict(mfc='none', mew=0.9, ms=4.5, lw=0.8)


def panel_label(ax, s, x=0.03, y=0.95):
    ax.text(x, y, '$(%s)$' % s, transform=ax.transAxes, fontsize=11, va='top', ha='left')


def top_legend(fig, ax, ncol, y=0.995):
    h, l = ax.get_legend_handles_labels()
    n = len(h); rows = -(-n // ncol)
    idx = [r*ncol + c for c in range(ncol) for r in range(rows) if r*ncol + c < n]
    fig.legend([h[k] for k in idx], [l[k] for k in idx], loc='upper center', ncol=ncol, bbox_to_anchor=(0.5, y),
               handlelength=1.8, columnspacing=1.4, labelspacing=0.3, borderaxespad=0.0)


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
    rows = read_v1(os.path.join(LOGS, 'v1_cases.txt'))
    for b in (1, 2, 3):
        rows += read_v1(os.path.join(LOGS, 'v1_cases_cfg4_b%d.txt' % b))
    zeta = [1e-3, 1e-2, 1e-1, 0.5, 1.0]
    zn = ['10^{-3}', '10^{-2}', '10^{-1}', '0.5', '1']
    C = cols(5)
    r = 10.0 ** (np.arange(1, 8) - 4)
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.9), sharex=True, sharey=True)
    for k, ax in zip((1, 2, 3, 4), axs.ravel()):
        for js in range(5):
            y = np.full(7, np.nan)
            for ir in range(1, 8):
                v = [d['ex'] for d in rows if d['cfg'] == k and d['s'] == js + 1 and d['ir'] == ir and d['ierr'] == 0 and d['flag'] == 0]
                if v:
                    y[ir - 1] = max(v)
            ax.loglog(r, y, color=C[js], marker=MRK[js], label=r'$\zeta=%s$' % zn[js], **MK)
        ax.axhline(1e-3, color='0.55', lw=0.8, ls='--')
        ax.minorticks_off()
        panel_label(ax, 'abcd'[k - 1])
    axs[1, 0].set_xlabel(r'$\Delta t/\tau_k$')
    axs[1, 1].set_xlabel(r'$\Delta t/\tau_C$')
    for ax in axs[:, 0]:
        ax.set_ylabel(r'$\mathrm{err}_{\mathrm{tr}}$')
    axs[0, 0].set_ylim(1e-9, 1e1)
    axs[0, 0].set_xticks([1e-3, 1e-1, 1e1, 1e3])
    axs[0, 0].set_yticks([1e-8, 1e-6, 1e-4, 1e-2, 1e0])
    top_legend(fig, axs[0, 0], 5)
    fig.subplots_adjust(left=0.11, right=0.985, bottom=0.095, top=0.94, wspace=0.06, hspace=0.08)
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
    bl = read_v4(os.path.join(LOGS, 'v4.log'))
    n = 2.0 ** np.arange(11)
    sel = [(0.1, 1.0, '10^{-1}'), (0.1, 10.0, '10^{-1}'), (1.0, 1.0, '1'), (1.0, 10.0, '1')]
    C = cols(4)
    fig, axs = plt.subplots(1, 2, figsize=(W, 3.2), sharey=True)
    for k, ax in zip((1, 2), axs):
        for j, (z, r, zs) in enumerate(sel):
            b = [d for d in bl if d['cfg'] == k and d['base'] == 2 and d['sg'] > 0 and d['s'] == z and d['r'] == r]
            ax.loglog(n, b[0]['e0'], color=C[j], marker=MRK[j], label=r'$\zeta=%s,\ \Delta t/\tau_k=%g$' % (zs, r), **MK)
        for p, i0, y0 in ((1, 5, 3e-6), (2, 0, 3e-3)):
            m = n[i0:10] if p == 1 else n[i0:6]
            ax.loglog(m, y0 * (m / m[0]) ** (-p), color='0.55', lw=0.8, ls='--')
            ax.text(m[-1] * 1.25, y0 * (m[-1] / m[0]) ** (-p), r'$n^{-%d}$' % p, color='0.35', va='center')
        ax.set_xlabel(r'$n$')
        ax.minorticks_off()
        ax.set_ylim(1e-13, 1e-1)
        ax.set_yticks([1e-12, 1e-9, 1e-6, 1e-3])
        ax.set_xticks([1, 1e1, 1e2, 1e3])
        ax.set_xlim(0.7, 3e3)
        panel_label(ax, 'ab'[k - 1])
    axs[0].set_ylabel(r'$\mathrm{err}_0$')
    top_legend(fig, axs[0], 2)
    fig.subplots_adjust(left=0.11, right=0.985, bottom=0.15, top=0.83, wspace=0.06)
    fig.savefig(os.path.join(OUT, 'fig_order.pdf'))
    plt.close(fig)


# ---------------------------------------------------------------- Sirianni design (V3)
def fig_sirianni():
    ps = np.loadtxt(os.path.join(LOGS, 'verif_v3_psat.txt'))
    fig, axs = plt.subplots(2, 3, figsize=(W, 4.2))
    LQ, GS = '#2a78d6', '#333333'
    for j, c in enumerate('ABC'):
        h = np.loadtxt(os.path.join(LOGS, 'verif_v3_hist_%s.txt' % c))
        t, vf, tl, tg, pl, pg = h[:, 0], h[:, 1], h[:, 3], h[:, 4], h[:, 5], h[:, 6]
        ax = axs[0, j]
        ax.plot(ps[:, 0], ps[:, 1] / 1e6, color='0.65', lw=1.0, label=r'$p_{\mathrm{sat}}$')
        ax.plot(tl, pl / 1e6, color=LQ, lw=1.0, label='liquid')
        ax.plot(tg, pg / 1e6, color=GS, lw=1.0, ls='--', label='gas')
        ax.plot(tl[0], pl[0] / 1e6, 'o', color=LQ, mfc='none', mew=0.9, ms=4.5)
        ax.plot(tg[0], pg[0] / 1e6, 'o', color=GS, mfc='none', mew=0.9, ms=4.5)
        ax.set_xlabel(r'$T$ [K]')
        panel_label(ax, 'abc'[j])
        ax = axs[1, j]
        y = (vf[1:] - vf[0]) * 1e3
        ax.semilogx(t[1:], y, color='#333333', lw=1.0)
        lo, hi = min(y.min(), 0.0), max(y.max(), 0.0)
        ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.25 * (hi - lo))
        ax.set_xlabel(r'$t$ [s]')
        ax.set_xticks([1e-7, 1e-6, 1e-5, 1e-4])
        ax.minorticks_off()
        panel_label(ax, 'def'[j])
    axs[0, 0].set_ylabel(r'$p$ [MPa]')
    axs[1, 0].set_ylabel(r'$(\alpha-\alpha_0)\times10^{3}$')
    top_legend(fig, axs[0, 0], 3)
    fig.subplots_adjust(left=0.09, right=0.985, bottom=0.11, top=0.93, wspace=0.27, hspace=0.33)
    fig.savefig(os.path.join(OUT, 'fig_sirianni_hist.pdf'))
    plt.close(fig)


def read_v3_err():
    out, cur = {}, None
    for ln in open(os.path.join(LOGS, 'v3.log')):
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
    q = [(2, r'$\alpha$'), (3, r'$p_l$'), (4, r'$T_l$'), (5, r'$T_g$')]
    C = cols(4)
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.7), sharey=True)
    for j, c in enumerate('ABC'):
        a = e[c]
        for i, (col, lab) in enumerate(q):
            axs[j].loglog(a[:, 0], np.maximum(a[:, col], 1e-16), color=C[i], marker=MRK[i], label=lab, **MK)
        axs[j].set_xlabel(r'$N_{\mathrm{sub}}$')
        axs[j].set_xticks([1, 1e1, 1e2])
        axs[j].minorticks_off()
        axs[j].set_ylim(3e-17, 1e2)
        axs[j].set_yticks([1e-16, 1e-12, 1e-8, 1e-4, 1e0])
        panel_label(axs[j], 'abc'[j])
    axs[0].set_ylabel('relative error')
    top_legend(fig, axs[0], 4)
    fig.subplots_adjust(left=0.11, right=0.985, bottom=0.175, top=0.89, wspace=0.07)
    fig.savefig(os.path.join(OUT, 'fig_sirianni_err.pdf'))
    plt.close(fig)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    fig_onestep()
    fig_order()
    fig_sirianni()
    fig_sirianni_err()
