"""Metrics and figures for the ST tests."""
import sys, pickle, json
sys.path.insert(0, '.')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

res = pickle.load(open('st_results.pkl', 'rb'))
plt.rcParams.update({'font.size': 9, 'axes.grid': True, 'grid.alpha': 0.3, 'lines.linewidth': 1.4})
COL = {'ref': '#222222', 'TC': '#1f77b4', 'pT': '#d62728', 'lin': '#ff7f0e', 'st': '#2ca02c', 'cls': '#9467bd'}
M = {}
CLS_MEQ = 2.524194e-02


def tcross(t, P, lev):
    i = np.argmax(P >= lev)
    return np.interp(lev, P[i-1:i+1], t[i-1:i+1]) if i > 0 else np.nan


# ---------------- Test A: thermal
e = res['A']; ref = e['refs']['fine'][0]; refc = e['refs']['coarse'][0]
dT0 = e['case']['Tl0']-e['case']['Tg0']
t = ref[:, 0]; Pr = (ref[:, 1]-ref[:, 2])/dT0
Pm = np.exp(-e['theta']*e['KT']*t)
Pc = np.interp(t, refc[:, 0], (refc[:, 1]-refc[:, 2])/dT0)
late = (Pr > 1e-4) & (Pr < 1e-2)
rate_ref = -np.polyfit(t[late], np.log(Pr[late]), 1)[0]
M['A'] = dict(tauT=e['tauT'], theta=e['theta'], KT=e['KT'], max_dP=float(np.max(np.abs(Pm-Pr))),
              rate_ratio=float(e['theta']*e['KT']/rate_ref), ref_conv=float(np.max(np.abs(Pc-Pr))),
              t50_ratio=float(tcross(t, 1-Pm, 0.5)/tcross(t, 1-Pr, 0.5)), t90_ratio=float(tcross(t, 1-Pm, 0.9)/tcross(t, 1-Pr, 0.9)))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax[0].plot(t*1e6, Pr, color=COL['ref'], label='resolved reference')
ax[0].plot(t*1e6, Pm, '--', color=COL['TC'], label=r'model: $e^{-\vartheta K^T t}$')
ax[0].set_xlabel(r'$t$ [$\mu$s]'); ax[0].set_ylabel(r'$(T_l-T_g)/(T_l-T_g)_0$'); ax[0].legend()
ax[1].semilogy(t*1e6, Pr, color=COL['ref']); ax[1].semilogy(t*1e6, Pm, '--', color=COL['TC'])
ax[1].set_xlabel(r'$t$ [$\mu$s]'); ax[1].set_ylim(1e-5, 1.2)
fig.tight_layout(); fig.savefig('figA.pdf')

# ---------------- Tests B, C
for name in ('B', 'C1', 'C2'):
    e = res[name]; ref = e['refs']['fine'][0]; refc = e['refs']['coarse'][0]
    M0 = e['refs']['fine'][0][0, 3]; Meq = e['Meq']; dM = Meq-M0
    t = ref[:, 0]; Pr = (ref[:, 3]-M0)/dM
    tc = e['tc']
    def P(y): return np.interp(t, tc, (y[2]-M0)/dM)
    PTC, PpT, Plin = P(e['TC']), P(e['pT']), P(e['pT_lin'])
    Pc = np.interp(t, refc[:, 0], (refc[:, 3]-M0)/dM)
    m = dict(tauT=e['tauT'], tauC=e['tauC'], Teq=e['Teq'], Meq=Meq, ref_conv=float(np.max(np.abs(Pc-Pr))),
             ref_end=float(Pr[-1]), Tl_end=float(ref[-1, 1]), Tg_end=float(ref[-1, 2]))
    for lbl, Pm in (('TC', PTC), ('pT', PpT), ('lin', Plin)):
        m[lbl] = dict(max_dP=float(np.max(np.abs(Pm-Pr))), t50=float(tcross(t, Pm, 0.5)/tcross(t, Pr, 0.5)),
                      t90=float(tcross(t, Pm, 0.9)/tcross(t, Pr, 0.9)))
    m['steps'] = {}
    for f, s in e['steps'].items():
        Ps = (s[:, 2]-M0)/dM
        Pri = np.interp(s[:, 0], t, Pr); Ppi = np.interp(s[:, 0], tc, (e['pT'][2]-M0)/dM)
        m['steps'][str(f)] = dict(n=len(s)-1, max_dP_ref=float(np.max(np.abs(Ps-Pri))), max_dP_pT=float(np.max(np.abs(Ps-Ppi))),
                                  overshoot=float(max(0.0, Ps.max()-1.0)))
    M[name] = m
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax[0].plot(t*1e6, Pr, color=COL['ref'], label='resolved reference')
    ax[0].plot(t*1e6, PTC, '--', color=COL['TC'], label=r'0D, $\vartheta,\nu$ simultaneous')
    ax[0].plot(t*1e6, PpT, '-.', color=COL['pT'], label=r'0D, pT inst. + finite $\nu$')
    if name == 'B':
        d = np.genfromtxt('class_dt1.00E+00.csv', delimiter=',', names=True)
        ax[0].plot(d['t']*1e6, (d['M']-d['M'][0])/(CLS_MEQ-d['M'][0]), 'o', ms=3, color=COL['cls'], label=r'NGA2 class, $\Delta t=\tau_C$')
    ax[0].set_xlabel(r'$t$ [$\mu$s]'); ax[0].set_ylabel('evaporation progress $P$'); ax[0].legend(fontsize=7)
    ax[0].set_xlim(0, min(t[-1], 6*e['tauC'])*1e6)
    ax[1].plot(t*1e6, ref[:, 1], color=COL['ref'], label=r'ref $\bar T_l$')
    ax[1].plot(t*1e6, ref[:, 2], color=COL['ref'], ls=':', label=r'ref $\bar T_g$')
    ax[1].plot(tc*1e6, e['TC'][0], '--', color=COL['TC'], label=r'0D $T_l$')
    ax[1].plot(tc*1e6, e['TC'][1], ':', color=COL['TC'], label=r'0D $T_g$')
    ax[1].plot(tc*1e6, e['pT'][0], '-.', color=COL['pT'], label=r'pT inst. $T$')
    ax[1].set_xlabel(r'$t$ [$\mu$s]'); ax[1].set_ylabel('$T$ [K]'); ax[1].legend(fontsize=7)
    ax[1].set_xlim(0, min(t[-1], 6*e['tauC'])*1e6)
    if name != 'B':
        ax[1].set_ylim(e['Teq']-3, e['case']['Tg0']+1)
    fig.tight_layout(); fig.savefig(f'fig{name}.pdf')
# ---------------- class runs (test B, full EOS, relax_igmix_max_ent_finite)
e = res['B']; ref = e['refs']['fine'][0]; M0 = ref[0, 3]; tr = ref[:, 0]; Pr = (ref[:, 3]-M0)/(e['Meq']-M0)
PpT = (e['pT'][2]-M0)/(e['Meq']-M0)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax[0].plot(tr*1e6, Pr, color=COL['ref'], label='resolved reference')
ax[0].plot(e['tc']*1e6, PpT, '-.', color=COL['pT'], label='0D pT inst. (ST, time-exact)')
M['class'] = {}
mk = {'1.00E-02': ('-', None), '1.00E-01': ('s', 3), '1.00E+00': ('o', 4), '1.00E+01': ('^', 6)}
for f, (st, ms) in mk.items():
    d = np.genfromtxt(f'class_dt{f}.csv', delimiter=',', names=True)
    P = (d['M']-d['M'][0])/(CLS_MEQ-d['M'][0])
    lbl = rf'class $\Delta t={float(f):g}\,\tau_C$'
    if ms is None:
        ax[0].plot(d['t']*1e6, P, color=COL['cls'], label=lbl)
    else:
        ax[0].plot(d['t']*1e6, P, st, ms=ms, mfc='none', label=lbl)
    Pri = np.interp(d['t'], tr, Pr); Ppi = np.interp(d['t'], e['tc'], PpT)
    M['class'][f] = dict(steps=int(len(d)-1), exact_steps=int(d['chem_exact'].sum()), max_dP_ref=float(np.max(np.abs(P-Pri))),
                         max_dP_STmodel=float(np.max(np.abs(P-Ppi))), overshoot=float(max(0, P.max()-1)), ierr_max=int(d['ierr'].max()))
    if f == '1.00E-02':
        ax[1].plot(d['t']*1e6, d['nu'], color=COL['cls'])
ax[0].set_xlabel(r'$t$ [$\mu$s]'); ax[0].set_ylabel('evaporation progress $P$'); ax[0].legend(fontsize=6.5); ax[0].set_xlim(0, 300)
ax[1].set_xlabel(r'$t$ [$\mu$s]'); ax[1].set_ylabel(r'local $\nu$ [kg s m$^{-5}$]'); ax[1].set_xlim(0, 300)
fig.tight_layout(); fig.savefig('figClass.pdf')
json.dump(M, open('metrics.json', 'w'), indent=1)
print(json.dumps(M, indent=1))
