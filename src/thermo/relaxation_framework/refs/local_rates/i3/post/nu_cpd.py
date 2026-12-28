import os, re, numpy as np, matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
R = os.path.expanduser('~/Desktop/local_rates/i3/runs')
D, U, Tinf, Tdrop, Re, Pr = 1e-3, 50.0, 350.0, 300.0, 3000.0, 0.71
tref = D/U; win = (2.0, 4.0)
# Churchill-Bernstein (cylinder in crossflow)
CB = 0.3+0.62*Re**0.5*Pr**(1/3)/(1+(0.4/Pr)**(2/3))**0.25*(1+(Re/282000)**0.625)**0.8

def load(cpd):
    d = f'{R}/inv_cpd{cpd}'; f = f'{d}/monitor/gas_over_liq_drop_cpd{cpd}_nusselt'
    if not os.path.isfile(f): return None
    log = open(f'{d}/monitor/log').read()
    kg = float(re.search(r'\[Drop\] Re_D.*?rhoG1\s+(.*)', log).group(1).split()[4])
    a = np.loadtxt(f, skiprows=2)
    if a.ndim < 2 or len(a) < 2: return None
    t = a[:, 1]/tref; Nu = a[:, 2]/(np.pi*kg*(Tinf-Tdrop))
    return dict(t=t, Nu=Nu, kg=kg, shape=a[-1, -3:])

cpds = [64, 128, 256]; cols = {64: '#9ecae1', 128: '#4292c6', 256: '#08306b'}
data = {c: load(c) for c in cpds}; data = {c: v for c, v in data.items() if v is not None}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3), gridspec_kw=dict(width_ratios=[1.6, 1]))
a1.axvspan(*win, color='0.92', zorder=0, label='averaging window')
rows = []
for c, v in data.items():
    a1.plot(v['t'], v['Nu'], color=cols[c], lw=1.2, label=f'CPD {c}')
    m = (v['t'] >= win[0]) & (v['t'] <= win[1])
    if v['t'][-1] >= win[1]-1e-6 and m.any():
        w = np.gradient(v['t'])[m]; mean = np.sum(v['Nu'][m]*w)/np.sum(w)
        rows.append((c, mean, v['Nu'][m].min(), v['Nu'][m].max()))
    print(f"CPD {c}: t_end={v['t'][-1]:.3f} D/U, kg={v['kg']:.6g}, last Nu={v['Nu'][-1]:.2f}, shape dx/D,Lx/D,Ly/D={v['shape']}")
a1.axhline(CB, color='0.2', ls='--', lw=1.2, label=f'Churchill-Bernstein {CB:.1f}')
a1.set_xlabel('t U/D'); a1.set_ylabel('Nu_D'); a1.set_xlim(0, 4); a1.set_ylim(0, 80)
a1.legend(frameon=False, fontsize=9); a1.set_title('(a) drop Nusselt number vs time', loc='left', fontsize=10)
for c, mean, lo, hi in rows:
    a2.errorbar(c, mean, yerr=[[mean-lo], [hi-mean]], fmt='o', ms=8, color=cols[c], ecolor='0.4', capsize=4)
    a2.annotate(f'{mean:.1f}', (c, mean), textcoords='offset points', xytext=(9, -3), fontsize=9)
    print(f'CPD {c}: mean Nu_D over {win} = {mean:.2f} (min {lo:.2f}, max {hi:.2f}), /CB = {mean/CB:.3f}')
a2.axhline(CB, color='0.2', ls='--', lw=1.2)
a2.set_xscale('log', base=2); a2.set_xticks(cpds); a2.set_xticklabels([str(c) for c in cpds]); a2.set_xlim(45, 360)
a2.set_ylim(0, 80); a2.set_xlabel('CPD'); a2.set_ylabel(f'mean Nu_D, t U/D in [{win[0]:g}, {win[1]:g}]')
a2.set_title('(b) window mean (bars: min/max)', loc='left', fontsize=10)
fig.suptitle('gas_over_liq_drop, film model inversion (two-row Blasius), conduct_mixed on, conduct_dist off; Re_D=3000, Pr=0.71, mesh E', fontsize=9)
fig.tight_layout(); out = os.path.expanduser('~/Desktop/local_rates/i3/post/nu_cpd.pdf'); fig.savefig(out); print(out, f'CB={CB:.3f}')
