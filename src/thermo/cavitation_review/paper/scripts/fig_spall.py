# Spall benchmark figure: (a) free-surface velocity of test 2, KCT vs TNP; (b) spall strength of all tests vs measured
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,__file__.rsplit('/',1)[0]); import spall_ps as s
R=sys.argv[1]; out=sys.argv[2]
KCT='#257de0'; TNP='#f47230'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.6})
fig,ax=plt.subplots(1,2,figsize=(7.0,2.8),constrained_layout=True)
a=ax[0]
for d,c,ls,lab in [('KCT_t2_lam0.96',KCT,'-','KCT'),('TNP_t2_lam0.96',TNP,'-','TNP'),('noswitch_TNP_t2_lam0.96',TNP,':','TNP, without fast-relief switch')]:
    A=s.ld(R+'/'+d); t=A[:,1]*1e9; W=A[:,3]; t0=t[np.argmax(W>0.5*W.max())]
    a.plot(t-t0,W,color=c,ls=ls,lw=1.4,label=lab)
a.axhline(413,color='k',lw=0.7,ls='--'); a.axhline(413-56,color='k',lw=0.7,ls='--')
a.text(205,416,r'measured $W_0$',fontsize=7); a.text(205,413-56+3,r'measured $W_0-\Delta W$',fontsize=7)
a.set_xlim(-20,300); a.set_ylim(300,520); a.set_xlabel(r'$t-t_\mathrm{arrival}$ [ns]'); a.set_ylabel(r'free-surface velocity $W$ [m/s]')
a.legend(frameon=False,fontsize=7,loc='upper right'); a.set_title('(a) test 2, $\\lambda=0.96$',fontsize=9,loc='left')
a=ax[1]
tests=[2,3,5,6,7]; meas=[42.0,41.0,46.0,44.0,39.0]; err=[1.5,1.5,4.0,1.5,1.5]
x=np.arange(len(tests))
for k,(m,c) in enumerate([('KCT',KCT),('TNP',TNP)]):
    P=[]
    for t in tests:
        try: P.append(s.analyze(f'{R}/{m}_t{t}_lam0.96')[2])
        except Exception: P.append(np.nan)
    a.bar(x+(k-0.5)*0.32,P,0.3,color=c,label=m)
a.errorbar(x+0.0,meas,yerr=err,fmt='o',color='k',ms=4,capsize=2,lw=0.8,label='Bogach & Utkin 2000')
a.set_xticks(x); a.set_xticklabels([f'test {t}' for t in tests]); a.set_ylabel(r'spall strength $P_s$ [MPa]'); a.set_ylim(0,62)
a.legend(frameon=False,fontsize=7,loc='upper center',ncol=3); a.set_title('(b) all tests, a-priori $\\lambda=0.96$',fontsize=9,loc='left')
fig.savefig(out); fig.savefig(out.replace('.pdf','.png'),dpi=150)
