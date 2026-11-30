# Fig. 0D: (a) KCT p_cav(T) vs data, (b) peak tension vs strain rate: KCT vs TNP intrinsic branch vs spall/ns data
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys
D=sys.argv[1]; out=sys.argv[2]
KCT='#257de0'; TNP='#f47230'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6})
C=np.array([[float(x) for x in l.split()[1:]] for l in open(D+'/pcav0d.txt') if l.startswith('CURVE')])
T=C[:,0]-273.15; p=-C[:,1:]/1e6   # columns lambda 1,0.9,0.95,1.2,1.3
fig,ax=plt.subplots(1,2,figsize=(7.0,2.9),constrained_layout=True)
a=ax[0]
a.plot(T,p[:,0],color=KCT,lw=1.6,label=r'KCT, $\lambda=1$')
a.plot(T,p[:,1],color=KCT,lw=1.6,ls='--',label=r'KCT, $\lambda=0.90$ (fit to Herbert at 20 $^\circ$C)')
V=np.array([[10,29.8],[20,28.9],[40,24.7],[60,21.8],[80,17.4],[90,14.9]])
a.plot(V[:,0],V[:,1],'s',mfc='none',mec='0.55',ms=5,label='Vlaisavljevich 2016 (in fit)')
a.plot([23.3],[28.7],'D',mfc='none',mec='0.55',ms=5,label='Davitt 2010 (EPL data in fit)')
H=np.array([[0.1,26.4],[20,24.0],[40,21.5],[80,16.5]])
a.plot(H[:,0],H[:,1],'o',color='k',mfc='k',ms=4.5,label='Herbert 2006 (independent)')
a.errorbar([20],[27.5],yerr=[[1.1],[1.9]],fmt='^',color='k',mfc='none',ms=5,capsize=2,lw=0.8,label='Maxwell 2013 water, gels (indep.)')
a.set_xlabel(r'$T$ [$^\circ$C]'); a.set_ylabel(r'$-p_\mathrm{cav}$ [MPa]'); a.set_xlim(0,92); a.set_ylim(10,36)
a.legend(frameon=False,fontsize=6.5,loc='lower left'); a.set_title('(a) threshold vs temperature',fontsize=9,loc='left')
a=ax[1]
R=[l.split() for l in open(D+'/ramp0d.txt') if l.startswith('RAMP')]
R=np.array([[float(x) for x in r[1:]] for r in R])
for lam,ls in [(0.95,'-'),(1.0,'--')]:
    m=np.isclose(R[:,0],lam)
    a.plot(R[m,1],R[m,2]/1e6,color=TNP,lw=1.6,ls=ls,label=r'TNP, $\lambda=%.2f$'%lam)
    a.plot(R[m,1],R[m,3]/1e6,color=KCT,lw=1.6,ls=ls,label=r'KCT, $\lambda=%.2f$'%lam)
B=np.array([[9e4,42,1.5],[5e4,41,1.5],[5e4,46,4],[1.4e5,44,1.5],[1e5,39,1.5]])
a.errorbar(B[:,0],B[:,1],yerr=B[:,2],fmt='o',color='k',ms=4,capsize=2,lw=0.8,label='Bogach & Utkin 2000 (spall)')
a.errorbar([2e7],[145],yerr=[38],xerr=[[1e7],[1e7]],fmt='s',color='k',mfc='none',ms=5,capsize=2,lw=0.8,label='Stan 2016 (ns drops)')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel(r'strain rate $\dot\varepsilon$ [s$^{-1}$]'); a.set_ylabel('peak tension [MPa]')
a.set_xlim(1e3,1e9); a.set_ylim(15,300); a.set_yticks([20,30,50,100,200]); a.set_yticklabels(['20','30','50','100','200']); a.minorticks_off() if False else None
a.legend(frameon=False,fontsize=6.5,loc='upper left'); a.set_title('(b) peak tension vs loading rate, 20 $^\circ$C',fontsize=9,loc='left')
fig.savefig(out); fig.savefig(out.replace('.pdf','.png'),dpi=150)
