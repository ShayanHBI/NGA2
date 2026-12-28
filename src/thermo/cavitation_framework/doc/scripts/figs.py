# Figures of cavitation.tex: threshold (temperature, tension rate) and planar spall. Run from doc/.
import sys,os,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'rate'); sys.path.insert(0,'scripts')
import spall1d as m; from verify_ramp import ramp; from spall_ps import ld,analyze
plt.style.use('nga2paper'); ink,mut,liq='#333333','#8a8a8a','#2a78d6'
def pcav(T,V=8.65e-17):
    tau=1-T/647.096; sig=235.8e-3*tau**1.256*(1-.625*tau); Psi=.4869-6.1425e-4*T
    rho=999.8-0.0045*(T-277)**2 if T<373 else 958
    L=np.log(rho/m.m1*np.sqrt(2*Psi*sig/np.pi/m.m1)*V); return np.sqrt(16*np.pi*(Psi*sig)**3/(3*m.kB*T*L))/1e6
fig,ax=plt.subplots(1,2,figsize=(6.5,2.9))
a=ax[0]; T=np.linspace(0,90,91); a.plot(T,[pcav(t+273.15) for t in T],color=liq,lw=1.4,label='De Andrade et al.')
V=np.array([[10,29.8],[20,28.9],[40,24.7],[60,21.8],[80,17.4],[90,14.9]]); H=np.array([[0.1,26.4],[20,24.0],[40,21.5],[80,16.5]])
a.plot(V[:,0],V[:,1],'s',mfc='none',mec=mut,mew=.9,ms=5,label='In the fit'); a.plot([23.3],[28.7],'s',mfc='none',mec=mut,mew=.9,ms=5)
a.plot(H[:,0],H[:,1],'o',color='0.55',ms=5,label='Herbert et al.'); a.errorbar([20],[27.5],yerr=[[1.1],[1.9]],fmt='^',color='0.55',ms=5,capsize=2,lw=.8,label='Maxwell et al.')
a.set_xlabel(r'$T_l$ [$^\circ$C]'); a.set_ylabel(r'$s_\mathrm{cav}$ [MPa]'); a.set_xlim(-2,92); a.set_ylim(10,36)
for t,v in H: print('Herbert %.1f C: meas %.1f eq %.1f (%+.0f%%)'%(t,v,pcav(t+273.15),100*(pcav(t+273.15)/v-1)))
print('Vlaisavljevich max dev %.1f MPa'%max(abs(pcav(t+273.15)-v) for t,v in V))
a=ax[1]; E=np.logspace(2,6.7,120); a.plot(E,[max(m.law(e),m.s0)/1e6 for e in E],color=liq,lw=1.4,label='Closed law')
R=[1e4,3e4,1e5,3e5,1e6,3e6]; a.plot(R,[ramp(e) for e in R],'D',mfc='none',mec=ink,mew=.9,ms=5,label='Integration')
B=np.array([[9e4,42,1.5],[5e4,41,1.5],[5e4,46,4],[1.4e5,44,1.5],[1e5,39,1.5]]); a.errorbar(2*B[:,0],B[:,1],yerr=B[:,2],fmt='o',color='0.55',ms=5,capsize=2,lw=.8,label=r'Spall, $E=2\dot\varepsilon$')
a.set_xscale('log'); a.set_xlabel(r'$E$ [s$^{-1}$]'); a.set_ylabel(r'$s$ [MPa]'); a.set_ylim(20,70); a.set_xlim(1.5e2,5e6)
for x,l in zip(ax,'ab'):
    x.text(.03,.97,'$(%s)$'%l,transform=x.transAxes,va='top',fontsize=11); x.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2,columnspacing=1,handletextpad=.4)
fig.tight_layout(); fig.savefig('figs/fig_threshold.pdf'); plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(6.5,2.9)); a=ax[0]; old='runs/t%d_T_dx1e-6'
for d,c,k,l in ((old%2,mut,'o',r'$p_\mathrm{cav}(T_l)$'),('runs/t2_TE_dx1e-6',liq,'D',r'$p_\mathrm{cav}(T_l,E)$')):
    q=ld(d); t=q[:,1]*1e9; W=q[:,3]; g=t<264; a.plot(t[g],W[g],color=c,lw=.7); s=np.interp(np.linspace(35,252,15)+(8 if k=='D' else 0),t,W); a.plot(np.linspace(35,252,15)+(8 if k=='D' else 0),s,k,mfc='none',mec=c,mew=.9,ms=5,label=l)
for y in (413,357): a.axhline(y,color='0.55',ls='--',lw=.9)
a.set_xlabel(r'$t$ [ns]'); a.set_ylabel(r'$W$ [m/s]'); a.set_xlim(20,265); a.set_ylim(330,425)
a=ax[1]; X={2:(1.8e5,42,1.5),3:(1.0e5,41,1.5),5:(1.0e5,46,4),6:(2.8e5,44,1.5),7:(2.0e5,39,1.5)}
for i,(t,(e,q,dq)) in enumerate(X.items()):
    f='runs/t%d_TE_dx'%t; fine=[z for z in ('2.5e-7','5e-7') if os.path.isdir(f+z)][0]
    P=analyze(f+fine)[2]; P1=analyze(f+'1e-6')[2]; O=analyze(old%t)[2]; print('test',t,'fine',fine,'Ps %.1f (%+.0f%%) 1um %.1f thrT %.1f (%+.0f%%)'%(P,100*(P/q-1),P1,O,100*(O/q-1)))
    L=lambda s:s if i==0 else None
    a.errorbar(i,q,yerr=dq,fmt='o',color='0.55',ms=5,capsize=2,lw=.8,label=L('Measured')); a.plot(i-.15,O,'o',mfc='none',mec=mut,mew=.9,ms=5,label=L(r'$p_\mathrm{cav}(T_l)$')); a.plot(i+.15,P,'D',mfc='none',mec=liq,mew=.9,ms=5,label=L(r'$p_\mathrm{cav}(T_l,E)$'))
a.set_xticks(range(5)); a.set_xticklabels(list(X)); a.minorticks_off(); a.set_xlabel('Test'); a.set_ylabel(r'$P_s$ [MPa]'); a.set_ylim(15,55)
for x,l in zip(ax,'ab'): x.text(.03,.97,'$(%s)$'%l,transform=x.transAxes,va='top',fontsize=11); x.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2,columnspacing=1,handletextpad=.4)
fig.tight_layout(); fig.savefig('figs/fig_spall.pdf')
