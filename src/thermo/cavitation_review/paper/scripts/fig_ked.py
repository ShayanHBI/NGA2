# Kedrinskii benchmark: threshold amplitude vs pulse duration. TNP bands (phi=1e-4..1e-3) for N_g, KCT a priori and inverse
import sys, glob, re, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=sys.argv[1]; out=sys.argv[2]; c=1483.
KCT='#257de0'; TNP='#f47230'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.6})
def scan(pattern):
    res={}
    for d in glob.glob(R+'/'+pattern):
        if not glob.glob(d+'/done'): continue
        m=re.search(r'T([\d.e-]+)_P([\d.e]+)_N([\d.e]+)',d); T,P,N=float(m[1]),float(m[2]),float(m[3])
        a=np.loadtxt(d+'/monitor/surface',skiprows=2); t=a[:,1]; L=a[:,9]+(a[:,10] if a.shape[1]>10 else 0)
        w=(t>T+0.5e-6)&(t<T+3e-6); res.setdefault((N,T),{})[P]=np.polyfit(t[w],L[w],1)[0]/c
    return res
def thr(d,lev):
    P=np.array(sorted(d)); ph=np.array([d[p] for p in P])
    k=np.where((ph[:-1]<lev)&(ph[1:]>=lev))[0]
    if len(k): return np.exp(np.interp(np.log(lev),np.log(ph[k[0]:k[0]+2]),np.log(P[k[0]:k[0]+2])))/1e6
    return np.inf if ph.max()<lev else 0.0
res=scan('M2_*'); s2=scan('M2s_*')
for k,v in s2.items(): res.setdefault(k,{}).update(v)   # switch reruns replace the early pre-switch points
fig,a=plt.subplots(figsize=(5.2,3.0),constrained_layout=True)
Tm=[2.9,3.2,4,4.5,4.8,6]; Pm=[6.5,5.25,3.4,3.1,2.7,1.8]
a.plot(Tm,Pm,'ko',ms=5,label='Kedrinskii 2005, Table 6.2',zorder=5)
for N,col in [(1e6,'#f9b48f'),(1e7,'#f47230'),(1e8,'#a8441a')]:
    Ts=sorted(T for (n,T) in res if n==N)
    if not Ts: continue
    lo=np.array([thr(res[(N,T)],1e-4) for T in Ts]); hi=np.array([thr(res[(N,T)],1e-3) for T in Ts])
    tt=np.array(Ts)*1e6
    m=np.isfinite(lo); a.plot(tt[m],lo[m],'-',color=col,lw=1.6,marker='.',label=r'TNP, $N_g=10^{%d}$ m$^{-3}$'%round(np.log10(N)))
    m=np.isfinite(hi); a.plot(tt[m],hi[m],'--',color=col,lw=1.2)
a.axhline(26.4,color=KCT,lw=1.4); a.text(3.0,12.6,r'KCT a priori ($\lambda=0.96$): no cavitation below 27 MPa $\uparrow$',fontsize=6.5,color=KCT)
a.set_yscale('log'); a.set_ylim(0.4,14); a.set_xlim(2.5,6.5)
a.set_yticks([0.5,1,2,5,10]); a.set_yticklabels(['0.5','1','2','5','10'])
a.set_xlabel(r'pulse duration $T$ [$\mu$s]'); a.set_ylabel(r'threshold amplitude $P_m$ [MPa]')
a.plot([],[],'k-',lw=1,label=r'$\phi=10^{-4}$'); a.plot([],[],'k--',lw=1,label=r'$\phi=10^{-3}$'); a.legend(frameon=False,fontsize=6.5,loc='center left',bbox_to_anchor=(1.01,0.5))
fig.savefig(out); fig.savefig(out.replace('.pdf','.png'),dpi=150)
for (N,T),d in sorted(res.items()): print('N=%.0e T=%.1f thr(1e-4)=%.2f thr(1e-3)=%.2f'%(N,T*1e6,thr(d,1e-4),thr(d,1e-3)))
