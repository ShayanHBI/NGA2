# B8 figure: threshold Pm vs duration T, Kedrinskii Table 6.2 vs NGA2 (quasi-steady growth / inertial growth) for gas-nuclei counts
import re, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=sys.argv[1]
def scan(f):
    r={}
    for l in open(f):
        m=re.match(r'N=([\de.+]+) T=([\d.]+):.*Pth\(1e-4\)=([-\d.na]+) Pth\(1e-3\)=([-\d.na]+)',l)
        if m: r[(float(m[1]),float(m[2]))]=(float(m[3]),float(m[4]))
    return r
def rp(f):
    r={}
    for l in open(f):
        m=re.match(r'N=([\de.+]+) rp T=([\d.]+):.*Pth\(1e-4\)=([-\d.na]+) Pth\(1e-3\)=([-\d.na]+)',l)
        if m: r[(float(m[1]),float(m[2]))]=(float(m[3]),float(m[4]))
    return r
Tm=[2.9,3.2,4.0,4.5,4.8,6.0]; Pm=[6.5,5.25,3.4,3.1,2.7,1.8]; T=[2.9,4.0,6.0]
col={1e6:'#257de0',1e7:'#f47230',1e8:'#00b894',1e9:'#c98a00'}
lab={1e6:r'$N_g=10^6$ m$^{-3}$',1e7:r'$10^7$',1e8:r'$10^8$',1e9:r'$10^9$'}
fig,axs=plt.subplots(1,2,figsize=(10,4.2),sharey=True)
for ax,f,title,Ns in ((axs[0],D+'/scanG_new.txt','quasi-steady growth (previous)',[1e7,1e8,1e9]),(axs[1],D+'/scanZ.txt','inertial growth (final model)',[1e6,1e7,1e8,1e9])):
    r=scan(f)
    for N in Ns:
        lo=np.array([r[(N,t)][0] for t in T]); hi=np.array([r[(N,t)][1] for t in T])
        lo=np.where(lo<0,0.5,lo); hi=np.where(np.isnan(hi),13.0,hi)
        ax.plot(T,np.where(np.isnan(lo),13.0,lo),'-',color=col[N],lw=2,marker='o',ms=6,label=lab[N])
        ax.plot(T,hi,'--',color=col[N],lw=1.5)
        ax.fill_between(T,np.where(np.isnan(lo),13.0,lo),hi,color=col[N],alpha=0.12,lw=0)
    if 'inertial' in title:
        q=rp(D+'/pk1d_rp_scan.txt')
        for N in Ns:
            v=[q[(N,t)][1] for t in T]; ax.plot(T,v,'s',mfc='none',mec=col[N],ms=8,mew=1.2)
        ax.plot([],[],'s',mfc='none',mec='0.3',ms=8,label=r'full RP (1D ref.), $\phi=10^{-3}$')
    ax.plot(Tm,Pm,'k^',ms=8,label='Kedrinskii Table 6.2')
    ax.set_yscale('log'); ax.set_ylim(0.4,14); ax.set_xlabel(r'pulse duration $T$ [$\mu$s]'); ax.set_title(title,fontsize=10)
    ax.grid(True,which='both',color='0.9',lw=0.6); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
    ax.legend(fontsize=8,frameon=False,loc='upper center',bbox_to_anchor=(0.5,-0.16),ncol=3)
axs[0].set_ylabel(r'threshold peak pressure $P_m$ [MPa]')
fig.text(0.5,-0.13,r'band: $\phi=10^{-4}$ (solid, circles) to $10^{-3}$ (dashed); values at 13 MPa are above the scanned range, at 0.5 below it',ha='center',fontsize=8)
fig.tight_layout(); fig.savefig(sys.argv[2],bbox_inches='tight'); fig.savefig(sys.argv[2].replace('.pdf','.png'),dpi=130,bbox_inches='tight')
