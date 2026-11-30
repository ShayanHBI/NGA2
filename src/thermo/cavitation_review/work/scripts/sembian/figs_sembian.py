import glob, sys, numpy as np, yt, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
yt.set_log_level(50)
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6})
RUNS=sys.argv[1] if len(sys.argv)>1 else '/Users/shayanhbi/Desktop/cavitation_review/work/data/runs'; OUT='/Users/shayanhbi/Desktop/cavitation_review/'; WORK=OUT+'work/'
BLUE,ORANGE,AQUA='#257de0','#f47230','#00b894'; INK='#191919'; GREY='#8a8a8a'
SHADE={'L2':'#9cc3f0','L3':'#4f95e6','L4':'#0f4f99'}; NCD={'L2':114,'L3':228,'L4':456}
def mon(d):
    try: return np.loadtxt('%s/%s/monitor/column'%(RUNS,d),skiprows=2)
    except Exception: return None
# lambda(p_cav) at T=300.6 K, Vtau=2.4e-18 from the class (cntcheck/lam_scan)
LS=np.loadtxt(RUNS+'/../cntcheck/lam_scan.txt'); lam=lambda p: np.interp(p,LS[::-1,2],LS[::-1,0])
# Figure: bulk-liquid minimum pressure vs time, p and pT on three grids, pTg at L3
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9),constrained_layout=True)
for a,(M,tl) in zip(ax,[('1.75',(36,48)),('2.40',(28,40))]):
    for L in ['L2','L3','L4']:
        for r,ls in [('','--'),('_pT','-')]:
            d='M%s_%s%s'%(M,L,r)+('48' if (M=='1.75' and L=='L2' and r=='_pT') else '')
            if r=='_pT' and L=='L4' and M=='2.40': d='M2.40_L4_pTnow'
            c=mon(d)
            if c is None: continue
            a.plot(c[:,1]*1e6,c[:,2]/1e6,ls,color=SHADE[L],lw=1.0,label='%s, %d cells/$D$'%('p' if r=='' else 'pT',NCD[L]))
    c=mon('M%s_L3_pTg'%M)
    if c is not None: a.plot(c[:,1]*1e6,c[:,2]/1e6,':',color=ORANGE,lw=1.2,label=r'pTg, 228 cells/$D$, $\lambda=0.22$')
    if M=='2.40': a.axhline(-2.903,color=GREY,lw=0.6); a.text(tl[0]+0.2,-2.903+0.2,r'$p_\mathrm{cav}(\lambda=0.22)$',fontsize=6,color=GREY)
    a.set_xlim(*tl); a.set_xlabel(r'$t$ [$\mu$s]'); a.set_title('Ma %s'%M,fontsize=8)
ax[0].set_ylabel('min bulk liquid pressure [MPa]'); ax[0].set_ylim(-2.2,0.5); ax[1].set_ylim(-9.5,1)
h,l=ax[1].get_legend_handles_labels(); fig.legend(h,l,fontsize=6,frameon=False,ncol=4,loc='outside lower center')
fig.savefig(OUT+'fig_sembian_hist.pdf')
# Figure: focal minimum vs resolution (log-log), Sembian p and pT, Field p, Sembian 2016
fig,ax=plt.subplots(figsize=(4.6,2.6),constrained_layout=True)
F=[(128,99.5),(256,111.2),(512,117.5)]
ax.plot([f[0] for f in F],[f[1] for f in F],'s-',color=AQUA,ms=4,lw=0.9,label='Field 1989 case, p')
for M,col in [('2.40',BLUE),('1.75',ORANGE)]:
    for r,mk,fill in [('','o','none'),('_pT','o',col)]:
        n=[];v=[]
        for L in ['L2','L3','L4']:
            d='M%s_%s%s'%(M,L,r)
            if r=='_pT' and M=='1.75' and L=='L2': d+='48'
            if r=='_pT' and M=='2.40' and L=='L4': d='M2.40_L4_pTnow'
            c=mon(d)
            if c is None: continue
            n.append(NCD[L]); v.append(-c[:,2].min()/1e6)
        ax.plot(n,v,mk+('--' if r=='' else '-'),color=col,mfc=fill,ms=4,lw=0.9,label='Sembian case Ma %s, %s'%(M,'p' if r=='' else 'pT'))
ax.plot([440,440],[0.424,2.329],'*',color=INK,ms=6,label='Sembian 2016 (Star-CCM+)')
x=np.array([100,600]); ax.plot(x,4.4*(x/114)**0.5,':',color=GREY,lw=0.8); ax.text(330,9.5,r'$\propto N^{1/2}$',fontsize=6,color=GREY)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel(r'cells per diameter $N$'); ax.set_ylabel('|focal minimum pressure| [MPa]')
ax.set_xticks([114,228,456]); ax.set_xticklabels(['114','228','456']); ax.minorticks_off(); ax.set_yticks([0.5,1,2,5,10,20,50,100]); ax.set_yticklabels(['0.5','1','2','5','10','20','50','100'])
ax.legend(fontsize=5.5,frameon=False,loc='upper left',bbox_to_anchor=(1.0,1.0))
fig.savefig(OUT+'fig_sembian_conv.pdf')
# Figure: incident blast at 200 mm, this work vs Sembian 2016 Fig. 5 (numerical)
fig,ax=plt.subplots(figsize=(3.3,2.3),constrained_layout=True)
ref=np.loadtxt(RUNS+'/../sembian/fig5_num200.txt')
ax.plot(ref[:,0],ref[:,1],'-',color=GREY,lw=1.6,label='Sembian 2016, Fig. 5 NUM (digitized)')
for M,col in [('2.40',BLUE),('1.75',ORANGE)]:
    pr=np.loadtxt(RUNS+'/../blast1d/blast_Ma%s.dat.probe200'%M)
    i=np.argmax(pr[:,1]); ax.plot((pr[:,0]-pr[i,0])*1e6,pr[:,1]/1e5,'-',color=col,lw=0.9,label='this work, Ma %s'%M)
ax.set_xlim(-2,26); ax.set_ylim(0.5,7.5); ax.set_xlabel(r'$t-t_\mathrm{peak}$ [$\mu$s]'); ax.set_ylabel(r'$p$ [bar]'); ax.legend(fontsize=6,frameon=False)
fig.savefig(OUT+'fig_sembian_blast.pdf')
# Figure: vapour from the pTg run (lambda=0.22) at 40 us, Ma 2.4, and the pT pressure field at the focus
fig,ax=plt.subplots(1,2,figsize=(6.6,2.0),constrained_layout=True)
def last(d,t):
    fs=sorted(glob.glob('%s/%s/amrviz/*/plt.nga2.cell.*'%(RUNS,d))); tt=np.array([float(yt.load(f).current_time) for f in fs])
    return yt.load(fs[int(np.argmin(abs(tt-t)))])
for a,(d,t,fld) in zip(ax,[('M2.40_L3_pT',36.86e-6,'PL'),('M2.40_L3_pTg',40.0e-6,'VF')]):
    ds=last(d,t); lev=ds.index.max_level; dx=ds.index.get_smallest_dx().d
    le=[2e-3,0.0,ds.domain_left_edge[2].d]; n=[int(9.5e-3/dx),int(2.5e-3/dx),1]
    g=ds.covering_grid(level=lev,left_edge=le,dims=n); x=(le[0]+(np.arange(n[0])+0.5)*dx)*1e3; y=(np.arange(n[1])+0.5)*dx*1e3
    VF=g['boxlib','VF'].d[:,:,0].T
    if fld=='PL':
        P=np.where(VF>0.5,g['boxlib','PL'].d[:,:,0].T/1e6,np.nan); pc=a.pcolormesh(x,y,P,cmap='RdBu',vmin=-4,vmax=4,shading='auto',rasterized=True)
        fig.colorbar(pc,ax=a,label=r'$p_l$ [MPa]',shrink=0.9); a.set_title(r'pT, %.2f $\mu$s (focal minimum)'%(float(ds.current_time)*1e6),fontsize=7)
    else:
        V=np.where((VF<0.999)&(VF>0.5),1-VF,np.nan); pc=a.pcolormesh(x,y,V,cmap='Blues',vmin=0,vmax=0.2,shading='auto',rasterized=True)
        fig.colorbar(pc,ax=a,label='vapour volume fraction',shrink=0.9); a.set_title(r'pTg, $\lambda=0.22$, %.2f $\mu$s'%(float(ds.current_time)*1e6),fontsize=7)
    a.contour(x,y,VF,[0.5],colors=INK,linewidths=0.6); a.axvline(11-4.2,color=GREY,lw=0.6,ls='--'); a.set_aspect('equal'); a.set_xlabel('x [mm]'); a.set_ylabel('y [mm]')
fig.savefig(OUT+'fig_sembian_vap.pdf',dpi=250)
# Table data: focal minima and lambda brackets
print('grid  run   Ma1.75[MPa]  Ma2.40[MPa]  lambda bracket')
for L in ['L2','L3','L4']:
    for r in ['','_pT']:
        v={}
        for M in ['1.75','2.40']:
            d='M%s_%s%s'%(M,L,r)
            if r=='_pT' and M=='1.75' and L=='L2': d+='48'
            if r=='_pT' and M=='2.40' and L=='L4': d='M2.40_L4_pTnow'
            c=mon(d); v[M]=c[:,2].min() if c is not None else np.nan
        print('%s %4s %8.3f %8.3f   (%.3f, %.3f)'%(L,r or '_p',v['1.75']/1e6,v['2.40']/1e6,lam(v['1.75']),lam(v['2.40'])))
