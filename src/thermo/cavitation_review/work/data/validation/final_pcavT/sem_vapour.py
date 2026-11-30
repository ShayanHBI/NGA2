# Interior vapour (r<10 mm, Yv>0.5, VF<0.999) in the Sembian column runs: extent vs time; figure at the last frame
import glob, sys, numpy as np, yt, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
yt.set_log_level(50); plt.rcParams.update({'font.size':8})
def ptime(f):
    L=open(f+'/Header').read().split('\n'); n=int(L[1]); return float(L[3+n])
runs=sys.argv[1:-1]; out=sys.argv[-1]
fig,ax=plt.subplots(1,len(runs),figsize=(3.4*len(runs),1.9),constrained_layout=True,squeeze=False)
for c,(spec) in enumerate(runs):
    run,lev,lab=spec.split(',')
    fs=sorted(glob.glob(run+'/plt.nga2.cell.*')); tt=np.array([ptime(f) for f in fs])
    for f,t in zip(fs,tt):
        if t<34e-6: continue
        ds=yt.load(f); ad=ds.all_data(); x=ad['index','x'].d; y=ad['index','y'].d; VF=ad['boxlib','VF'].d; Yv=ad['boxlib','Yv'].d
        m=(Yv>0.5)&(VF<0.999)&(x**2+y**2<1e-4)
        print(f'{lab} t={t*1e6:.2f} us interior vapour cells {m.sum()}'+(f' x {x[m].min()*1e3:.2f}..{x[m].max()*1e3:.2f} y {y[m].min()*1e3:.2f}..{y[m].max()*1e3:.2f} mm, min VF {VF[m].min():.3f}' if m.any() else ''))
    ds=yt.load(fs[-1]); L=int(lev); g=ds.covering_grid(level=L,left_edge=[-0.012,0,ds.domain_left_edge[2].d],dims=[int(0.024/ds.index.get_smallest_dx().d)+0,int(0.012/ds.index.get_smallest_dx().d),1])
    VF=g['boxlib','VF'].d[:,:,0].T; Yv=g['boxlib','Yv'].d[:,:,0].T
    xx=np.linspace(-12,12,VF.shape[1]); yy=np.linspace(0,12,VF.shape[0]); R=np.sqrt(xx[None,:]**2+yy[:,None]**2)
    vap=np.where((Yv>0.5)&(VF<0.999)&(R<10),1-VF,np.nan)
    a=ax[0,c]; a.contour(xx,yy,VF,[0.5],colors='k',linewidths=0.6)
    pc=a.pcolormesh(xx,yy,vap,norm=LogNorm(1e-3,1),cmap='inferno_r',shading='auto',rasterized=True)
    a.axvline(6.8,color='#257de0',ls='--',lw=1); a.text(6.9,3.3,'cloud\n(exp.)',color='#257de0',fontsize=7)
    a.set_aspect('equal'); a.set_xlim(0,12); a.set_ylim(0,4); a.set_title(f'{lab}, {float(ds.current_time)*1e6:.1f} $\\mu$s',fontsize=8); a.set_xlabel('x [mm]')
ax[0,0].set_ylabel('y [mm]'); fig.colorbar(pc,ax=ax[0,:],shrink=0.8,label='vapour volume fraction')
fig.savefig(out,dpi=200); fig.savefig(out.replace('.pdf','.png'),dpi=110)
