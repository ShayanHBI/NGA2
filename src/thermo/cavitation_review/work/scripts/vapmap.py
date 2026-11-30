import sys, glob, numpy as np, yt, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
yt.set_log_level(50)
runs=[(sys.argv[1],'$p_\\mathrm{cav}=p_\\mathrm{sat}$'),(sys.argv[2],'$p_\\mathrm{cav}=-25$ MPa'),(sys.argv[3],'Wu 2018 line ($-88$ MPa)')]
times=[8.72e-6,9.72e-6]
fig,ax=plt.subplots(2,3,figsize=(9,6),constrained_layout=True)
for c,(run,lab) in enumerate(runs):
    files=sorted(glob.glob(run+'/plt.nga2.cell.*')); tt=[]
    for f in files:
        try: tt.append(float(open(f+'/Header').read().split('\n')[20]))
        except: tt.append(np.nan)
    for r,t in enumerate(times):
        ax[r,c].set_aspect('equal'); ax[r,c].set_xlim(-5.5,5.5); ax[r,c].set_ylim(0,10.5)
        if np.nanmin(np.abs(np.array(tt)-t))>0.1e-6:
            ax[r,c].text(0,5,'n/a',ha='center'); continue
        f=files[int(np.nanargmin(np.abs(np.array(tt)-t)))]
        ds=yt.load(f); g=ds.covering_grid(level=2,left_edge=ds.domain_left_edge,dims=ds.domain_dimensions*4)
        VF=g['boxlib','VF'].d[:,:,0].T; Yv=g['boxlib','Yv'].d[:,:,0].T
        x=np.linspace(ds.domain_left_edge[0].d,ds.domain_right_edge[0].d,VF.shape[1])*1e3; y=np.linspace(0,ds.domain_right_edge[1].d,VF.shape[0])*1e3
        av=np.where((Yv>0.5)&(VF<0.999),1-VF,np.nan)
        ax[r,c].contour(x,y,VF,[0.5],colors='k',linewidths=0.6)
        im=ax[r,c].pcolormesh(x,y,av,norm=LogNorm(1e-3,1),cmap='inferno_r',shading='auto')
        ax[r,c].set_title('%s, t=%.2f $\\mu$s'%(lab,float(ds.current_time)*1e6),fontsize=8)
fig.colorbar(im,ax=ax,shrink=0.6,label='vapour volume fraction')
fig.savefig(sys.argv[4],dpi=150)
