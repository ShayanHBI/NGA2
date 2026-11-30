# Field 1989 frames i,j vs NGA2 vapour with CNT p_cav(T), lambda=2.175 (-90 MPa at 300 K), 256 cells/D, pTg
import glob, sys, numpy as np, yt, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from PIL import Image
yt.set_log_level(50); plt.rcParams.update({'font.size':8})
run,img,out=sys.argv[1:4]
fig,ax=plt.subplots(2,2,figsize=(4.6,4.4),constrained_layout=True)
im=Image.open(img)
for r,box in enumerate([(70,10,800,470),(860,10,1600,470)]):
    ax[r,0].imshow(np.array(im.crop(box).convert('L')),cmap='gray'); ax[r,0].axis('off'); ax[r,0].set_title('Field et al. 1989, frame %s'%('ij'[r]),fontsize=7)
fs=sorted(glob.glob(run+'/plt.nga2.cell.*')); tt=np.array([float(open(f+'/Header').read().split('\n')[20]) for f in fs])
for r,t in enumerate([8.72e-6,9.72e-6]):
    ds=yt.load(fs[int(np.argmin(abs(tt-t)))]); g=ds.covering_grid(level=2,left_edge=ds.domain_left_edge,dims=ds.domain_dimensions*4)
    VF=g['boxlib','VF'].d[:,:,0].T; Yv=g['boxlib','Yv'].d[:,:,0].T
    x=np.linspace(ds.domain_left_edge[0].d,ds.domain_right_edge[0].d,VF.shape[1])*1e3; y=np.linspace(0,ds.domain_right_edge[1].d,VF.shape[0])*1e3
    vap=np.where((Yv>0.5)&(VF<0.999),1-VF,np.nan)
    ax[r,1].contour(x,y,VF,[0.5],colors='k',linewidths=0.6)
    pc=ax[r,1].pcolormesh(x,y,vap,norm=LogNorm(1e-3,1),cmap='inferno_r',shading='auto',rasterized=True)
    ax[r,1].set_aspect('equal'); ax[r,1].set_xlim(-5.5,5.5); ax[r,1].set_ylim(0,10); ax[r,1].set_title(r'NGA2, CNT $\lambda$=2.175, %.2f $\mu$s'%(float(ds.current_time)*1e6),fontsize=7)
    m=np.isfinite(vap)&(VF>0.5)
    print('t=%.2f us: vapour cells inside liquid at y in [%s] mm'%(float(ds.current_time)*1e6, ('%.2f-%.2f'%(np.repeat(y[:,None],len(x),1)[m].min(),np.repeat(y[:,None],len(x),1)[m].max())) if m.any() else 'none'))
fig.colorbar(pc,ax=ax[:,1],shrink=0.7,label='vapour volume fraction')
fig.savefig(out,dpi=200); fig.savefig(out.replace('.pdf','.png'),dpi=110)
