import glob, numpy as np, yt, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from PIL import Image
yt.set_log_level(50)
plt.rcParams.update({'font.size':8})
# Figure 1: bulk-liquid minimum pressure vs time, no phase change
fig,ax=plt.subplots(figsize=(3.4,2.4),constrained_layout=True)
for L,n,c in [('L2',128,'C0'),('L3',256,'C1'),('L4',512,'C2')]:
    try: d=np.loadtxt('/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/54da2deb-43a7-40c1-9e48-aa414441ade5/scratchpad/mesh/'+L+'/monitor/impact',skiprows=2)
    except Exception: continue
    ax.plot(d[:,1]*1e6,d[:,8]/1e6,c,lw=0.8,label='%d cells/D (min %.0f MPa)'%(n,d[:,8].min()/1e6))
for th,ls in [(-25,':'),(-88,'--')]: ax.axhline(th,color='k',ls=ls,lw=0.6)
ax.text(0.3,-22,'clean water, -25 MPa',fontsize=6); ax.text(0.3,-85,'Wu 2018 line at 300 K',fontsize=6)
for t,l in [(8.72,'i'),(9.72,'j')]: ax.axvline(t,color='0.6',lw=0.5); ax.text(t,5,l,ha='center',fontsize=7)
ax.set_xlabel(r'$t$ after contact [$\mu$s]'); ax.set_ylabel('min liquid pressure [MPa]'); ax.set_xlim(0,10.6); ax.set_ylim(-130,10)
ax.legend(fontsize=6,loc='lower left',frameon=False)
fig.savefig('/Users/shayanhbi/Desktop/cavitation_review/fig_mesh.pdf')
# Figure 2: Field frames i,j and vapour fields
fig,ax=plt.subplots(2,3,figsize=(6.6,4.2),constrained_layout=True)
im=Image.open('/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/54da2deb-43a7-40c1-9e48-aa414441ade5/scratchpad/mesh/fig5_ij_tall.png'); w,h=im.size
for r,box in enumerate([(70,10,800,470),(860,10,1600,470)]):
    ax[r,0].imshow(np.array(im.crop(box).convert('L')),cmap='gray'); ax[r,0].axis('off')
    ax[r,0].set_title('Field et al. 1989, frame %s'%('ij'[r]),fontsize=7)
def frames(run):
    fs=sorted(glob.glob(run+'/plt.nga2.cell.*')); return fs,np.array([float(open(f+'/Header').read().split('\n')[20]) for f in fs])
for c,(run,lab) in enumerate([('/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/54da2deb-43a7-40c1-9e48-aa414441ade5/scratchpad/mesh/T25/amrviz/field_impact_stag_relax_pTg_c25',r'$p_\mathrm{cav}=-25$ MPa'),('/Users/shayanhbi/Repositories/NGA2/examples/field_impact_stag/amrviz/field_impact_stag_relax_pTg_nasgf',r'Wu line ($-88$ MPa)')],start=1):
    fs,tt=frames(run)
    for r,t in enumerate([8.72e-6,9.72e-6]):
        ds=yt.load(fs[int(np.argmin(abs(tt-t)))]); g=ds.covering_grid(level=2,left_edge=ds.domain_left_edge,dims=ds.domain_dimensions*4)
        VF=g['boxlib','VF'].d[:,:,0].T; Yv=g['boxlib','Yv'].d[:,:,0].T
        x=np.linspace(ds.domain_left_edge[0].d,ds.domain_right_edge[0].d,VF.shape[1])*1e3; y=np.linspace(0,ds.domain_right_edge[1].d,VF.shape[0])*1e3
        ax[r,c].contour(x,y,VF,[0.5],colors='k',linewidths=0.6)
        pc=ax[r,c].pcolormesh(x,y,np.where((Yv>0.5)&(VF<0.999),1-VF,np.nan),norm=LogNorm(1e-3,1),cmap='inferno_r',shading='auto',rasterized=True)
        ax[r,c].set_aspect('equal'); ax[r,c].set_xlim(-5.5,5.5); ax[r,c].set_ylim(0,10); ax[r,c].set_title('%s, %.2f $\mu$s'%(lab,float(ds.current_time)*1e6),fontsize=7)
fig.colorbar(pc,ax=ax[:,1:],shrink=0.7,label='vapour volume fraction')
fig.savefig('/Users/shayanhbi/Desktop/cavitation_review/fig_vapour.pdf',dpi=200)
print('ok')
