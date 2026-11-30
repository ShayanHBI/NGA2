# Field drop impact: (a) mesh convergence of the pT tension field; (b-e) frame i: photograph, pT running minimum, KCT vapour, TNP void
import sys, numpy as np, matplotlib, yt; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
sys.path.insert(0,__file__.rsplit('/',1)[0]); import field_pmin as F
yt.set_log_level(50)
R=sys.argv[1]; img=sys.argv[2]; out=sys.argv[3]; Lm=sys.argv[4] if len(sys.argv)>4 else '3'; Lt=sys.argv[5] if len(sys.argv)>5 else Lm
KCT='#257de0'; TNP='#f47230'
plt.rcParams.update({'font.size':8,'axes.linewidth':0.6})
fig=plt.figure(figsize=(7.2,5.0)); gs=fig.add_gridspec(2,3,height_ratios=[1,1.25],hspace=0.45,wspace=0.35,left=0.08,right=0.97,top=0.94,bottom=0.08)
a=fig.add_subplot(gs[0,:2]); a.spines[['top','right']].set_visible(False)
N=np.array([128,256,512]); fmin=[]; t25=[]; t90=[]
for L in (2,3,4):
    m=F.mon(f'{R}/pT_L{L}'); t,pl=m[:,1],m[:,8]
    fmin.append(-pl.min()/1e6); t25.append(t[np.argmax(pl<-25e6)]*1e6); t90.append(t[np.argmax(pl<-90e6)]*1e6)
a.plot(N,fmin,'o-',color='k',lw=1.2,ms=4,label='focal minimum (left axis)')
a.set_xscale('log',base=2); a.set_xticks(N); a.set_xticklabels([str(n) for n in N]); a.set_xlabel('cells per diameter'); a.set_ylabel('focal tension [MPa]')
b=a.twinx(); b.spines['top'].set_visible(False)
b.plot(N,t25,'s--',color='0.45',ms=4,label=r'first $p_l<-25$ MPa'); b.plot(N,t90,'^--',color='0.45',ms=4,label=r'first $p_l<-90$ MPa'); b.set_ylabel(r'time [$\mu$s]')
h1,l1=a.get_legend_handles_labels(); h2,l2=b.get_legend_handles_labels(); a.legend(h1+h2,l1+l2,frameon=False,fontsize=6.5,loc='center right')
a.set_title('(a) pT mesh study, no cavitation',fontsize=8,loc='left')
# photograph frame i
from matplotlib.image import imread
im=imread(img); ax=fig.add_subplot(gs[0,2]); H,W=im.shape[:2]; ax.imshow(im); ax.axis('off'); ax.set_title('Field et al. (1989), frames i, j',fontsize=8,loc='left')
def load(d,lev,tf):
    fs,tt=F.plots(d); f=fs[int(np.argmin(abs(tt-tf)))]; ds=yt.load(f); g=ds.covering_grid(level=lev,left_edge=ds.domain_left_edge,dims=ds.domain_dimensions*2**lev)
    G=lambda n: g['boxlib',n].d[:,:,0].T; dx=(ds.domain_right_edge[0].d-ds.domain_left_edge[0].d)/g['boxlib','VF'].shape[0]
    x=(ds.domain_left_edge[0].d+(np.arange(g['boxlib','VF'].shape[0])+0.5)*dx)*1e3; y=((np.arange(g['boxlib','VF'].shape[1])+0.5)*dx)*1e3
    return G,x,y,[q[1] for q in ds.field_list],float(ds.current_time)
tf=8.72e-6
maps=[]
G,x,y,fl,t=load(f'{R}/pT_L4',4,tf); ax=fig.add_subplot(gs[1,0]); maps.append(ax); VF=G('VF'); P=np.where(G('PLMIN')<1e29,-G('PLMIN')/1e6,np.nan)
pc=ax.pcolormesh(x,y,P,vmin=0,vmax=70,cmap='magma_r',shading='auto',rasterized=True); ax.contour(x,y,VF,[0.5],colors='k',linewidths=0.5); ax.contour(x,y,np.nan_to_num(P),[26],colors=[KCT],linewidths=0.9)
cb=fig.colorbar(pc,ax=ax,orientation='horizontal',fraction=0.05,pad=0.18); cb.set_label(r'$-\min_t p_l$ up to frame i [MPa]',fontsize=7)
ax.set_title('(b) pT, 512 cells/D\n(blue: 26 MPa)',fontsize=7,loc='left')
for k,(d,lab,Lv) in enumerate([(f'KCT_L{Lm}','(c) KCT',Lm),(f'TNP_L{Lt}','(d) TNP',Lt)]):
    G,x,y,fl,t=load(f'{R}/{d}',int(Lv),tf); ax=fig.add_subplot(gs[1,1+k]); maps.append(ax); VF=G('VF'); Rl=G('RHOL'); Yv=G('Yv')
    al=Rl*G('Yl_bubVoid')/1000. if 'Yl_bubVoid' in fl else 0*VF
    from scipy.ndimage import binary_fill_holes
    xv=Yv*461.0/(Yv*461.0+(1-Yv)*287.2)                       # vapour mole fraction of the gas
    v=np.where(binary_fill_holes(VF>0.5),(1-VF)*xv+al*VF,np.nan); v[~(v>=1e-4)]=np.nan
    pc=ax.pcolormesh(x,y,v,norm=LogNorm(1e-4,1),cmap='viridis_r',shading='auto',rasterized=True); ax.contour(x,y,VF,[0.5],colors='k',linewidths=0.5)
    cb=fig.colorbar(pc,ax=ax,orientation='horizontal',fraction=0.05,pad=0.18); cb.set_label('vapour + dispersed void fraction',fontsize=7)
    ax.set_title(lab+f', {2**int(Lv)*32} cells/D\nframe i (8.72 $\\mu$s)',fontsize=7,loc='left')
for ax in maps:
    ax.set_aspect('equal'); ax.set_xlim(-5.5,5.5); ax.set_ylim(0,10.5); ax.set_xlabel('x [mm]',fontsize=7); ax.tick_params(labelsize=7)
maps[0].set_ylabel('y [mm]',fontsize=7)
fig.savefig(out,dpi=200); fig.savefig(out.replace('.pdf','.png'),dpi=130)
print('focal',fmin,'t25',t25,'t90',t90)
