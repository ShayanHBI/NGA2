# Vapour / dispersed void inside the drop at Field frames (KCT: VF; TNP: VF + dispersed void, bubble count and R32)
import sys, glob, numpy as np, yt
sys.path.insert(0,__file__.rsplit('/',1)[0]); import field_pmin as F
yt.set_log_level(50)
d=sys.argv[1]; lev=int(sys.argv[2]); fs,tt=F.plots(d)
for tf in [float(x)*1e-6 for x in (sys.argv[3:] or ['6.72','7.72','8.72','9.72'])]:
    f=fs[int(np.argmin(abs(tt-tf)))]; ds=yt.load(f); g=ds.covering_grid(level=lev,left_edge=ds.domain_left_edge,dims=ds.domain_dimensions*2**lev)
    G=lambda n: g['boxlib',n].d[:,:,0].T
    VF=G('VF'); R=G('RHOL'); Yv=G('Yv'); PL=G('PL')
    dx=(ds.domain_right_edge[0].d-ds.domain_left_edge[0].d)/VF.shape[1]; x=ds.domain_left_edge[0].d+(np.arange(VF.shape[1])+0.5)*dx; y=(np.arange(VF.shape[0])+0.5)*dx
    X,Y=np.meshgrid(x,y)
    fl=[q[1] for q in ds.field_list]
    al=np.zeros_like(VF); n0=np.zeros_like(VF); r32=np.zeros_like(VF)
    if 'Yl_bubVoid' in fl:
        al=R*G('Yl_bubVoid')/1000.; n0=G('Yl_nagM0')*R/1e-20; M2=G('Yl_nagM2'); r32=np.where(M2>0,1e-4*G('Yl_nagM3')/np.maximum(M2,1e-300),0)
    inside=(VF>0.5)                                # bulk of the drop
    vap=np.where(inside&(Yv>0.5),1-VF,0)+al*inside # resolved vapour plus dispersed void
    out=f'{d} t={float(ds.current_time)*1e6:.2f}us min PL(bulk)={PL[inside].min()/1e6:.1f}MPa |'
    for th in (1e-4,1e-3,1e-2,0.1):
        m=vap>th
        out+=f' a>{th:g}: {m.sum()*dx*dx*1e6:.2f}mm2'+(f' y[{Y[m].min()*1e3:.1f},{Y[m].max()*1e3:.1f}]' if m.any() else '')
    m=vap>1e-3
    if m.any() and n0.max()>0: out+=f' | max n {n0[m].max():.1e} /m3, R32 {r32[m].max()*1e6:.1f} um, max void {al.max():.3f}'
    print(out)
