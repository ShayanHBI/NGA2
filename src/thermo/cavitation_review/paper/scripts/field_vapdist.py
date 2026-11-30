# Distance of predicted vapour/void from the drop surface (VF=0.5) at the Field frames: is it under the refraction ring?
import sys, numpy as np, yt
from scipy.ndimage import distance_transform_edt
sys.path.insert(0,__file__.rsplit('/',1)[0]); import field_pmin as F
yt.set_log_level(50)
d=sys.argv[1]; lev=int(sys.argv[2]); fs,tt=F.plots(d)
for tf in (8.72e-6,9.72e-6):
    f=fs[int(np.argmin(abs(tt-tf)))]; ds=yt.load(f); g=ds.covering_grid(level=lev,left_edge=ds.domain_left_edge,dims=ds.domain_dimensions*2**lev)
    G=lambda n: g['boxlib',n].d[:,:,0].T
    VF=G('VF'); R=G('RHOL'); Yv=G('Yv'); fl=[q[1] for q in ds.field_list]
    dx=(ds.domain_right_edge[0].d-ds.domain_left_edge[0].d)/VF.shape[1]
    al=R*G('Yl_bubVoid')/1000. if 'Yl_bubVoid' in fl else 0*VF
    inside=VF>0.5; vap=np.where(inside&(Yv>0.5),1-VF,0)+al*inside
    dist=distance_transform_edt(inside)*dx          # distance to the nearest outside (gas) cell
    out=f'{d} t={float(ds.current_time)*1e6:.2f}us:'
    for th in (1e-3,1e-2):
        m=vap>th
        if m.any():
            h=[(dist[m]<b*1e-3).mean() for b in (0.5,1.0,1.5)]
            out+=f' vap>{th:g}: area {m.sum()*dx*dx*1e6:.2f}mm2, frac within 0.5/1/1.5 mm of surface {h[0]:.2f}/{h[1]:.2f}/{h[2]:.2f}, max depth {dist[m].max()*1e3:.2f}mm;'
    print(out)
