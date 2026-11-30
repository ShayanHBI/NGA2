import yt, numpy as np, glob, sys
yt.set_log_level(50)
# time-min liquid pressure field over the focal window, then integrals of (|p|/p0)^m over tension regions
ms=[1,2,3,4,6]; p0=1e6
for arg in sys.argv[1:]:
    d,t0,t1=arg.split(':'); t0=float(t0); t1=float(t1)
    Pmin=None
    for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*')):
        ds=yt.load(f); t=float(ds.current_time)
        if t<t0 or t>t1: continue
        lev=ds.index.max_level; dx=ds.index.get_smallest_dx().d
        le=[-11.5e-3,0.0,ds.domain_left_edge[2].d]; n=[int(23e-3/dx),int(11.5e-3/dx),1]
        g=ds.covering_grid(level=lev,left_edge=le,dims=n)
        P=np.where(g['boxlib','VF'].d[:,:,0]>0.5,g['boxlib','PL'].d[:,:,0],0.0)
        Pmin=P if Pmin is None else np.minimum(Pmin,P)
    T=np.clip(-Pmin,0,None)/p0; A=2*dx*dx*1e6   # mm^2 per cell, both halves
    out=["max %.2f"%T.max()]+["m=%d: %.4g"%(m,np.sum(T**m)*A) for m in ms]+["A(>0.5MPa) %.2f mm2"%(np.sum(T>0.5)*A),"A(>1MPa) %.3f"%(np.sum(T>1)*A),"A(>2MPa) %.3f"%(np.sum(T>2)*A)]
    print("%-10s dx=%5.1fum  "%(d,dx*1e6)+"  ".join(out))
