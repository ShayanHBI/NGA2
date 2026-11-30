import yt, numpy as np, glob, sys
from scipy.signal import fftconvolve
yt.set_log_level(50)
# min over time of the liquid pressure averaged over a disk of diameter ell (mirrored at y=0)
ells=[50e-6,100e-6,200e-6,400e-6]
for arg in sys.argv[1:]:
    d,t0,t1=arg.split(':'); t0=float(t0); t1=float(t1)
    best={e:(np.inf,0) for e in ells}; raw=(np.inf,0)
    for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*')):
        ds=yt.load(f); t=float(ds.current_time)
        if t<t0 or t>t1: continue
        lev=ds.index.max_level; dx=ds.index.get_smallest_dx().d
        le=np.array([2e-3,0.0,ds.domain_left_edge[2].d]); n=[int(9e-3/dx),int(2.5e-3/dx),1]
        g=ds.covering_grid(level=lev,left_edge=le,dims=n)
        P=g['boxlib','PL'].d[:,:,0]; VF=g['boxlib','VF'].d[:,:,0]
        P=np.where(VF>0.5,P,0.0); P=np.concatenate([P[:,::-1],P],axis=1)
        raw=min(raw,(P.min(),t))
        for e in ells:
            r=e/2/dx; k=int(np.ceil(r)); X,Y=np.meshgrid(np.arange(-k,k+1),np.arange(-k,k+1),indexing='ij')
            K=((X**2+Y**2)<=max(r,0.5)**2).astype(float); K/=K.sum()
            Pf=fftconvolve(P,K,mode='valid'); best[e]=min(best[e],(Pf.min(),t))
    print("%-9s dx=%5.1f um  raw %7.3f MPa | disk-avg min [MPa] D=%s um: %s"%(d,dx*1e6,raw[0]/1e6,[int(e*1e6) for e in ells]," ".join("%7.3f(%5.2f)"%(best[e][0]/1e6,best[e][1]*1e6) for e in ells)))
