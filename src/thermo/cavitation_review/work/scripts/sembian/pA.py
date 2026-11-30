import yt, numpy as np, glob, sys
yt.set_log_level(50)
As=[0.05,0.2,0.5,1.0,2.0]   # mm^2, both halves
for d,t0,t1 in [(a.split(':')[0],float(a.split(':')[1]),float(a.split(':')[2])) for a in sys.argv[1:]]:
    best=np.full(len(As),np.inf); tb=np.zeros(len(As))
    for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*')):
        ds=yt.load(f); t=float(ds.current_time)
        if t<t0 or t>t1: continue
        ad=ds.all_data(); PL=ad['boxlib','PL'].v; VF=ad['boxlib','VF'].v; a=2*(ad['index','dx'].v*ad['index','dy'].v)*1e6; x=ad['index','x'].v
        m=(VF>0.5)&(x>0); o=np.argsort(PL[m]); P=PL[m][o]; C=np.cumsum(a[m][o])
        for k,A in enumerate(As):
            pA=P[np.searchsorted(C,A)]
            if pA<best[k]: best[k]=pA; tb[k]=t
    print("%s  p_A [MPa] for A=%s mm^2: %s  (t=%s us)"%(d,As," ".join("%7.3f"%(b/1e6) for b in best)," ".join("%5.2f"%(t*1e6) for t in tb)))
