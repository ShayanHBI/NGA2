import yt, numpy as np, glob, sys
yt.set_log_level(50)
thr=[-0.5e6,-1e6,-2e6,-3e6]
for d,t0,t1 in [(a.split(':')[0],float(a.split(':')[1]),float(a.split(':')[2])) for a in sys.argv[1:]]:
    best=None
    for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*')):
        ds=yt.load(f); t=float(ds.current_time)
        if t<t0 or t>t1: continue
        ad=ds.all_data(); PL=ad['boxlib','PL'].v; VF=ad['boxlib','VF'].v; dx=ad['index','dx'].v; dy=ad['index','dy'].v; x=ad['index','x'].v
        m=(VF>0.5)&(x>0)
        A=[2*np.sum(dx[m]*dy[m]*(PL[m]<th))*1e6 for th in thr]   # mm^2, both halves
        print("%s t=%6.2f us  PLmin %7.2f bar  area below -0.5/-1/-2/-3 MPa: %s mm^2"%(d,t*1e6,PL[m].min()/1e5," ".join("%7.3f"%a for a in A)))
