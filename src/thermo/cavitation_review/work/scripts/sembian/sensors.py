import yt, numpy as np, glob, sys
yt.set_log_level(50)
# peak of the 5.54 mm disc-averaged pressure at Sembian sensors 2 (x=-6 mm) and 3 (x=+7 mm) on the axis, both half planes
S=[(-6e-3,'S2'),(7e-3,'S3')]; rs=2.77e-3
for d in sys.argv[1:]:
    best={s:(-1e30,0) for _,s in S}
    for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*')):
        ds=yt.load(f); t=float(ds.current_time)
        if t<15e-6 or t>35e-6: continue
        for xs,s in S:
            sp=ds.disk([xs,0,0],[0,0,1],rs,1.0); P=sp['boxlib','P'].v; a=sp['index','cell_volume'].v
            pm=np.sum(P*a)/np.sum(a)
            if pm>best[s][0]: best[s]=(pm,t)
    print("%-16s "%d+"  ".join("%s peak %.2f bar at %.2f us"%(s,best[s][0]/1e5,best[s][1]*1e6) for _,s in S))
