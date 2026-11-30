import sys, glob, numpy as np, yt
yt.set_log_level(50)
run=sys.argv[1]
for p in sorted(glob.glob(run+'/plt.nga2.cell.*')):
    ds=yt.load(p); ad=ds.all_data()
    VF=ad['boxlib','VF'].d; Yv=ad['boxlib','Yv'].d
    x=ad['index','x'].d*1e3; y=ad['index','y'].d*1e3; A=(ad['index','dx'].d*ad['index','dy'].d)*1e6
    # vapor-bearing cells: gas present, gas mostly vapor
    m=(VF<0.999)&(Yv>0.5)&(y>0.2)
    Av=np.sum((A*(1-VF))[m])
    if Av>0:
        w=(A*(1-VF))[m]; xc=np.sum(w*x[m])/Av; yc=np.sum(w*y[m])/Av
        ax=np.sum(w[np.abs(x[m])<1.0])/Av
        print('t=%6.3f us vapor area=%8.4f mm2 centroid=(%6.2f,%5.2f) mm  |x|<1mm frac=%4.2f  y-range=[%4.2f,%4.2f] x-range=[%5.2f,%5.2f]'%(float(ds.current_time)*1e6,Av,xc,yc,ax,y[m].min(),y[m].max(),x[m].min(),x[m].max()))
    else:
        print('t=%6.3f us no vapor'%(float(ds.current_time)*1e6))
