import numpy as np, sys
for d in sys.argv[1:]:
    a=np.loadtxt(d+'/monitor/column',skiprows=2)
    t,P,x,y=a[:,1],a[:,2],a[:,3],a[:,4]
    i=np.argmin(P)
    # focal region: near the axis, inner half of the column
    foc=(abs(y)<3e-3)&(x>0)&(x<1.05e-2-1e-3)
    j=np.argmin(np.where(foc,P,np.inf))
    k=np.nonzero(P<0)[0]
    print("%-10s global min %8.3f bar at t=%6.2f us (x,y)=(%6.2f,%5.2f) mm | focal-region min %8.3f bar at t=%6.2f us (x,y)=(%5.2f,%5.2f) | first P<0 t=%s"%(d,P[i]/1e5,t[i]*1e6,x[i]*1e3,y[i]*1e3,P[j]/1e5,t[j]*1e6,x[j]*1e3,y[j]*1e3,("%.2f us at (%.2f,%.2f)"%(t[k[0]]*1e6,x[k[0]]*1e3,y[k[0]]*1e3)) if len(k) else '-'))
