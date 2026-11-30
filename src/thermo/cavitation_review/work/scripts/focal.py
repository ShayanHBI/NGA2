import sys, glob, numpy as np, yt
yt.set_log_level(50)
run=sys.argv[1]; out=sys.argv[2]
rows=[]
for p in sorted(glob.glob(run+'/plt.nga2.cell.*')):
    ds=yt.load(p); ad=ds.all_data()
    VF=ad['boxlib','VF'].d; PL=ad['boxlib','PL'].d
    x=ad['index','x'].d; y=ad['index','y'].d; dx=ad['index','dx'].d; dy=ad['index','dy'].d
    m=VF>=0.99
    if not m.any(): continue
    i=np.argmin(np.where(m,PL,np.inf))
    A=lambda th: np.sum((dx*dy)[m&(PL<th)])*1e6   # mm^2
    rows.append((float(ds.current_time),PL[i]/1e6,x[i]*1e3,y[i]*1e3,dx[i]*1e6,A(-2e6),A(-25e6),A(-100e6)))
np.savetxt(out,np.array(rows),header='t[s] PLmin[MPa] x[mm] y[mm] dx[um] A(<-2MPa)[mm2] A(<-25MPa) A(<-100MPa)',fmt='%.6e')
for r in rows: print('t=%6.3f us PLmin=%8.2f MPa at (%6.3f,%6.3f) mm dx=%5.1f um  A2=%7.3f A25=%7.4f A100=%7.5f'%(r[0]*1e6,*r[1:]))
