import numpy as np, sys
sys.path.insert(0,'/Users/shayanhbi/Repositories/NGA2/examples/sembian_column_stag')
from blast1d import blast, p0
pHP=float(sys.argv[1]); out=[]
def stop(t,x,r,u,p,xf):
    if xf>0.17:
        m=(x>xf-1e-3)&(x<=xf+2e-5); out.append((t,xf-0.2,p[m].max()))
    return xf>0.195
blast(pHP,0.21,10e-6,stop); o=np.array(out); np.savetxt(sys.argv[2],o,header='t[s] xfront[m, case frame] peak p within 1 mm behind front [Pa]')
for xq in [-0.03,-0.02,-0.017,-0.012,-0.011,-0.008]:
    j=np.argmin(abs(o[:,1]-xq)); print("front x=%6.1f mm  t=%.3e  peak %.4f bar"%(xq*1e3,o[j,0],o[j,2]/1e5))
