import numpy as np,sys
from ana0 import load
d=sys.argv[1]; a=load(d); N=int(a[:,0].max())
bins=[(1e-12,.02),(.02,.2),(.2,.8),(.8,.98),(.98,1-1e-12)]
print('displacement per step in 1e-3 dx, area weighted; per VF(after transport) bin: transport | relax1 | heat+mass | relax2 ; dR/dx actual')
Rn={int(n):a[a[:,0]==n][0,4] for n in np.unique(a[:,0])}
for lo_n,hi_n in [(1,3),(4,6),(9,11),(14,16),(19,21),(29,31),(38,40)]:
    s=(a[:,0]>=lo_n)&(a[:,0]<=hi_n); b=a[s]; dx=b[0,3]
    if lo_n>1: act=(Rn[hi_n]-Rn[lo_n-1])/dx/(hi_n-lo_n+1)*1e3
    else: act=(Rn[3]-Rn[1])/dx/2*1e3
    A=b[:,13]*dx; o='%2d-%2d dR %.2f'%(lo_n,hi_n,act)
    dT=b[:,9]-b[:,8]; d1=b[:,10]-b[:,9]; dH=b[:,11]-b[:,10]; d2=b[:,12]-b[:,11]
    for l,h in bins:
        m=(b[:,9]>=l)&(b[:,9]<=h); W=A[m].sum()/1e3
        o+=' | %6.2f %5.2f %6.2f %5.2f'%tuple(x[m].sum()/W for x in (dT,d1,dH,d2))
    m=(b[:,13]>=0); W=A.sum()/1e3
    o+=' || all %6.2f %5.2f %6.2f %5.2f'%tuple(x.sum()/W for x in (dT,d1,dH,d2))
    print(o)
# openings: pure liquid at start of step, mixed at end; stage
eps=1e-12
pure=a[:,8]>1-eps
print('opened by transport',(pure&(a[:,9]<=1-eps)).sum(),'by relax1',(pure&(a[:,9]>1-eps)&(a[:,10]<=1-eps)).sum(),'by heat',(pure&(a[:,10]>1-eps)&(a[:,11]<=1-eps)).sum(),'by relax2',(pure&(a[:,11]>1-eps)&(a[:,12]<=1-eps)).sum())
clo=(a[:,8]<=1-eps)&(a[:,8]>.5)
print('closed to pure liquid by transport',(clo&(a[:,9]>1-eps)).sum(),'by relax/heat',(clo&(a[:,9]<=1-eps)&(a[:,12]>1-eps)).sum())
op=pure&(a[:,9]<=1-eps)&(a[:,0]>5)
g=1-a[op,9]; print('gas fraction at opening, percentiles 5 25 50 75 95',np.percentile(g,[5,25,50,75,95]))
R=a[op,4]/a[op,3]; rmax=np.sqrt(((a[op][:,5:8]+1)**2).sum(1)); print('depth of the far corner beyond the sphere at opening (dx)',np.percentile(rmax-R,[5,25,50,75,95]))
