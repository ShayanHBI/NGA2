import numpy as np,sys
from ana0 import load
a=load(sys.argv[1]); e=1e-12
for l,h in [(3,6),(16,20)]:
    b=a[(a[:,0]>=l)&(a[:,0]<=h)&(a[:,9]>e)&(a[:,9]<1-e)&(a[:,13]>0)]; dx=b[0,3]; o='steps %d-%d heat+mass volume / (start area*dt) in 1e-3 dx:'%(l,h)
    for lo,hi in [(1e-4,.02),(.02,.2),(.2,.5),(.5,.8),(.8,.98),(.98,.999),(.999,.9999),(.9999,1-1e-6)]:
        s=(b[:,9]>=lo)&(b[:,9]<hi); o+=' [%.6g] %.1f'%(lo,1e3*(b[s,11]-b[s,10]).sum()/(b[s,13]*dx).sum())
    print(o)
