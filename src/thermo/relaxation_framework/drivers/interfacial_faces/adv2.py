import numpy as np,sys
from net import step
rng=np.random.default_rng(int(sys.argv[1])); F=np.array([(0,1),(1,2),(0,3),(1,4),(2,5),(0,2)]); pure=np.array([0,0,0,1,1,1],bool); n=int(sys.argv[2]); r=dict(i=0,p=0,mi=0.,mp=0.)
for t in range(n):
    C=10**rng.uniform(-2,2,(6,2)); HI=np.where(pure,0,10**rng.uniform(-3,3,6)); HF=10**rng.uniform(-3,3,(6,2))*(rng.random((6,2))<.7); C[3:]=10**rng.uniform(0,4,(3,2)); T=np.where(rng.random((6,2))<.5,0.,1.)
    Tn,_,_=step(T,C,HI,HF,F,pure,'exp_rate_gam'); v=np.maximum(-Tn,Tn-1).max(1); a,b=v[:3].max(),v[3:].max()
    r['i']+=a>1e-6; r['p']+=b>1e-6; r['mi']=max(r['mi'],a); r['mp']=max(r['mp'],b)
print(n,r)
