import numpy as np,sys
from net import step
M=['exp_old','exp_rate','exp_rate_gam','imp_old','imp_new','imp_new_gam']
rng=np.random.default_rng(int(sys.argv[1])); best={m:0. for m in M}; cnt={m:0 for m in M}; eq={m:0. for m in M}; arg={}
F=np.array([(0,1),(1,2),(0,3),(1,4),(2,5),(0,2)]); pure=np.array([0,0,0,1,1,1],bool)
n=int(sys.argv[2])
for t in range(n):
    C=10**rng.uniform(-2,2,(6,2)); HI=np.where(pure,0,10**rng.uniform(-3,3,6)); HF=10**rng.uniform(-3,3,(6,2))*(rng.random((6,2))<.7)
    C[3:]=10**rng.uniform(0,4,(3,2))
    T=np.where(rng.random((6,2))<.5,0.,1.)
    for m in M:
        Tn,_,_=step(T,C,HI,HF,F,pure,m); v=max(-Tn.min(),Tn.max()-1)
        cnt[m]+=v>1e-6
        if v>best[m]: best[m]=v; arg[m]=(C,HI,HF,T,Tn)
    # equal interfacial cells, uniform in the index: the same capacities, exchange, pure neighbours
    C2=C.copy(); C2[1:3]=C[0]; C2[4:]=C[3]; T2=T.copy(); T2[1:3]=T[0]; T2[4:]=T[3]; H2=HF.copy(); H2[[3,4]]=HF[2]; HI2=np.where(pure,0,HI[0])
    if t<n//3:
        for m in M:
            _,Q,_=step(T2,C2,HI2,H2,F,pure,m); eq[m]=max(eq[m],Q/max(C2[0].max(),1e-30))
print('states',n); 
for m in M: print(f'{m}: out of range in {cnt[m]} states, by at most {best[m]:.3g} of the start range; equal cells exchange at most {eq[m]:.2g} C')
