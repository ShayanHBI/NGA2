import numpy as np
from net import step
M=['exp_old','exp_rate_gam','imp_old','imp_new_gam']
rng=np.random.default_rng(5); err={m:[] for m in M}
# 0,1 interfacial, 2,3 pure gas reservoirs, 4,5 pure liquid reservoirs (huge capacity); faces 0-1, 0-2, 1-3, 0-4, 1-5
F=np.array([(0,1),(0,2),(1,3),(0,4),(1,5)]); pure=np.array([0,0,1,1,1,1],bool)
for t in range(200):
    C=np.ones((6,2)); C[0]=[10**rng.uniform(0,1),1.]; C[1]=[C[0,0]*1.5,10**rng.uniform(.05,.6)]; C[2:]=1e13
    HI=np.where(pure,0,rng.uniform(.2,2,6)); HF=np.zeros((5,2)); HF[0,1]=rng.uniform(.05,.4); HF[1,1],HF[2,1]=rng.uniform(.2,2,2); HF[3,0],HF[4,0]=rng.uniform(.2,2,2)
    T=np.full((6,2),0.5); T[2]=1; T[3]=.6; T[4]=0; T[5]=.1
    # exact steady network
    A=np.zeros((4,4)); b=np.zeros(4); id=lambda i,k:2*i+k
    def link(i,j,h,Tj=None):
        A[i,i]+=h
        if Tj is None: A[j,j]+=h; A[i,j]-=h; A[j,i]-=h
        else: b[i]+=h*Tj
    link(1,3,HF[0,1]); link(0,1,HI[0]); link(2,3,HI[1]); link(1,0,HF[1,1],T[2,1]); link(3,0,HF[2,1],T[3,1]); link(0,0,HF[3,0],T[4,0]); link(2,0,HF[4,0],T[5,0])
    X=np.linalg.solve(A,b); Qe=HF[0,1]*(X[1]-X[3])
    for m in M:
        s=T.copy()
        for _ in range(300):
            s,Q,_=step(s,C,HI,HF,F,pure,m); s[2:]=T[2:]
        err[m].append((Q-abs(Qe))/abs(Qe) if abs(Qe)>1e-3 else 0)
for m in M: e=np.array(err[m]); print(f'{m}: relative error of the steady II heat: mean {e.mean():+.2e}, rms {np.sqrt((e**2).mean()):.2e}')
