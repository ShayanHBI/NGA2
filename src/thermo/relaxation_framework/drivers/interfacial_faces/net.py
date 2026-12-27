# Fixed-volume network of cells with two phases: bounds, conservation, equal cells and time error of the II-face schemes
import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(1)
def grid(n):
    I=np.arange(n*n).reshape(n,n); f=[]
    for ax in (0,1):
        A=I.ravel(); B=np.roll(I,-1,ax).ravel(); f+=list(zip(A,B))
    return np.array(f)
def phi(A):  # exp(-A), int_0^1 exp(-As)ds, and int_0^1 (that up to t) dt for 2x2 via augmented exponential
    Z=np.zeros((6,6)); Z[:2,:2]=-A; Z[:2,2:4]=np.eye(2); Z[2:4,4:6]=np.eye(2)
    E=expm(Z); return E[:2,:2],E[:2,2:4],E[:2,4:6]
def step(T,C,HI,HF,F,pure,meth,capmode='beta'):
    # T,C (n,2), HI (n), HF (nf,2) uncapped conductances*dt; pure cells only in the gas phase (C_l=0) handled by roles
    n=len(T); own={}; IP=[[[],[]] for _ in range(n)]; ow=[[[],[]] for _ in range(n)]; rec=[[[],[]] for _ in range(n)]
    dE=np.zeros((n,2)); H=HF.copy()
    for f,(a,b) in enumerate(F):
        for k in (0,1):
            if H[f,k]<=0 or C[a,k]<=0 or C[b,k]<=0: H[f,k]=0; continue
            if pure[a] and pure[b]: H[f,k]=0; continue
            if pure[a] or pure[b]:
                i,j=(b,a) if pure[a] else (a,b)
                H[f,k]=min(H[f,k],C[j,k]/4); IP[i][k].append((f,j))
            else:
                o,r=(a,b) if C[a,k]<=C[b,k] else (b,a)
                ow[o][k].append((f,r)); rec[r][k].append((f,o))
    cells=[i for i in range(n) if not pure[i]]
    def mat(i,h):
        c=C[i]; return np.array([[(h[0]+HI[i])/c[0],-HI[i]/c[0]],[-HI[i]/c[1],(h[1]+HI[i])/c[1]]])
    # caps
    fac=np.ones((n,2))
    for i in cells:
        h=[sum(H[f,k] for f,_ in ow[i][k])+sum(H[f,k] for f,_ in IP[i][k]) for k in (0,1)]
        be=np.diag(expm(-mat(i,h)))
        if meth.endswith('gam'):
            hp=[sum(H[f,k] for f,_ in IP[i][k]) for k in (0,1)]; D=np.diag([sum(H[f,k] for f,_ in ow[i][k]) for k in (0,1)])
            X=phi(mat(i,hp))[1]/C[i][None,:]; be=np.ones(2)/np.linalg.det(np.eye(2)+X@D)
        for k in (0,1):
            s=sum(H[f,k] for f,_ in rec[i][k])
            if s>0: fac[i,k]=min(1,max(be[k],0)*C[i,k]/s)
    for i in cells:
        for k in (0,1):
            for f,_ in rec[i][k]: H[f,k]*=fac[i,k]
    imp=meth.startswith('imp')
    def solve(i,h,q,T0):  # dT/dt=-A T+q/C : end and mean
        A=mat(i,h); r=q/C[i]
        if imp:
            Te=np.linalg.solve(np.eye(2)+A,T0+r); return Te,Te
        E,P1,P2=phi(A); return E@T0+P1@r,P1@T0+P2@r
    new=meth.split('_')[1]!='old'
    Tc=T.copy(); hip=np.zeros((n,2)); qip=np.zeros((n,2)); Tm=np.zeros((n,2)); TeA=np.zeros((n,2)); TII=np.zeros((n,2)); mc=np.zeros((n,2)); ec=np.zeros((n,2))
    for i in cells:
        for k in (0,1):
            hip[i,k]=sum(H[f,k] for f,_ in IP[i][k]); qip[i,k]=sum(H[f,k]*T[j,k] for f,j in IP[i][k])
        ec[i],mc[i]=solve(i,hip[i],qip[i],T[i])
    if new: Tc[cells]=(mc if meth.endswith('mean') else ec)[cells]
    for i in cells:
        hI=np.array([sum(H[f,k] for f,_ in ow[i][k]) for k in (0,1)])
        if new and not imp and '_rate' in meth:
            # constant II heat, rate from the end temperature
            _,P1,P2=phi(mat(i,hip[i])); X=P1/C[i][None,:]; X2=P2/C[i][None,:]
            gg=np.array([sum(H[f,k]*(Tc[j,k]-Tc[i,k]) for f,j in ow[i][k]) for k in (0,1)])
            q=np.linalg.solve(np.eye(2)+np.diag(hI)@X,gg)
            TeA[i]=ec[i]+X@q; Tm[i]=mc[i]+X2@q; TII[i]=TeA[i]
        elif imp or not new:
            q=qip[i]+np.array([sum(H[f,k]*Tc[j,k] for f,j in ow[i][k]) for k in (0,1)])
            TeA[i],Tm[i]=solve(i,hip[i]+hI,q,T[i]); TII[i]=Tm[i]
        else:
            q=np.array([sum(H[f,k]*(Tc[j,k]-Tc[i,k]) for f,j in ow[i][k]) for k in (0,1)])
            te,tm=solve(i,hip[i]+hI,q,np.zeros(2))
            TeA[i]=ec[i]+te; Tm[i]=mc[i]+tm; TII[i]=Tc[i]+tm
    Tn=T.copy()
    for i in cells: Tn[i]=TeA[i]
    QII=0; 
    for i in cells:
        for k in (0,1):
            for f,j in IP[i][k]: Tn[j,k]+=H[f,k]*(Tm[i,k]-T[j,k])/C[j,k]
            for f,o in rec[i][k]:
                q=H[f,k]*(TII[o,k]-Tc[i,k]); QII+=abs(q); Tn[i,k]+=q/C[i,k]
    return Tn,QII,H
def full(T,C,HI,HF,F,pure,t):  # exact exponential of the uncapped network without pure-pure faces, neighbours free
    n=len(T); A=np.zeros((2*n,2*n))
    for i in range(n):
        if pure[i]: continue
        a,b=2*i,2*i+1
        A[a,a]+=HI[i];A[a,b]-=HI[i];A[b,b]+=HI[i];A[b,a]-=HI[i]
    for f,(p,q) in enumerate(F):
        for k in (0,1):
            if HF[f,k]>0 and C[p,k]>0 and C[q,k]>0 and not(pure[p] and pure[q]):
                a,b=2*p+k,2*q+k; h=HF[f,k]; A[a,a]+=h;A[a,b]-=h;A[b,b]+=h;A[b,a]-=h
    Cv=C.ravel(); T1=T.ravel().copy(); m=Cv>0; M=A[np.ix_(m,m)]/Cv[m][:,None]
    T1[m]=expm(-M*t)@T1[m]; return T1.reshape(-1,2)
def build(n,D,stiff,seed):
    rng=np.random.default_rng(seed); F=grid(n); N=n*n
    a=rng.uniform(0,1,N); a=np.where(rng.random(N)<0.25,0,np.where(rng.random(N)<0.33,1,np.clip(a,1e-3,1-1e-3)))
    pure=(a==0)|(a==1)
    C=np.stack([a*3000.,(1-a)*1.],1)
    HI=np.where(pure,0,stiff*rng.uniform(.1,1,N)*1.)
    HF=np.zeros((len(F),2))
    for f,(p,q) in enumerate(F):
        w=min(a[p],a[q]); HF[f]=[D*0.03*3000*w*rng.uniform(.3,1),D*min(1-a[p],1-a[q])*rng.uniform(.3,1)]
    T=rng.uniform(300,350,(N,2)); hi=rng.random((N,2)); T=np.where(hi<.3,300.,np.where(hi>.7,350.,T))
    return T,C,HI,HF,F,pure
def rangeviol(T,Tn,C,F,pure,n):
    I=np.arange(n*n).reshape(n,n); lo=np.where(C>0,T,np.inf).min(1).reshape(n,n); hi=np.where(C>0,T,-np.inf).max(1).reshape(n,n)
    for _ in range(3):
        lo=np.min([lo]+[np.roll(lo,s,a) for s in(1,-1) for a in(0,1)],0); hi=np.max([hi]+[np.roll(hi,s,a) for s in(1,-1) for a in(0,1)],0)
    v=np.maximum(np.where(C>0,lo.ravel()[:,None]-Tn,0),np.where(C>0,Tn-hi.ravel()[:,None],0)).max(1); return v
if __name__=='__main__':
    M=['exp_old','exp_rate','exp_rate_gam','imp_old','imp_new','imp_new_gam']
    print('bounds: cells out of range (>1e-8 K) / max violation K, range of start values 50 K; energy residual')
    for D in (0.3,10,1e4):
        for st in (0.3,30,1e6):
            out={m:[0,0.,0.,0.] for m in M}
            for sd in range(6):
                n=12; T,C,HI,HF,F,p=build(n,D,st,sd)
                for m in M:
                    Tn,Q,_=step(T,C,HI,HF,F,p,m); v=rangeviol(T,Tn,C,F,p,n)
                    out[m][0]+=(v>1e-8).sum(); out[m][1]=max(out[m][1],v.max()); out[m][2]=max(out[m][2],abs((C*(Tn-T)).sum())/abs(C*T).sum()); out[m][3]+=Q
            print(f'D {D:g} HI {st:g} |',' | '.join(f'{m} {out[m][0]} {out[m][1]:.2g} {out[m][2]:.0e} Q {out[m][3]:.3g}' for m in M))
    print('time error against the exact network (rms C-weighted gas), smooth start, one unit of time in N steps')
    for st in (1.,1e3):
        T,C,HI,HF,F,p=build(6,1.0,st,3); Te=full(T,C,HI,HF,F,p,1.0)
        for N in (1,4,16,64):
            s=[]
            for m in M:
                t=T.copy()
                for _ in range(N): t,_,_=step(t,C,HI/N,HF/N,F,p,m)
                s.append(np.sqrt((C[:,1]*(t-Te)[:,1]**2).sum()/C[:,1].sum()))
            print(f'HI {st:g} N {N}: ',' '.join(f'{m} {e:.4f}' for m,e in zip(M,s)))
