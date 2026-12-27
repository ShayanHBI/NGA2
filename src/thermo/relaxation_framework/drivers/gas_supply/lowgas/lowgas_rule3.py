"""Rule 3: a cell with the end value gives it to ALL its outflow faces (r=1). Bounded face law g with g(0)=0, g(y_s)=y_s. Networks of lowgas_rule2.py. python lowgas_rule3.py (seconds)"""
import numpy as np, lowgas_rule2 as L
from multiprocessing import Pool
def one(seed):
    rng=np.random.default_rng(seed); kind=["divfree","open","dag","chain","loops"][seed%5]
    while True:
        m0,m1,M=L.network(kind,rng)
        if m1.min()>=0: break
    N=L.N; y0=rng.random(N); ys=rng.random(N); p=10**rng.uniform(-1,1,(N,N)); near=rng.random((N,N))<.2; p[near]=30.   # faces close to the plane: r -> 0
    lay=(y0<ys); Y=y0[:,None]; S=ys[:,None]; g=np.where(lay[:,None],S*(Y/S)**p,Y); r=g/Y; hat=np.where(lay[:,None],(S-g)/np.maximum(S-Y,1e-300),1.)
    full=m1>0; mm=np.minimum(m0,m1); out={}
    for rule in (2,3):
        if rule==2: low=(M*np.maximum(1,r)).sum(1)>mm; R=r
        else: low=(M*np.maximum(np.maximum(1,r),hat)).sum(1)>mm; R=np.where(low[:,None],1.,r)
        G=M*R; idx=np.where(low)[0]; yb=y0.copy()
        if len(idx):       # direct solution of the chain
            A=np.diag(m1[idx]+G[idx].sum(1))-G[np.ix_(idx,idx)].T; hi=~low; b=m0[idx]*y0[idx]+y0[hi]@G[np.ix_(hi,idx)]
            iso=(m1[idx]+G[idx].sum(1))==0; A[iso,iso]=1.; 
            try: yb[idx]=np.linalg.solve(A,b)
            except np.linalg.LinAlgError: return None
        # values after 1, 2, 3 passes and converged
        res=[]
        for K in (1,2,3,None):
            v=yb.copy()
            if K:
                v[idx]=0.
                for _ in range(K): v=np.where(low,(m0*y0+v@G)/np.where(low,np.maximum(m1+G.sum(1),1e-300),1.),y0)
            C=m0*y0+v@G-G.sum(1)*v; y1=np.where(low&full&(K is None),v,np.where(full,C/np.where(full,m1,1.),0.)); ref=np.abs(C-m1*v)[low].max(initial=0.) if K is None else 0.
            res.append((y1[full].min(),y1[full].max(),abs(C.sum()-(m0*y0).sum())/(m0*y0).sum(),v.max(),ref))
        out[rule]=(res,int(low.sum()),max(y0.max(),ys.max()))
    return kind,out
if __name__=="__main__":
    with Pool(6) as P: Rr=P.map(one,range(10000),chunksize=100)
    print("singular (closed loop without gas) left out:",sum(x is None for x in Rr)); Rr=[x for x in Rr if x]
    for rule in (2,3):
        for j,K in enumerate(("1 pass","2 passes","3 passes","converged")):
            q=[x[1][rule] for x in Rr]; print("rule %d %-9s min %.1e  max y1/largest value %.4g  donor max %.4g  networks above it %d  conservation %.0e  |content-m1*yb| %.0e  end-value cells %.0f %%"%(rule,K,min(x[0][j][0] for x in q),max(x[0][j][1]/x[2] for x in q),max(x[0][j][3]/x[2] for x in q),sum(x[0][j][1]>x[2]*(1+1e-6) for x in q),max(x[0][j][2] for x in q),max(x[0][j][4] for x in q),100*np.mean([x[1] for x in q])/L.N))
