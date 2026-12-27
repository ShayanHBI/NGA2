# receding sphere, one plane per unit cell, radial normals; dV=-A(d)*u*dt with A at the start of the step
import numpy as np
def VA(n,al):
    # volume and area of {x in [0,1]^3: m.x<=al}, m=|n| unit
    m=np.maximum(np.abs(n),1e-4); m/=np.linalg.norm(m,axis=1)[:,None]
    V=np.zeros(len(al)); A=np.zeros(len(al)); m0,m1,m2=m[:,0],m[:,1],m[:,2]
    for c in range(8):
        e=(c&1,(c>>1)&1,c>>2); s=(-1)**sum(e); t=np.maximum(al-(m0*e[0]+m1*e[1]+m2*e[2]),0); t2=t*t
        V+=s*t2*t; A+=s*3*t2
    P=6*m0*m1*m2; full=al>=m0+m1+m2
    V=V/P; A=A/P; V[full]=1; A[full]=0; return np.clip(V,0,1),np.maximum(A,0),m
def inv(n,V):
    m=np.maximum(np.abs(n),1e-4); m/=np.linalg.norm(m,axis=1)[:,None]
    lo=np.zeros(len(V)); hi=m.sum(1)
    for _ in range(45):
        x=.5*(lo+hi); v,_,_=VA(n,x); up=v<V; lo=np.where(up,x,lo); hi=np.where(up,hi,x)
    return .5*(lo+hi)
def run(R0,D,nst,mode,delay,g=1.6e-8,out=()):
    N=int(R0)+2; I=np.stack(np.meshgrid(*[np.arange(N)]*3,indexing='ij'),-1).reshape(-1,3).astype(float)
    rmin=np.linalg.norm(I,axis=1); rmax=np.linalg.norm(I+1,axis=1)
    k=(rmin<R0+.5)&(rmax>R0-D*nst-1.5); I=I[k]; rmax=rmax[k]
    n=(I+.5)/np.linalg.norm(I+.5,axis=1)[:,None]
    m=VA(n,np.zeros(len(I)))[2]; base=(m*I).sum(1); top=base+m.sum(1)
    V,_,_=VA(n,np.clip(R0-base,0,None)); deep=(R0-D*nst-1.5)
    res=[]
    Vin=lambda V: V.sum()
    exact0=np.pi/6*R0**3-V.sum()
    for s in range(nst+1):
        mix=(V>1e-12)&(V<1-1e-12)
        al=np.zeros(len(V)); al[mix]=inv(n[mix],V[mix]); A=np.zeros(len(V)); A[mix]=VA(n[mix],al[mix])[1]
        R=((V.sum()+exact0)*6/np.pi)**(1/3)
        if s in out: res.append('%.3f'%(A.sum()/(np.pi/2*R*R)))
        if mode=='explicit': V=np.where(mix,np.maximum(V-A*D,0),V)
        else:
            V2=VA(n,np.clip(al-D,0,None))[0]; V=np.where(mix,V2,V)
        # opening when the volume-radius sphere has passed the far corner by `delay`
        op=(V>=1-1e-12)&(top-(R0-D*(s+1))>delay); V=np.where(op,1-g,V)
    return res
out=(0,5,10,20,30,40)
if __name__=='__main__':
    print('steps',out,'retreat 0.018 dx per step')
    for lab,a in [('moving area, on time ',('exact',0.)),('moving area, late .18 ',('exact',.18)),('start area, on time ',('explicit',0.)),('start area, late .18 ',('explicit',.18))]:
        print(lab,run(35.1,.018,40,*a,out=out))
    print('start area, on time, half dt',run(35.1,.009,80,'explicit',0.,out=[2*o for o in out]))
    print('start area, on time, dt/8',run(35.1,.00225,320,'explicit',0.,out=[8*o for o in out]))
