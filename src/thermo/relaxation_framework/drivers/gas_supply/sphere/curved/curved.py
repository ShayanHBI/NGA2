"""Curved layer profile (SPEC_curved.md). python curved.py"""
import sphere as S, numpy as np, time, pickle, sys
from types import SimpleNamespace
from multiprocessing import Pool
m,bval=S.m,S.bval
XT=np.linspace(0,8,80001); TT=m.Th(XT); Th=lambda x: np.interp(x,XT,TT)
gx,gw=np.polynomial.legendre.leggauss(4); g8,w8=np.polynomial.legendre.leggauss(8)
PX,PY=np.meshgrid(gx/2,gx/2,indexing="ij"); PO=np.stack([PX.ravel(),PY.ravel()],1); PW=np.outer(gw,gw).ravel()/4
def zeta(G,x):                      # x (...,2) -> zeta of the distance to the sphere
    e=np.maximum(np.hypot(x[...,0]-G.xs,x[...,1])-G.Rs,0.); return e/(1+e/G.Rs)
def slab(G,dg): e=dg[:,None]*(1+g8); return e/(1+e/G.Rs), np.broadcast_to(w8/2,e.shape)
def mean(z,w,q): return (Th(z*q[:,None])*w).sum(1)/q         # mean of Theta
def cellpts(G,L,c):                 # zeta points and weights of the cells
    z=zeta(G,G.xc[c][:,None,:]+PO[None]); w=np.broadcast_to(PW,z.shape).copy(); w=np.where(z>0,w,0.); w/=np.maximum(w.sum(1),1e-300)[:,None]
    zz=np.zeros((len(c),16)); ww=np.zeros((len(c),16)); zz[:],ww[:]=z,w; i=G.inter[c]
    if i.any():
        a,b=slab(G,np.maximum(L.hU[c[i]],1e-12)); zz[i]=0; ww[i]=0; zz[np.ix_(np.where(i)[0],range(8))]=a; ww[np.ix_(np.where(i)[0],range(8))]=b
    return zz,ww
def deff(G,q):
    out=np.ones(G.nc); c=np.where(G.inter)[0]; z,w=slab(G,np.maximum(G.dg[c],1e-12)); out[c]=mean(z,w,np.maximum(q[c],1e-6)); return out
class Layer(S.Layer):
    def attach(B,E):
        S.Layer.attach(B,E); G=B.G; c=B.c; B.zu,B.wu=cellpts(G,B,c)
        x=B.xI[c][:,:2]+B.es[:,None]*B.n[c][:,:2]; B.zs=zeta(G,x[:,None,:]+PO[None]); B.ws=np.broadcast_to(PW,B.zs.shape)
        f=E.f; p=(np.arange(12)+.5)/12-.5; t=np.where((G.d[f]==0)[:,None],[0.,1.],[1.,0.]); X=G.f3[f][:,None,:2]+p[None,:,None]*t[:,None,:]
        B.zf=zeta(G,X); B.ef=B.zf/(1-B.zf/G.Rs); return B
    def ratio(B,th,U,ths=None):
        G=B.G; c=B.c; ys=np.bincount(B.wr,B.wv*(th if ths is None else ths)[B.wc],minlength=len(c)); y=th[c]; lay=(y*ys>0)&(abs(y)<abs(ys)); W=np.where(lay,y/np.where(ys==0,1,ys),2.)
        f=lambda q: mean(B.zu,B.wu,q)/mean(B.zs,B.ws,q); a=np.full(len(c),np.log(1e-4)); b=np.full(len(c),np.log(100.)); lin=W<=f(np.exp(a))
        for _ in range(40):
            h=.5*(a+b); lo=f(np.exp(h))<W; a=np.where(lo,h,a); b=np.where(lo,b,h)
        q=np.where(lin,1e-4,np.exp(.5*(a+b))); Mu=mean(B.zu,B.wu,q)*q
        r=np.ones(len(U)); hat=np.ones(len(U)); k=B.pos[U]; w=np.where(k>=0)[0]; w=w[lay[k[w]]]; k=k[w]
        p=Th(B.ef[w]*np.maximum(B.qu[U[w]],1e-8)[:,None])*(B.zf[w]>0); d=p.sum(1); r[w]=np.where(d>0,(p*Th(B.zf[w]*q[k][:,None])).sum(1)/np.where(d>0,d,1),0.)/Mu[k]
        hat[w]=(1-W[k]*r[w])/(1-W[k]); return r,hat
def cond(G,E,L,S0,q):
    f=E.f; Gc=E.Gc.copy(); k=np.where(S0&L.has[E.a]&L.has[E.b])[0]; a,b=E.a[k],E.b[k]; qf=2/(1/np.maximum(q[a],1e-6)+1/np.maximum(q[b],1e-6)); A,B=G.A_[f[k]],G.B_[f[k]]
    X=.5*(A+B)[:,None,:]+.5*(B-A)[:,None,:]*g8[None,:,None]; d=G.d[f[k]]; r=np.hypot(X[...,0]-G.xs,X[...,1]); z=zeta(G,X); er=np.where((d==0)[:,None],X[...,0]-G.xs,X[...,1])/r
    wt=w8/2*X[...,1]; wt=wt/wt.sum(1)[:,None]; num=(np.exp(-m.C*(np.minimum(z*qf[:,None],10))**3)*(G.Rs/r)**2*er*wt).sum(1)
    dT=mean(*cellpts(G,L,b),qf)-mean(*cellpts(G,L,a),qf); K=num/np.where(abs(dT)>1e-6,dT,1e-6); ok=(abs(dT)>1e-6)&(K>=0); Gc[k[ok]]=(G.w[f[k]]*G.D*K)[ok]; return Gc,int((~ok).sum())
def job(a):
    R,Re,k=a; G=S.sphere_geom(R,k,10.,Re); rows=[]; E=None
    # still sphere
    S.sphere_fields(G,S.reference(0)); E=S.Energy(G,G.D); fl=SimpleNamespace(D=G.D); Z=np.zeros(len(E.f)); no=Z>1; K0=E.Gc; S0=S.s0_faces(G,E,S.cls_of(G)); c=np.where(G.inter)[0]; q0=np.zeros(G.nc)
    fake=SimpleNamespace(has=G.inter.copy(),ok=G.inter.copy(),q=np.full(G.nc,1e-6),qu=np.full(G.nc,1e-6),Us=np.zeros((G.nc,3)),La=np.zeros((G.nc,2,2)))
    L=Layer(G,fake); still={}
    for lab in ("two-point","flat profile","curved"):
        de=deff(G,q0) if lab=="curved" else S.deff_of(G,q0); E.Gc=K0 if lab=="two-point" else (S.profile_G(G,E,L,S0)[0] if lab=="flat profile" else cond(G,E,L,S0,L.q)[0])
        th,ok=m.solve(E,G,fl,np.zeros(G.nf),de,no,Z,Z)[:2]; still[lab]=np.sum(th[c]/de[c]*G.AI[c])/R
    # flow
    S.sphere_fields(G,S.reference(Re)); E=S.Energy(G,G.D); phi0,flag=S.coarse_flow(G,"measured"); fit=S.fit_sphere(G,S.vel_of(G,phi0),S.samples(G)); phi=S.correct(G,fit,phi0)[0]; U=np.where(phi[E.f]>0,E.a,E.b); res={}; rng={}
    LF=S.Layer(G,fit); LC=Layer(G,fit); dF=S.deff_of(G,fit.q); dC=deff(G,fit.q); K0=E.Gc
    for lab,L,de,cv in (("step",LF,dF,0),("step, flat profile cond.",LF,dF,1),("curved values, two-point",LC,dC,0),("curved values and cond.",LC,dC,2)):
        L.attach(E); M=S0&L.has[U]; E.Gc=K0 if cv==0 else (S.profile_G(G,E,L,S0)[0] if cv==1 else cond(G,E,L,S0,fit.q)[0])
        cov=np.where(M,L.ratio(E.thex,U)[0],0.); th,ok,er,it,x=bval.solve(E,G,fl,phi,de,M,L,cov,cfl=0.035); E.Gc=K0
        res[lab]=(th,de,bool(ok) and er<1e-4); rng[lab]=(th[E.cells].min(),th[E.cells].max())
    return a,still,[x+rng[x[0]] for x in S.evaluate(G,G.D,res)],flag
if __name__=="__main__":
    t=time.time(); P=[(5,100),(10,400),(20,1600)]
    with Pool(6) as p: Q=p.map(job,[(R,Re,k) for R,Re in P[::-1] for k in range(8)],chunksize=1)
    pickle.dump(Q,open("curved.pkl","wb")); out=["still sphere, Sh/2-1 in %: dx/R 0.2 0.1 0.05"]
    for l in Q[0][1]: out.append("  %-14s"%l+" ".join("%7.2f"%(50*np.mean([q[1][l] for q in Q if q[0][0]==R])-100) for R,_ in P))
    out.append("flux error %, mean (largest |.|); columns Re 100, 400, 1600")
    for w in ("0-60","60-90","0-90","90-180","0-180"):
        for l in ("step","step, flat profile cond.","curved values, two-point","curved values and cond."):
            v=[[x for q in Q if q[0][0]==R for x in q[2] if x[0]==l and x[1]==w] for R,_ in P]
            out.append("%-7s %-26s"%(w,l)+" ".join("%7.2f (%5.1f)"%(100*np.mean([x[2] for x in z]),100*max(abs(x[2]) for x in z)) for z in v)+"  scalar "+" ".join("%6.2f"%(100*np.mean([x[3] for x in z])) for z in v)+"  not conv %s  range %.1e %.4f"%([sum(not x[4] for x in z) for z in v],min(x[7] for z in v for x in z),max(x[8] for z in v for x in z)))
    out.append("NS fallbacks %s; %.0f s"%([q[0]+(q[3],) for q in Q if q[3]],time.time()-t)); open("results.txt","w").write("\n".join(out)+"\n"); print("\n".join(out))
