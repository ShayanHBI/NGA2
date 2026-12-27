"""Exact velocity; the exact convected flux only on a set of faces (I: faces of interfacial cells; I+1: also faces of the first pure layer), WENO on the others. Usage: python diag2.py"""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from multiprocessing import Pool
import oblique as o
gx, gw = np.polynomial.legendre.leggauss(12); ANG=(0,15,30,45,60,75)
def qexact(G, fl, f):
    n=0
    for x,w in zip(gx,gw):
        P=G.A_[f]+(G.B_[f]-G.A_[f])*(0.5*(1+x)); s=P@G.t; e=np.maximum((P-G.P0)@G.n,0); us,un=fl.vel(s,e); n=n+w*(us[:,None]*G.t+un[:,None]*G.n)[np.arange(len(f)),G.d[f]]*fl.theta(s,e)
    return n*0.5*G.w[f]
def solve(G, fl, E, deff, ex):
    """Picard on the WENO weights; ex marks the faces with the exact convected flux."""
    n=E.n; ix=E.idx; ia,ib=ix[E.a],ix[E.b]; ph=(o.face_vel(G,G.fluxes(fl),1.0)*G.w)[E.f]; q=qexact(G,fl,E.f); pos=ph>0
    U=np.where(pos,E.a,E.b); D=np.where(pos,E.b,E.a); UU=np.where(pos,E.am,E.bp); don=~G.gas[UU]; UU=np.where(don,U,UU); iU,iD,iF=ix[U],ix[D],ix[UU]
    full=E.thex[np.concatenate([E.cells,E.kn])].copy(); ci=ix[E.icell]; K=E.Gc; F=np.arange(len(ph)); beta=0.5
    wf=lambda p: o.sw((abs(p[iF]-p[iU])+1e-15)/(abs(p[iU]-p[iD])+1e-15)); w=wf(full); B=np.full(len(ph),.5); old=0*w
    for it in range(1500):
        C=np.zeros((len(ph),E.ntot)); cU=np.where(don,1,.5*(1+2*w)); cD=np.where(don,0,.5*(1-w)); cF=np.where(don,0,-.5*w); m=~ex
        for c,i in ((cU,iU),(cD,iD),(cF,iF)): np.add.at(C,(F,i),ph*c*m)
        np.add.at(C,(F,ia),K); np.add.at(C,(F,ib),-K); cst=np.where(ex,q,0.0)
        M=np.zeros((n,E.ntot)); r=np.zeros(n); a,b=ia<n,ib<n
        np.add.at(M,ia[a],C[a]); np.add.at(M,ib[b],-C[b]); np.add.at(r,ia[a],-cst[a]); np.add.at(r,ib[b],cst[b]); M[ci,ci]+=fl.D*G.AI[E.icell]/deff[E.icell]
        full[:n]=np.linalg.solve(M[:,:n],r-M[:,n:]@full[n:]); f=wf(full)-w
        if (abs(f*np.where(don|ex,0,full[iU]-.5*full[iD]-.5*full[iF]))).max()<1e-6: break
        B=np.clip(np.where(f*old<0,.5*B,1.15*B),1e-4,1); w=w+B*f; old=f
    th=E.thex.copy(); th[E.cells]=full[:n]; return th,it
def job(a):
    flow,r,A,c=a; fl,G=o.setup(flow,r,A,c); E=o.Energy(G,fl); de=o.deffs(G,fl)["Leveque"]; out=[]
    j=np.unique(np.concatenate([E.b[G.inter[E.a]],E.a[G.inter[E.b]]])); l1=np.zeros(G.nc,bool); l1[j]=True
    for k,ex in (("none",0*E.fint>0),("I",E.fint),("I+1",E.fint|l1[E.a]|l1[E.b])):
        th,it=solve(G,fl,E,de,ex); out+= [((wn,r,k),A,100*E.plane(G,fl,th,de,lo,hi),it) for wn,lo,hi in o.WIN[flow]]
    return out
if __name__=="__main__":
    J=[(f,r,A,c) for f in ("S","P") for r in (0.66,1.8,5.3) for A in ANG for c in o.offsets(A)[::2 if A==0 else 1]]; res={}; nb=0
    with Pool(8) as p:
        for q in p.imap_unordered(job,J):
            for k,A,e,it in q: res.setdefault(k,{}).setdefault(A,[]).append(e); nb+=it==1499
    print("exact velocity, Leveque; exact convected flux on the set; error % for A=",ANG," not converged:",nb)
    for (wn,r,k),v in sorted(res.items()): print(f"{wn:8s} r={r:<5} {k:5s}"," ".join("%7.1f"%np.mean(v[A]) for A in ANG))
