"""The complete method (slowed gas, stream-function correction, laminar fit in the liquid frame, modeled value) with two-point and with profile conduction. Cached flows and plane positions of ../newcases. Boundary cells: exact means."""
import os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+"/../modflux"]
import fitdiag as f, modflux as m, oblique as o, numpy as np
from multiprocessing import Pool
m.CACHE=H+"/../newcases/nscache"; AN=(10,22,37,52,67,80); RR=(0.6,1.2,3.1,5.0)
o.offsets=lambda A: [(k+0.5)/4*(abs(np.sin(np.radians(A)))+abs(np.cos(np.radians(A))))+o.DELTA for k in range(4)]
def exmean(fl,G,E):
    g=(np.arange(16)+.5)/16-.5; X,Y=np.meshgrid(g,g,indexing='ij'); P=np.stack([X.ravel(),Y.ravel()],1); th=E.thex.copy(); cc=np.where(G.gas)[0]
    for q in np.array_split(cc,max(1,len(cc)//400)):
        x=G.xc[q][:,None,:]+P[None]; h=(x-G.P0)@G.n; w=h>0; v=fl.theta(x@G.t,np.maximum(h,0))*w; n=w.sum(1); th[q]=np.where(n>8,v.sum(1)/np.maximum(n,1),th[q])
    return th
def run(a):
    key,b=a; fl,G=o.setup(*key[:3],o.offsets(key[2])[key[3]]); f.FL["fl"]=fl; E=o.Energy(G,fl); E.thex=exmean(fl,G,E); F=m.Faces(G,fl,E); N=m.Nodes(G); K0=E.Gc.copy(); out=[]
    vel=m.ns_vel(G,fl,key,b)[0]; phi0=vel*G.w; psi=N.psi_solver(phi0)[0]; fit=f.fit(G,vel,np.where(G.inter)[0],*f.V["lam 1.5-3.5 rest"])
    A,B=E.a,E.b; S=F.set["I+1"]; e=np.where(G.d[E.f]==0,G.n[0],G.n[1])
    for src in ("true","fit"):
        cd=m.cell_data(G,fl,src,fit); cp=m.cell_data(G,fl,src,fit,prof=True); ell,lu=m.cell_profile(G,cp); de=(o.deffs(G,fl) if src=="true" else o.deffs(G,fl,fit))["Leveque"]
        phi=phi0+np.where(G.w>0,N.flux(m.nodal_correction(G,N,"a",src,cd,psi,2.,4.)[0]),0.); ph=phi[E.f]; cov=np.where(S,F.ratio(G,np.where(ph>0,A,B),ell,lu),0.)
        L=.5*(ell[A]+ell[B])
        def mean(c,l): ec=G.ec[c]; return np.where(G.inter[c],m.G_lev(2*np.maximum(G.dg[c],1e-12)/l),l*(m.Ith((ec+.5)/l)-m.Ith(np.maximum(ec-.5,0)/l)))
        dT=mean(B,L)-mean(A,L); gr=(np.exp(-m.C*(F.e/L[:,None])**3)*F.gw).sum(1)/F.gw.sum()/L; k=e*gr*fl.D*G.w[E.f]/np.where(abs(dT)>1e-12,dT,1e-12); bad=(k<0)|(abs(dT)<1e-6)
        for lab,K in (("two-point",K0),("profile",np.where(S&~bad,k,K0))):
            E.Gc=K; th,ok=m.solve(E,G,fl,phi,de,S,cov,0*cov)[:2]; E.Gc=K0; c=E.cells; sc=G.sc[c]; W=o.WIN[key[0]]; c=c[(sc>W[0][1])&(sc<W[-1][2])]
            for w,lo,hi in W: out.append((src+" "+lab,b,w,key[1],key[2],100*E.plane(G,fl,th,de,lo,hi),th[c].max(),ok))
    return out
if __name__=="__main__":
    with Pool(8) as p: R=[x for q in p.map(run,[((fl,r,A,k),b) for fl in "SP" for r in RR for A in AN for k in range(4) for b in (0.,.25)],chunksize=1) for x in q]
    W=[(w,r) for w in ("S-front","S-side","P") for r in RR]; print("max |position mean error| over 6 angles, %",W)
    for l in ("true two-point","true profile","fit two-point","fit profile"):
        for b in (0.,.25):
            d={}; [d.setdefault(x[2:5],[]).append(x[5]) for x in R if x[0]==l and x[1]==b]; e=[max(abs(np.mean(d[w,r,A])) for A in AN) for w,r in W]
            print("%-15s b=%-4g"%(l,b)," ".join("%5.1f"%x for x in e)," max %.1f mean %+.1f theta max S %.3f P %.3f not converged %d"%(max(e),np.mean([np.mean(v) for v in d.values()]),max(x[6] for x in R if x[0]==l and x[1]==b and x[2]!="P"),max(x[6] for x in R if x[0]==l and x[1]==b and x[2]=="P"),sum(not x[7] for x in R if x[0]==l and x[1]==b)))
