"""python run.py old|new : present value and value of bval.py, both with profile conduction; slowed gas, corrected mass flux."""
import os,sys,time
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+"/../modflux",H+"/../excess",H]
import fitdiag as f, modflux as m, oblique as o, numpy as np, bval
from multiprocessing import Pool
def exmean(fl,G,E):
    g=(np.arange(16)+.5)/16-.5; X,Y=np.meshgrid(g,g,indexing='ij'); P=np.stack([X.ravel(),Y.ravel()],1); th=E.thex.copy(); cc=np.where(G.gas)[0]
    for q in np.array_split(cc,max(1,len(cc)//400)):
        x=G.xc[q][:,None,:]+P[None]; h=(x-G.P0)@G.n; w=h>0; v=fl.theta(x@G.t,np.maximum(h,0))*w; n=w.sum(1); th[q]=np.where(n>8,v.sum(1)/np.maximum(n,1),th[q])
    return th
SET=sys.argv[1]; FLS=sys.argv[3]
if SET=="old": AN=(10,22,37,52,67,80); RR=(0.6,1.2,3.1,5.0); OF=0.5; m.CACHE=H+"/../newcases/nscache"
else: AN=(5,16,30,45,58,73); RR=(0.8,1.7,2.5,4.0); OF=0.25; m.CACHE=H+"/nscache"
o.offsets=lambda A: [(k+OF)/4*(abs(np.sin(np.radians(A)))+abs(np.cos(np.radians(A))))+o.DELTA for k in range(4)]
def run(a):
    key,b=a; fl,G=o.setup(*key[:3],o.offsets(key[2])[key[3]]); f.FL["fl"]=fl; E=o.Energy(G,fl); E.thex=exmean(fl,G,E); F=m.Faces(G,fl,E); N=m.Nodes(G); K0=E.Gc.copy(); out=[]
    vel=m.ns_vel(G,fl,key,b)[0]; phi0=vel*G.w; psi=N.psi_solver(phi0)[0]; fit=f.fit(G,vel,np.where(G.inter)[0],*f.V["lam 1.5-3.5 rest"])
    A,B=E.a,E.b; S=F.set["I+1"]; e=np.where(G.d[E.f]==0,G.n[0],G.n[1])
    for src in ("fit",):
        cd=m.cell_data(G,fl,src,fit); cp=m.cell_data(G,fl,src,fit,prof=True); ell,lu=m.cell_profile(G,cp); de=(o.deffs(G,fl) if src=="true" else o.deffs(G,fl,fit))["Leveque"]
        phi=phi0+np.where(G.w>0,N.flux(m.nodal_correction(G,N,"a",src,cd,psi,2.,4.)[0]),0.); ph=phi[E.f]; U=np.where(ph>0,A,B); cov=np.where(S,F.ratio(G,U,ell,lu),0.); L=.5*(ell[A]+ell[B])
        def mean(c,l): ec=G.ec[c]; return np.where(G.inter[c],m.G_lev(2*np.maximum(G.dg[c],1e-12)/l),l*(m.Ith((ec+.5)/l)-m.Ith(np.maximum(ec-.5,0)/l)))
        dT=mean(B,L)-mean(A,L); gr=(np.exp(-m.C*(F.e/L[:,None])**3)*F.gw).sum(1)/F.gw.sum()/L; k=e*gr*fl.D*G.w[E.f]/np.where(abs(dT)>1e-12,dT,1e-12); bad=(k<0)|(abs(dT)<1e-6)
        BV=bval.Bounded(G,E,F,lu); E.Gc=np.where(S&~bad,k,K0)
        for lab in ("present","two values","two, r=1 low"):
            if lab=="present": th,ok=m.solve(E,G,fl,phi,de,S,cov,0*cov)[:2]; er,it,hat=0.,0,(np.ones(1),0)
            else: th,ok,er,it,hat=bval.solve(E,G,fl,phi,de,S,BV,cov,cfl=0.035 if "low" in lab else None)
            c=E.cells; sc=G.sc[c]; W=o.WIN[key[0]]; c=c[(sc>W[0][1])&(sc<W[-1][2])]; j=c[np.argmax(th[c])]
            lay=0 if G.inter[j] else (1 if (S&((A==j)|(B==j))).any() else 2)
            nr=np.unique(np.concatenate([A[S],B[S]])); nr=nr[np.isin(nr,c)]
            for w,lo,hi in W: out.append((src+" "+lab,b,w,key[1],key[2],100*E.plane(G,fl,th,de,lo,hi),th[c].max(),th[nr].max(),th[c].min(),er,it,np.percentile(hat[0],99),lay,key[3],hat[1]))
        E.Gc=K0
    return out
if __name__=="__main__":
    os.makedirs(m.CACHE,exist_ok=True); t=time.time(); NC=int(sys.argv[2]) if len(sys.argv)>2 else 4; J=[((fl,r,A,k),b) for fl in FLS for r in RR for A in AN for k in range(4)[::4//NC] for b in (0.,.25)]
    with Pool(5) as p: R=[x for q in p.map(run,J,chunksize=1) for x in q]
    W=[(w,r) for w in (("S-front","S-side") if FLS=="S" else ("P",)) for r in RR]; print("max |position mean error| over the angles, %; columns",W)
    for l in dict.fromkeys(x[0] for x in R):
        for b in (0.,.25):
            Q=[x for x in R if x[0]==l and x[1]==b]; d={}; [d.setdefault(x[2:5],[]).append(x[5]) for x in Q]; e=[max(abs(np.mean(d[w,r,A])) for A in AN) for w,r in W]; mx=max(Q,key=lambda x:x[6]); m2=max(Q,key=lambda x:x[7])
            print("%-22s b=%-4g"%(l,b)," ".join("%5.1f"%x for x in e),"| max %.1f single %.1f mean %+.1f | theta max all %.4f (layer %d) near %.4f %s min %.1e | not conv %d, it %d, hat99 %.1f left %.0e/%.0e low cells %d"%(max(e),max(abs(x[5]) for x in Q),np.mean([np.mean(v) for v in d.values()]),mx[6],mx[12],m2[7],(m2[2],m2[3],m2[4],m2[13]),min(x[8] for x in Q),sum(x[9]>1e-6 for x in Q),max(x[10] for x in Q),max(x[11] for x in Q),np.percentile([x[9] for x in Q],90),max(x[9] for x in Q),sum(x[14] for x in Q)//2))
    print("%.0f s"%(time.time()-t))
