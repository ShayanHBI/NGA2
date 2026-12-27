"""SPEC.md. python thick.py P|S|PS [nproc]"""
import os,sys,time
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+"/../modflux",H+"/../excess",H+"/../bounded",H]
import fitdiag as f, modflux as m, oblique as o, numpy as np, bval
from multiprocessing import Pool
m.CACHE=os.environ.get("THICK_CACHE","/tmp/nscache_thick"); AN=(10,22,37,52,67,80); RR=(0.2,0.35,0.5,0.66,1.0,1.8); b=0.25
o.offsets=lambda A: [(k+0.5)/4*(abs(np.sin(np.radians(A)))+abs(np.cos(np.radians(A))))+o.DELTA for k in range(4)]
def exmean(fl,G,E):
    g=(np.arange(16)+.5)/16-.5; X,Y=np.meshgrid(g,g,indexing='ij'); P=np.stack([X.ravel(),Y.ravel()],1); th=E.thex.copy(); cc=np.where(G.gas)[0]
    for q in np.array_split(cc,max(1,len(cc)//400)):
        x=G.xc[q][:,None,:]+P[None]; h=(x-G.P0)@G.n; w=h>0; v=fl.theta(x@G.t,np.maximum(h,0))*w; n=w.sum(1); th[q]=np.where(n>8,v.sum(1)/np.maximum(n,1),th[q])
    return th
def run(key):
    fl,G=o.setup(*key[:3],o.offsets(key[2])[key[3]]); f.FL["fl"]=fl; E=o.Energy(G,fl); E.thex=exmean(fl,G,E); F=m.Faces(G,fl,E); N=m.Nodes(G); K0=E.Gc.copy(); A,B=E.a,E.b; S=F.set["I+1"]; Z=np.zeros(len(E.f)); no=np.zeros(len(E.f),bool); out=[]; e=np.where(G.d[E.f]==0,G.n[0],G.n[1])
    vel,flag,_=m.ns_vel(G,fl,key,b); phi0=vel*G.w; psi=N.psi_solver(phi0)[0]; fit=f.fit(G,vel,np.where(G.inter)[0],*f.V["lam 1.5-3.5 rest"]); phx=G.fluxes(fl); D={}
    for s in ("true","fit"):
        cd=m.cell_data(G,fl,s,fit); ell,lu=m.cell_profile(G,m.cell_data(G,fl,s,fit,prof=True)); de=(o.deffs(G,fl) if s=="true" else o.deffs(G,fl,fit))
        D[s]=(ell,lu,de["Leveque"],phi0+np.where(G.w>0,N.flux(m.nodal_correction(G,N,"a",s,cd,psi,2.,4.)[0]),0.))
    def add(lab,th,ok,de,er=0.):
        c=E.cells; W=o.WIN[key[0]]; I=c[G.inter[c]]
        for w,lo,hi in W:
            q=I[(G.sc[I]>=lo)&(G.sc[I]<=hi)]; out.append((lab,w,key[1],key[2],100*E.plane(G,fl,th,de,lo,hi),100*(np.sum(th[q]*G.AI[q])/np.sum(E.thex[q]*G.AI[q])-1),ok and er<1e-4))
    def mod(lab,phi,s,prof=False):
        ell,lu,de,_=D[s]; ph=phi[E.f]; U=np.where(ph>0,A,B); cov=np.where(S,F.ratio(G,U,ell,lu),0.); BV=bval.Bounded(G,E,F,lu)
        if prof:
            L=.5*(ell[A]+ell[B]); mean=lambda c,l: np.where(G.inter[c],m.G_lev(2*np.maximum(G.dg[c],1e-12)/l),l*(m.Ith((G.ec[c]+.5)/l)-m.Ith(np.maximum(G.ec[c]-.5,0)/l)))
            dT=mean(B,L)-mean(A,L); gr=(np.exp(-m.C*(F.e/L[:,None])**3)*F.gw).sum(1)/F.gw.sum()/L; k=e*gr*fl.D*G.w[E.f]/np.where(abs(dT)>1e-12,dT,1e-12); E.Gc=np.where(S&~((k<0)|(abs(dT)<1e-6)),k,K0)
        th,ok,er,it,hat=bval.solve(E,G,fl,phi,de,S,BV,cov,cfl=0.035); E.Gc=K0; add(lab,th,ok,de,er)
    def ex(lab,phi,s): th,ok=m.solve(E,G,fl,phi,D[s][2],S,Z,np.where(S,phi[E.f]*F.thex,0.))[:2]; add(lab,th,ok,D[s][2])
    def wen(lab,phi,s): th,ok=m.solve(E,G,fl,phi,D[s][2],no,Z,Z)[:2]; add(lab,th,ok,D[s][2])
    wen("solver (step off)",phi0,"fit"); mod("step",D["fit"][3],"fit"); mod("step, true outer flow",D["true"][3],"true"); ex("step, exact values",D["fit"][3],"fit")
    mod("exact flux, modeled values",phx,"true"); ex("exact flux, exact values",phx,"true"); wen("exact flux, WENO",phx,"true"); mod("step, profile conduction",D["fit"][3],"fit",True)
    return out,flag
if __name__=="__main__":
    t=time.time(); os.makedirs(m.CACHE,exist_ok=True); fs=sys.argv[1]; J=[(x,r,A,k) for x in fs for r in RR for A in AN for k in range(4)]
    with Pool(int(sys.argv[2]) if len(sys.argv)>2 else 8) as p: R0=p.map(run,J,chunksize=1)
    R=[x for q,_ in R0 for x in q]; print("flow solves with first-order fallback",sum(bool(g) for _,g in R0),"of",len(J)); W=[w for x in fs for w in (("P",) if x=="P" else ("S-front","S-side"))]
    for w in W:
        print("\n%s: flux error %%: mean over angles (largest |mean over positions|) | interfacial scalar error %%, mean; columns r = %s"%(w,RR))
        for l in dict.fromkeys(x[0] for x in R):
            g=lambda r,i:[np.mean([x[i] for x in R if x[0]==l and x[1]==w and x[2]==r and x[3]==A]) for A in AN]
            print("%-27s"%l," ".join("%6.1f (%4.1f)"%(np.mean(g(r,4)),max(np.abs(g(r,4)))) for r in RR)," | "," ".join("%6.1f"%np.mean(g(r,5)) for r in RR)," | not conv",sum(not x[6] for x in R if x[0]==l and x[1]==w))
    print("%.0f s"%(time.time()-t))
