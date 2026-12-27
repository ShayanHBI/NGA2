"""Where does theta exceed 1, and does conduction with the profile gradient remove it? Exact flow, true ell. y=theta (plane 0, outer 1).
conductance factor of a face: kf = d_f*(n.e)*<Theta'>_f/(mean_b-mean_a) (two-point form that is exact for the profile)"""
import os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+"/../modflux"]
import modflux as m, oblique as o, numpy as np
from multiprocessing import Pool
MEAN=len(sys.argv)>1 and sys.argv[1]=='mean'
AN=(0,10,22,37,45,52,67,80); RR=(0.6,1.2,3.1,5.0)
o.offsets=lambda A: [(k+0.5)/4*(abs(np.sin(np.radians(A)))+abs(np.cos(np.radians(A))))+o.DELTA for k in range(4)]
def run(key):
    fl,G=o.setup(*key[:3],o.offsets(key[2])[key[3]]); E=o.Energy(G,fl); F=m.Faces(G,fl,E); de=o.deffs(G,fl)["Leveque"]; cd=m.cell_data(G,fl,"true",None); ell,lu=m.cell_profile(G,cd)
    if MEAN:
        g=(np.arange(16)+.5)/16-.5; X,Y=np.meshgrid(g,g,indexing='ij'); P=np.stack([X.ravel(),Y.ravel()],1); cc=np.where(G.gas)[0]; th=E.thex.copy()
        for q in np.array_split(cc,max(1,len(cc)//400)):
            x=G.xc[q][:,None,:]+P[None]; h=(x-G.P0)@G.n; w=h>0; v=fl.theta(x@G.t,np.maximum(h,0))*w; n=w.sum(1); th[q]=np.where(n>8,v.sum(1)/np.maximum(n,1),th[q])
        E.thex=th
    phi=G.fluxes(fl); ph=phi[E.f]; a,b=E.a,E.b; U=np.where(ph>0,a,b); out=[]; K0=E.Gc.copy()
    L=0.5*(ell[a]+ell[b])
    def mean(c,l):
        ec=G.ec[c]; p=l*(m.Ith((ec+.5)/l)-m.Ith(np.maximum(ec-.5,0)/l)); i=m.G_lev(2*np.maximum(G.dg[c],1e-12)/l); return np.where(G.inter[c],i,p)
    dT=mean(b,L)-mean(a,L); e=np.where(G.d[E.f]==0,G.n[0],G.n[1]); gr=(np.exp(-m.C*(F.e/L[:,None])**3)*F.gw).sum(1)/F.gw.sum()/L
    k=e*gr*fl.D*G.w[E.f]/np.where(abs(dT)>1e-12,dT,1e-12); bad=(k<0)|(abs(dT)<1e-6)
    S=F.set["I+1"]; lay=np.where(G.inter,0,9); l1=np.unique(np.concatenate([a[G.inter[b]],b[G.inter[a]]])); lay[l1[~G.inter[l1]]]=1
    cov=np.where(S,F.ratio(G,U,ell,lu),0.); z=np.zeros(len(a)); q=np.where(S,ph*F.thex,0.)
    for lab,K,cv,cs in (("mod val, two-point",K0,cov,z),("exact val, two-point",K0,z,q),("mod val, profile cond",np.where(S&~bad,k,K0),cov,z),("exact val, profile cond",np.where(S&~bad,k,K0),z,q),("exact val, exact cond",None,None,None)):
        if K is None: continue
        E.Gc=K; th=m.solve(E,G,fl,phi,de,S,cv,cs)[0]; c=E.cells; sc=G.sc[c]; c=c[(sc>o.WIN[key[0]][0][1])&(sc<o.WIN[key[0]][-1][2])]; j=c[np.argmax(th[c])]
        for w,lo,hi in o.WIN[key[0]]: out.append((lab,w,key[1],key[2],100*E.plane(G,fl,th,de,lo,hi),th[j],lay[j],G.sI[j] if G.inter[j] else G.sc[j]))
    E.Gc=K0; s=S; return out,(bad[s].mean(),np.median((k/K0)[s&~bad]),np.percentile((k/K0)[s&~bad],[5,95]))
if __name__=="__main__":
    J=[(f,r,A,k) for f in "SP" for r in RR for A in AN for k in range(4)]
    with Pool(8) as p: R=p.map(run,J,chunksize=1)
    labs=[]; [labs.append(x[0]) for q,_ in R for x in q if x[0] not in labs]
    W=[(w,r) for w in ("S-front","S-side","P") for r in RR]; print("max |position mean flux error| over angles, % | largest theta per r (S; P)   columns",W)
    for l in labs:
        d={}; [d.setdefault((x[1],x[2],x[3]),[]).append(x[4]) for q,_ in R for x in q if x[0]==l]
        t={}; [t.setdefault((x[1][0],x[2]),[]).append((x[5],x[3],int(x[6]),round(float(x[7]),1))) for q,_ in R for x in q if x[0]==l]
        print("%-24s"%l," ".join("%5.1f"%max(abs(np.mean(d[w,r,A])) for A in AN) for w,r in W)," | S"," ".join("%.3f"%max(t["S",r])[0] for r in RR)," P"," ".join("%.3f"%max(t["P",r])[0] for r in RR)," at",max(t["S",RR[1]])[1:],max(t["S",RR[3]])[1:],max(t["P",RR[1]])[1:],max(t["P",RR[2]])[1:])
    for r in RR: x=[q[1] for J_,q in zip(J,R) if J_[1]==r]; print("r=%g faces without usable factor %.2f, factor median %.2f, 5-95%% %.2f..%.2f"%(r,np.mean([y[0] for y in x]),np.median([y[1] for y in x]),np.mean([y[2][0] for y in x]),np.mean([y[2][1] for y in x])))
