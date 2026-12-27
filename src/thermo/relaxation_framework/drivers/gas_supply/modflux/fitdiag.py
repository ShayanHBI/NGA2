"""Which part of the NGA2 fit is wrong? Variants of the outer-flow fit inside the cases B3 (solver stream function) and B4 (fit only) of modflux.py, and the fit applied to the exact velocity.
Profile of the samples: erf(eta/2) (NGA2) or the laminar one of thickness lu(us,L), iterated; samples eta in (lo,hi]; frame of the cell (ui, NGA2) or of the liquid at rest. Usage: python fitdiag.py"""
import modflux as m, oblique as o, numpy as np
from scipy.special import erf
from multiprocessing import Pool
FL={}; ERF=o.lr_fit
def fit(G,vel,cells,prof,lo,hi,frame):
    fl=FL["fl"]; L,R=G.L,G.R; ok=(L>=0)&(R>=0); fs=np.where(ok&G.pure[np.maximum(L,0)]&G.pure[np.maximum(R,0)])[0]; eta=(G.fc[fs]-G.P0)@G.n; b=(eta>lo)&(eta<=hi); fs=fs[b]; eta=eta[b]
    st=G.fc[fs]@G.t; te=G.t[G.d[fs]]; ne=G.n[G.d[fs]]; u=vel[fs]; mix=vel*G.w; us=np.zeros(G.nc); La=us.copy(); good=np.zeros(G.nc,bool); ui=np.zeros((G.nc,2)); Ie=eta*erf(eta/2)+2/np.sqrt(np.pi)*(np.exp(-eta**2/4)-1); ge=erf(eta/2)
    for c in cells:
        i,j=c//G.ny,c%G.ny
        if frame: ui[c]=[0.5*(mix[G.fx[i,j]]+mix[G.fx[i+1,j]]),0.5*(mix[G.fy[i,j]]+mix[G.fy[i,j+1]])]
        s1=st-G.sI[c]; k=abs(s1)<=2.5
        if k.sum()<4: continue
        rhs=u[k]-ui[c,G.d[fs[k]]]; g,I=ge[k],Ie[k]; x=None
        for it in range(1 if prof=="erf" else 40):
            A=np.stack([te[k]*g,s1[k]*te[k]*g-I*ne[k]],1); y=np.linalg.lstsq(A,rhs,rcond=None)[0]
            if x is not None and abs(y-x).max()<1e-6: x=y; break
            x=y if x is None else 0.5*(x+y)
            if prof=="lam":
                inv=1.2326*np.sqrt(max(x[1],0)/fl.nu)
                if fl.name=="P": inv=max(inv,0.332*np.sqrt(abs(x[0])/(fl.nu*max(G.sI[c],.05))))
                if inv<=0: break
                g,I=m.Th(eta[k]*inv),m.Ith(eta[k]*inv)/inv
        us[c],La[c],good[c]=x[0],x[1],True
    return us,La,good,ui
V={"erf 0-2.5 ui (NGA2)":("erf",0,2.5,1),"erf 0-2.5 rest":("erf",0,2.5,0),"lam 0-2.5 ui":("lam",0,2.5,1),"lam 0-2.5 rest":("lam",0,2.5,0),"lam 1.5-3.5 ui":("lam",1.5,3.5,1),"lam 1.5-3.5 rest":("lam",1.5,3.5,0)}
def run(a):
    key,v=a; fl,G=o.setup(key[0],key[1],key[2],o.offsets(key[2])[key[3]]); FL["fl"]=fl; o.lr_fit=lambda G,vel,cells: fit(G,vel,cells,*V[v]); q=[]
    vex=o.face_vel(G,G.fluxes(fl),1.0)
    for lab,vel in (("exact",vex),("slow.25",m.ns_vel(G,fl,key,0.25)[0])):
        for wn,lo,hi in o.WIN[key[0]]:
            c=np.where(G.inter&G.reg&(G.sI>=lo)&(G.sI<=hi))[0]; us,L,g,ui=o.lr_fit(G,vel,c); u0,L0=fl.outer(G.sI[c]); un=us[c]+ui[c]@G.t; sc=2.5 if key[0]=="S" else 1.0
            q.append((lab,wn,key[1],[np.mean((un-u0)*np.where(u0<0,-1,1)/sc),np.sqrt(np.mean((un-u0)**2))/sc,np.mean(L[c]-L0)]))
    rows,_,_=m.job((key,["B3","B4"],[0.25],[(2.,4.)],())); return v,rows,q
if __name__=="__main__":
    # reproduces lr_fit
    fl,G=o.setup("S",1.8,30,o.offsets(30)[1]); FL["fl"]=fl; vel=m.ns_vel(G,fl,("S",1.8,30,1),0.25)[0]; c=np.where(G.inter&G.reg)[0]; a=ERF(G,vel,c); b=fit(G,vel,c,*V["erf 0-2.5 ui (NGA2)"]); print("own fit against lr_fit, max difference: %.1e"%max(abs(a[i]-b[i]).max() for i in (0,1,3)))
    J=[(k,v) for v in V for k in m.jobs_all() if k[2] in (0,15,30,45,60,75) and (k[2] or k[3]%2==0)]
    with Pool(8) as p: R=p.map(run,J,chunksize=2)
    W=[(w,r) for w in ("S-front","S-side","P") for r in m.RR]; E={}; Q={}
    for v,rows,q in R:
        for x in rows: E.setdefault((v,x[5],x[1],x[2]),{}).setdefault(x[3],[]).append(100*x[9])
        for lab,wn,r,z in q: Q.setdefault((v,lab,wn),[]).append(z)
    print("bias of us, rms error of us (over 2.5a or U), bias of L (a=1); windows S-front, S-side, P")
    for v in V:
        for lab in ("exact","slow.25"): print(f"  {v:22s} {lab:8s}"," | ".join("%5.2f %5.2f %5.2f"%tuple(np.nanmean(Q[(v,lab,w)],0)) for w in ("S-front","S-side","P")))
    print("largest |offset-mean flux error| %, b=0.25, 6 angles:",W)
    for v in V:
        for c in ("B3","B4"): e=[max(abs(np.mean(z)) for z in E[(v,c,w,r)].values()) for w,r in W]; print(f"  {v:22s} {c}"," ".join("%5.1f"%z for z in e)," max %.1f"%max(e))
