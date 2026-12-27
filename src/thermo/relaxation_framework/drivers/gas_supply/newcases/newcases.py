"""One 2D test of the modeled face fluxes on new cases (SPEC.md). Usage: python newcases.py old|new"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../modflux")
import fitdiag as f, modflux as m, oblique as o, numpy as np
from multiprocessing import Pool
NEW=sys.argv[1]=="new"
if NEW:
    o.offsets=lambda A: [(k+0.5)/4*(abs(np.sin(np.radians(A)))+abs(np.cos(np.radians(A))))+o.DELTA for k in range(4)]
    m.CACHE=HERE+"/nscache"; ANG=(10,22,37,52,67,80); RR=(0.6,1.2,3.1,5.0); BB=(0.0,0.25)
    keys=[(fl,r,A,k) for fl in "SP" for r in RR for A in ANG for k in range(4)]
else:
    ANG=(0,15,30,45,60,75); RR=m.RR; BB=(0.25,); keys=[k for k in m.jobs_all() if k[2] in ANG and (k[2] or k[3]%2==0)]
V=[("lam 1.5-3.5 rest","B3"),("lam 1.5-3.5 ui","B3"),("erf 0-2.5 ui (NGA2)","B3"),("true","B1"),("true","M0")]
def run(key):
    fl,G=o.setup(*key[:3],o.offsets(key[2])[key[3]]); f.FL["fl"]=fl; out=[]; dv=cs=0.0
    for v,c in V:
        o.lr_fit=f.ERF if v=="true" else (lambda G,vel,cells,v=v: f.fit(G,vel,cells,*f.V[v]))
        rows,_,inf=m.job((key,[c],list(BB),[(2.,4.)],()))
        dv=max(dv,inf["divchg"]); cs=max(cs,inf["cons"])
        out+=[(v+" "+c,x[6],x[1],x[2],x[3],100*x[9],x[11],x[13]) for x in rows]
    return out,dv,cs
if __name__=="__main__":
    os.makedirs(m.CACHE,exist_ok=True)
    with Pool(8) as p: R=p.map(run,keys,chunksize=1)
    D={}; fl={}; tmax={}
    for q,_,_ in R:
        for n,b,w,r,A,e,tm,g in q:
            D.setdefault((n,b,w,r),{}).setdefault(A,[]).append(e); tmax[n,b]=max(tmax.get((n,b),0),tm)
            if g: fl[g]=fl.get(g,0)+1
    print("geometries %d, max continuity change %.1e, conservation %.1e, flagged rows %s"%(len(keys),max(x[1] for x in R),max(x[2] for x in R),fl))
    W=[(w,r) for w in ("S-front","S-side","P") for r in RR]
    print("largest |position-mean error| over the angles, %; columns "+" ".join("%s:%g"%x for x in W))
    for v,c in V:
        for b in BB:
            n=v+" "+c; e=[max(abs(np.mean(z)) for z in D[n,b,w,r].values()) for w,r in W]; s=max(abs(x) for w,r in W for z in D[n,b,w,r].values() for x in z)
            a=[np.mean(z) for w,r in W for z in D[n,b,w,r].values()]
            print("%-23s b=%-4g"%(n,b)," ".join("%5.1f"%x for x in e),"| max %.1f, single %.1f, mean %+.1f, above 12: %d of %d, theta max %.3f"%(max(e),s,np.mean(a),sum(abs(x)>=12 for x in a),len(a),tmax[n,b]))
    if NEW:
        n="lam 1.5-3.5 rest B3"; print("\nmethod under test, position means, %; columns = angle "+" ".join("%6d"%A for A in ANG))
        for b in BB:
            for w,r in W: print("b=%-4g %-8s r=%-4g"%(b,w,r)," ".join("%6.1f"%np.mean(D[n,b,w,r][A]) for A in ANG))
        e=max(abs(np.mean(z)) for k in D if k[0]==n for z in D[k].values()); print("\nVERDICT: %.1f %% -> %s"%(e,"PASS" if e<12 else "FAIL"))
