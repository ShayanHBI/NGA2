"""Method under test on ALL old geometries (8 angles, all plane positions, b=0 and 0.25), per angle. Information only."""
import sys; sys.argv=["x","old"]
import newcases as n, numpy as np
from multiprocessing import Pool
n.BB=(0.0,0.25); n.V=n.V[:2]
if __name__=="__main__":
    with Pool(7) as p: R=p.map(n.run,n.m.jobs_all(),chunksize=1)
    D={}
    for q,_,_ in R:
        for v,b,w,r,A,e,_,_ in q: D.setdefault((v,b,w,r),{}).setdefault(A,[]).append(e)
    for v in ("lam 1.5-3.5 rest B3","lam 1.5-3.5 ui B3"):
        for b in n.BB:
            z=sorted(((abs(np.mean(x)),w,r,A,round(np.mean(x),1),len(x)) for (vv,bb,w,r),d in D.items() if vv==v and bb==b for A,x in d.items()),reverse=True)
            print(v,"b=%g"%b,"max %.1f; above 12: %d of %d; largest five:"%(z[0][0],sum(x[0]>=12 for x in z),len(z)),z[:5])
