import cr1
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from cr1 import *
def job(a):
   case,sig,N=a; t0=time.time()
   d=integrate(ref_setup(case,1e-3,2e-3,N,sig),tout_grid())
   save_csv(os.path.join(RUNS,"mesh_%s_s%g_N%d.csv"%(case,sig,N)),d)
   return a,time.time()-t0
if __name__=="__main__":
   jobs=[(c,s,N) for (c,s) in [("A",1.0),("B",1.0),("C",1.0),("A",0.04)] for N in (2000,1000,500,250,125)]
   t0=time.time()
   with ProcessPoolExecutor(10) as ex:
      for r in ex.map(job,jobs): print(r,flush=True)
   print("total wall %.1f s"%(time.time()-t0))
   for (c,s) in [("A",1.0),("B",1.0),("C",1.0),("A",0.04)]:
      D_={N:load_csv(os.path.join(RUNS,"mesh_%s_s%g_N%d.csv"%(c,s,N))) for N in (125,250,500,1000,2000)}
      t=D_[500]["t"]; i10=np.argmin(abs(t-10)); i01=np.argmin(abs(t-0.1))
      for lab,q in [("m(0.1s)",lambda d:d["m"][i01]),("m(10s)",lambda d:d["m"][i10]),("Tl(40s)",lambda d:d["Tl"][-1]),("m(40s)",lambda d:d["m"][-1])]:
         v={N:q(D_[N]) for N in D_}
         def tri(a,b,c_):
            p=np.log2(abs(v[b]-v[a])/abs(v[c_]-v[b])); return p,abs(v[c_]-v[b])/(2**p-1)/abs(v[c_]) if p>0 else float("nan")
         p1,e1=tri(500,1000,2000); p0,e0=tri(125,250,500)
         print("MESH case %s sigma %g %s: N125 %.9e N250 %.9e N500 %.9e N1000 %.9e N2000 %.9e | rel change 1000->2000 %.2e | order(500,1000,2000) %.2f est.err finest %.2e | order(125,250,500) %.2f est.err N500 %.2e"%(c,s,lab,v[125],v[250],v[500],v[1000],v[2000],abs(v[2000]-v[1000])/abs(v[2000]),p1,e1,p0,e0))
