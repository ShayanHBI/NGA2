from cr2bcore import *
from concurrent.futures import ProcessPoolExecutor
CASES=[("A",1.0),("B",1.0),("C",1.0)]; LEV=(2000,1000,500,250,125)
def job(a):
   case,sig,N=a; d=integrate(ref_air_p(case,1e-3,2e-3,N,sig),tout_grid()); save_csv2(os.path.join(RUNS,"mesh_%s_s%g_N%d.csv"%(case,sig,N)),d); return a
if __name__=="__main__":
   t0=time.time()
   with ProcessPoolExecutor(10) as ex: list(ex.map(job,[(c,s,N) for c,s in CASES for N in LEV]))
   print("mesh total wall %.1f s"%(time.time()-t0))
   for (c,s) in CASES:
      D_={N:load_csv(os.path.join(RUNS,"mesh_%s_s%g_N%d.csv"%(c,s,N))) for N in LEV}
      t=D_[500]["t"]; i10=np.argmin(abs(t-10)); i01=np.argmin(abs(t-0.1))
      for lab,q in [("m(0.1s)",lambda d:d["m"][i01]),("m(10s)",lambda d:d["m"][i10]),("Tl(40s)",lambda d:d["Tl"][-1]),("m(40s)",lambda d:d["m"][-1])]:
         v={N:q(D_[N]) for N in D_}
         def tri(a,b,c_):
            p=np.log2(abs(v[b]-v[a])/abs(v[c_]-v[b])); return p
         print("MESH case %s sigma %g %s: N125 %.9e N250 %.9e N500 %.9e N1000 %.9e N2000 %.9e | rel change 1000->2000 %.2e | order(500,1000,2000) %.2f | order(125,250,500) %.2f"%(c,s,lab,v[125],v[250],v[500],v[1000],v[2000],abs(v[2000]-v[1000])/abs(v[2000]),tri(500,1000,2000),tri(125,250,500)))
