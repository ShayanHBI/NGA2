from cr4core import *
from concurrent.futures import ProcessPoolExecutor
from matrix4 import CASES,DXS,ALPHAS,NREF
MODES=["DIAG","TL","NL"]+MN
if __name__=="__main__":
   J=[("ref",c,s,dx,a,NREF,40.0) for c,s in CASES for dx in DXS for a in ALPHAS]+[("coarse",c,s,dx,a,m,40.0) for c,s in CASES for dx in DXS for a in ALPHAS for m in MODES]
   with ProcessPoolExecutor(8) as ex: R=list(ex.map(work4,J,chunksize=1))
   for m in MODES+["ref"]: q=[r for r in R if ("_ref" in r[0] if m=="ref" else r[0].endswith("_"+m))]; print("max",m,"dE/Escale %.1e dM/Mscale %.1e dE/E0 %.1e"%tuple(max(r[i] for r in q) for i in (3,4,5)))
   E={}
   for c,s in CASES:
      for dx in DXS:
         for a in ALPHAS:
            ref=load_csv(os.path.join(RUNS,runname2(("ref",c,s,dx,a,NREF,40.0))+".csv")); i=np.argmin(abs(ref["t"]-10))
            for m in MODES:
               d=load_csv(os.path.join(RUNS,runname2(("coarse",c,s,dx,a,m,40.0))+".csv")); E[c,s,dx,a,m]=(abs(d["Tl"]-ref["Tl"]).max(),abs(d["m"][i]/ref["m"][i]-1))
   print("alpha=.5: dT / dm(10 s)   "+"  ".join("%-17s"%m for m in MODES))
   for c,s in CASES:
      for dx in DXS: print(c,s,dx,"  ".join("%.1e / %.1e"%E[c,s,dx,.5,m] for m in MODES))
   for k,nm in ((0,"dT"),(1,"dm")):
      print("order (LS over dx, range over alpha)",nm)
      for c,s in CASES: print(c,s,"  ".join("%s %.2f-%.2f"%((m,)+(lambda o:(min(o),max(o)))([np.polyfit(np.log(DXS),np.log([E[c,s,dx,a,m][k] for dx in DXS]),1)[0] for a in ALPHAS])) for m in MODES))
