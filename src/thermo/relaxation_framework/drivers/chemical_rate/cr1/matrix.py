import sys, time
from concurrent.futures import ProcessPoolExecutor
from cr1 import *
CASES=[("A",1.0),("B",1.0),("C",1.0),("A",0.04)]
DXS=[0.5,0.25,0.1,0.05]; ALPHAS=[0.25,0.5,0.75]; NREF=2000
def jobs():
   J=[]
   for c,s in CASES:
      for dx in DXS:
         for a in ALPHAS:
            J.append(("ref",c,s,dx,a,NREF,40.0))
   for c,s in CASES:
      for dx in DXS:
         for a in ALPHAS:
            for m in ("FULL","DIAG"): J.append(("coarse",c,s,dx,a,m,40.0))
   return J
if __name__=="__main__":
   t0=time.time(); J=jobs()
   with ProcessPoolExecutor(10) as ex:
      for r in ex.map(work,J,chunksize=1):
         print("%s wall %.2fs nfev %d dE/Escale %.2e dM/Mscale %.2e dE/E0 %.2e"%r,flush=True)
   print("TOTAL wall %.1f s"%(time.time()-t0))
