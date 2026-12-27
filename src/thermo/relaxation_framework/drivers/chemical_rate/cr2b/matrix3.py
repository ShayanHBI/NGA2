from cr2bcore import *
from concurrent.futures import ProcessPoolExecutor
CASES=[("A",1.0),("B",1.0),("C",1.0)]; DXS=[0.5,0.25,0.1,0.05]; ALPHAS=[0.25,0.5,0.75]; NREF=2000
if __name__=="__main__":
   J=[("ref",c,s,dx,a,NREF,40.0) for c,s in CASES for dx in DXS for a in ALPHAS]+[("coarse",c,s,dx,a,m,40.0) for c,s in CASES for dx in DXS for a in ALPHAS for m in VARS]
   t0=time.time()
   with ProcessPoolExecutor(10) as ex:
      for r in ex.map(work3,J,chunksize=1): print("%s wall %.2fs nfev %d dE/Escale %.2e dM/Mscale %.2e dE/E0 %.2e TImaxit %d TInonconv %d TIcalls %d"%r,flush=True)
   print("TOTAL wall %.1f s"%(time.time()-t0))
