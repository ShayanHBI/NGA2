import cr1
import numpy as np
from cr1 import *
Hl,Hg=1e-3,2e-3; beta=beta_of(1.0); Tinf=300.; rvinf=0.2*rhosat(300.)
def resid(TI):
   md=k_g/(c_l*Hg)*np.log((L/c_l+Tinf-TI)/(L/c_l))
   rvI=rvinf+md*Hg/D
   return md-beta*(psat(TI)-rvI*Rv*TI)/np.sqrt(2*np.pi*Rv*TI)
TI=brentq(resid,250.,300.,xtol=1e-14,rtol=1e-15)
md=k_g/(c_l*Hg)*np.log((L/c_l+Tinf-TI)/(L/c_l))
print("analytic steady: T_I=%.8f K  mdot=%.8e kg/m2/s"%(TI,md))
for N,tend in [(2000,3000.),(1000,3000.),(500,3000.)]:
   t0=time.time(); d=integrate(ref_setup("A",Hl,Hg,N,1.0),tout_grid(tend))
   save_csv(os.path.join(RUNS,"steady_A_N%d.csv"%N),d)
   dTl=d["Tl"][-1]-TI; slope=(d["Tl"][-1]-d["Tl"][-3])/(d["t"][-1]-d["t"][-3])
   mdn=(d["m"][-1]-d["m"][-3])/(d["t"][-1]-d["t"][-3])
   print("N=%d tend=%g: <Tl>=%.8f  diff=%.3e K  dTl/dt=%.2e K/s  mdot_num=%.8e (rel %.2e)  Tl(40s)=%.6f  wall %.1fs"%(N,tend,d["Tl"][-1],dTl,slope,mdn,(mdn-md)/md,d["Tl"][np.argmin(abs(d["t"]-40))],time.time()-t0))
