import cr2core
from cr2core import *
Hl,Hg=1e-3,2e-3; Tinf=320.
def run(sig,tend):
   beta=beta_of(sig)
   def resid(d):   # d=T_I-T0
      TI=T0+d; Pe=np.log1p(c_l*(Tinf-TI)/L); md=kv*Pe/(c_l*Hg)
      return md-beta*P0*np.expm1(L/Rv*d/(T0*TI))/np.sqrt(2*np.pi*Rv*TI)
   d=brentq(resid,1e-9,10.,xtol=1e-18,rtol=8.9e-16); TI=T0+d
   md=kv*np.log1p(c_l*(Tinf-TI)/L)/(c_l*Hg)
   print("analytic steady D sigma=%g: T_I=%.10f K (T_I-300=%.6e) mdot=%.8e"%(sig,TI,d,md))
   for N in (2000,1000,500):
      t0=time.time(); dd=integrate(ref_pure("D",Hl,Hg,N,sig),tout_grid(tend))
      save_csv2(os.path.join(RUNS,"steady_D_s%g_N%d.csv"%(sig,N)),dd)
      slope=(dd["Tl"][-1]-dd["Tl"][-3])/(dd["t"][-1]-dd["t"][-3]); mdn=(dd["m"][-1]-dd["m"][-3])/(dd["t"][-1]-dd["t"][-3])
      print("N=%d tend=%g: <Tl>=%.10f diff=%.3e K dTl/dt=%.2e mdot_num=%.8e (rel %.2e) Tl(40s)=%.10f wall %.1fs"%(N,tend,dd["Tl"][-1],dd["Tl"][-1]-TI,slope,mdn,(mdn-md)/md,dd["Tl"][np.argmin(abs(dd["t"]-40))],time.time()-t0),flush=True)
run(1.0,40.0)
run(1.0,4000.0)
