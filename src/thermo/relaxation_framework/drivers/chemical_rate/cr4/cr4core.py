# T10 mass conductance: one scalar equation at the plane, p_v^e at T_I (dilute diffusion, as the references of cr2c and cr3)
import os,sys
HERE4=os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.join(HERE4,'..','cr2c')); sys.dont_write_bytecode=True
from cr2ccore import *
RUNS=os.path.join(HERE4,'runs'); os.makedirs(RUNS,exist_ok=True); cr2core.RUNS=RUNS; cr2bcore.RUNS=RUNS   # own run folder, never cr2c/runs
def ups(Tl,Tg,pv,a,b,kD,beta,ds):
   FC=Rv*Tg*np.log(psat(Tg)/pv); D0=FC+a*ds*(Tl-Tg)/(a+b); K=beta/np.sqrt(2*np.pi*Rv*Tg)
   res=1/K+(1/kD if kD else 0.); c=Tl*ds*ds/(a+b); mm=D0/c
   if abs(mm)<1e-30: return pv/(Rv*Tg*res)
   def f(m):
      F=D0-c*m; TI=Tg+(F-FC)/ds; return m*res-pv*np.expm1(F/(Rv*TI))
   m=brentq(f,min(0,mm),max(0,mm),xtol=1e-30,rtol=1e-14); F=D0-c*m
   return m/F if abs(F)>1e-7*Rv*Tg else pv/(Rv*Tg*res)
def blk(Tl,Tg,FC,a,b,g,ds):
   Lam=Tl*ds; N=a+b+Lam*g*ds; FT=Tl-Tg
   return (a*(b+Lam*g*ds)*FT+a*Lam*g*FC)/N,(a*g*ds*FT+g*(a+b)*FC)/N
def newmode(mode,Tl,Tg,pv,a,b,kD,beta,gold):
   FC=Rv*Tg*np.log(psat(Tg)/pv); ds=L/Tg if mode.endswith("L") else (L+FC)/Tg
   return blk(Tl,Tg,FC,a,b,gold if mode.startswith("OLD") else ups(Tl,Tg,pv,a,b,kD,beta,ds),ds)
MN=["NEW_L","NEW_S","OLD_S"]
_p=cr2bcore.closure_p
def cp(mode,Tl,Tg,rv,a,b,dg,beta):
   if mode in MN: pv=rv*Rv*Tg; return newmode(mode,Tl,Tg,pv,a,b,D/(Rv*Tg*dg),beta,gsec_p(Tg,pv,dg,beta)[0])
   return _p(mode,Tl,Tg,rv,a,b,dg,beta)
cr2bcore.closure_p=cp
_c=cr2core.closure
def cc(mode,Tl,Tg,rv,a,b,dg,beta,pure):
   if mode in MN: pv=cr2core.P0; return newmode(mode,Tl,Tg,pv,a,b,None,beta,cr2core.gsec(Tg,pv,rv,dg,beta,True)[0])
   return _c(mode,Tl,Tg,rv,a,b,dg,beta,pure)
cr2core.closure=cc
