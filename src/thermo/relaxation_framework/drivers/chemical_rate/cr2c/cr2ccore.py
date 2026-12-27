import cr2bcore, cr2core
from cr2bcore import *

def tl_flux(Tl,Tg,a,b,g):
   FT=Tl-Tg
   return FT,Tg
def block_tl(Tl,Tg,FT,FC,a,b,g):
   ds=L/Tg; Lam=Tl*ds; N=a+b+Lam*g*ds
   return (a*(b+Lam*g*ds)*FT+a*Lam*g*FC)/N,(a*g*ds*FT+g*(a+b)*FC)/N

_orig_p=cr2bcore.closure_p
def closure_p_new(mode,Tl,Tg,rv,a,b,dg,beta):
   if mode=="TL":
      pvg=rv*Rv*Tg; FC=Rv*Tg*np.log(psat(Tg)/pvg); g,_=gsec_p(Tg,pvg,dg,beta)
      return block_tl(Tl,Tg,Tl-Tg,FC,a,b,g)
   return _orig_p(mode,Tl,Tg,rv,a,b,dg,beta)
cr2bcore.closure_p=closure_p_new

_orig=cr2core.closure
def closure_new(mode,Tl,Tg,rv,a,b,dg,beta,pure):
   if mode=="TL":
      pvg=cr2core.P0 if pure else rv*Rv*Tg; FC=Rv*Tg*np.log(psat(Tg)/pvg)
      g,_=cr2core.gsec(Tg,pvg,rv,dg,beta,pure)
      return block_tl(Tl,Tg,Tl-Tg,FC,a,b,g)
   return _orig(mode,Tl,Tg,rv,a,b,dg,beta,pure)
cr2core.closure=closure_new

MODES=["DIAG","FULL","TL"]
def work4(job):
   kind,case,sig,dxmm,alpha,opt,tend=job
   if case in ("D","E"): return cr2core.work2(job)
   return cr2bcore.work3(job)
