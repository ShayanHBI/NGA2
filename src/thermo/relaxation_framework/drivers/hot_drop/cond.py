import numpy as np
from scipy.optimize import brentq
import importlib.util
gv,cvv,qv,qpv=1.47,955.0,2077616.0,14317.0; gl,pinf,b,cvl,ql,qpl=1.19,3.54e8,4.2194e-4,3610.0,-1177788.0,-386.187
ga,cva=1.4,717.5; cpv,cpl,cpa=gv*cvv,gl*cvl,ga*cva; Rv,Ra=cpv-cvv,cpa-cva; p=101325.; D=1e-3; Pr,Sc=.7,.6
G=lambda g,cv,pi,q,qp,b_,T,P:(g*cv-qp)*T-cv*T*np.log(T**g/(P+pi)**(g-1))+b_*P+q
psat=lambda T:brentq(lambda P:G(gv,cvv,0,qv,qpv,0,T,P)-G(gl,cvl,pinf,ql,qpl,b,T,p),1e-3,5e7)
L=lambda T:qv-ql+(cpv-cpl)*T-b*p
mu=lambda T:(T**1.5)/(T+110.4)
ys=lambda T:(lambda x:x*Ra/(x*Ra+(1-x)*Rv))(psat(T)/p)
print('psat(300,373.15)',psat(300),psat(373.15))
def film(T,Ti,r=.5):
    Y=ys(T);Tf=T+r*(Ti-T);Yf=Y*(1-r);return Y,Tf,Yf,(1-Yf)*cpa+Yf*cpv,p/((1-Yf)*Ra+Yf*Rv)/Tf
def wb(Ti,Re,CM,pr=False):
    ReM=lambda Tf:Re*mu(Ti)/mu(Tf)
    def rates(T):
        Y,Tf,Yf,cpf,rf=film(T,Ti);rm=ReM(Tf);BM=Y/(1-Y);BH=cpf*(Ti-T)/L(T)
        Sh=(2+CM*rm**.5*Sc**(1/3))/(1+BM)**.7;Nu=(2+.57*rm**.5*Pr**(1/3))/(1+BH)**.7
        # fluxes in units of mu_f/D : mass Sh*BM/Sc ; heat cp*Nu*dT/Pr (cp of k_f = cp_a as in the code)
        return Sh*BM/Sc,cpa*Nu*(Ti-T)/Pr/L(T),Nu,Sh,BM,BH,rm,Tf,Y
    T=brentq(lambda T:rates(T)[0]-rates(T)[1],276,366);return T,rates(T)
for Ti in (373.15,600.,800.,1000.):
  for Re in (100,1000):
    for CM in (.57,.87):
      T,r=wb(Ti,Re,CM);U=.15*np.sqrt(ga*Ra*Ti);ri=p/Ra/Ti;mf=ri*U*D/Re*mu(r[7])/mu(Ti)
      md=np.pi*D*mf*r[0]; dR=md/(np.pi*D**2*1000)*20*D/U
      print('T%5.0f Re%5d CM%.2f Twb %.1f Ys %.3f BM %.3f BH %.3f ReM %.0f Nu %.2f Sh %.2f | U %.1f D/U %.2e retreat(20 D/U)/dx10 %.1e  mass lost %.1e'%(Ti,Re,CM,T,r[8],r[4],r[5],r[6],r[2],r[3],U,D/U,dR/(D/10),6*dR/D))
