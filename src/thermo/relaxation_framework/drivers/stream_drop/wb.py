import numpy as np
from scipy.optimize import brentq
gv,cvv,qv,qpv=1.47,955.0,2077616.0,14317.0; gl,pinf,b,cvl,ql=1.19,6.217e8,6.7212e-4,3610.0,-1177788.0
ga,cva=1.4,717.5; cpv,cpl,cpa=gv*cvv,gl*cvl,ga*cva; Rv,Ra=cpv-cvv,cpa-cva; p=101325.; D=1e-3; Pr,Sc=.7,.6
G=lambda g,cv,pi,q,qp,b_,T,P: (g*cv-qp)*T-cv*T*np.log(T**g/(P+pi)**(g-1))+b_*P+q
gvf=lambda T,P: G(gv,cvv,0,qv,qpv,0,T,P)
def psat(T,pl=None): # liquid at pl (default own psat)
    return brentq(lambda P: gvf(T,P)-G(gl,cvl,pinf,ql,0,b,T,P if pl is None else pl),1e-3,5e7)
hlg=lambda T: qv-ql+(cpv-cpl)*T-b*p
for T in(293.15,300,373.15): print('psat(%.1f)=%.1f Pa hlg %.4g'%(T,psat(T),hlg(T)))
def st(Te,Re,Ma=.15):
    c=np.sqrt(ga*Ra*Te); U=Ma*c; rho=p/Ra/Te; mu=rho*U*D/Re; k=cpa*mu/Pr; rD=mu/Sc
    Taw=Te*(1+np.sqrt(Pr)*(ga-1)/2*Ma**2)
    F=lambda S:2+.6*Re**.5*S**(1/3)
    def ys(T): x=psat(T,p)/p; return x*Ra/(x*Ra+(1-x)*Rv)     # mole->mass fraction (M=R0/R)
    def fl(T): B=ys(T)/(1-ys(T)); return np.pi*D*rD*F(Sc)*np.log1p(B)   # Sh0 ln(1+B)
    def ht(T,Ta): m=fl(T); a=m*cpv/(np.pi*D*k*F(Pr)); return m*cpv*(Ta-T)/np.expm1(a)
    Tw=brentq(lambda T: ht(T,Taw)-fl(T)*hlg(T),275,365); Tw0=brentq(lambda T: ht(T,Te)-fl(T)*hlg(T),275,365)
    Y=ys(Tw);B=Y/(1-Y);m=fl(Tw); mass=np.pi/6*D**3*1000
    print('Te %.0f Re %5d: U %.1f D/U %.3e mu %.2e | Twb %.2f (no recovery %.2f) Ys %.4f B %.4f Nu0 %.2f Sh0 %.2f mdot %.3e kg/s loss in 10D/U %.1e c_l %.0f'%(Te,Re,U,D/U,mu,Tw,Tw0,Y,B,F(Pr),F(Sc),m,m*10*D/U/mass,np.sqrt(gl*(p+pinf)*0+gl*(p+pinf)/(1/( (gl-1)*cvl*Tw/(p+pinf)+b))/(1-b/((gl-1)*cvl*Tw/(p+pinf)+b)))))
for Te in(373.15,600.):
    for Re in(100,1000,10000): st(Te,Re)
