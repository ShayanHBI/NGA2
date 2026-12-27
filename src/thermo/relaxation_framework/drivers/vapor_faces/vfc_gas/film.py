# Upsilon_C at any p_v^e: one scalar equation for the mass flux at the plane (heat balance + kinetics + diffusion with Stefan flow)
import math
from evap import P,muv,gliq,RV,RA,GV,CV,QV,QPV,CA,B,CL,QL,Pi,Gl_
from scipy.optimize import brentq
def liqst(p,T):
    v=(Gl_-1)*CL*T/(p+Pi)+B; e=(p+Gl_*Pi)/(Gl_-1)*(v-B)+QL; return e+p*v,CL*math.log(T**Gl_/(p+Pi)**(Gl_-1))
def svap(T,pv): return CV*math.log(T**GV/pv**(GV-1))+QPV
xof=lambda Y:Y*RV/(Y*RV+(1-Y)*RA)
def Yof(x): return x*RA/(x*RA+(1-x)*RV)
def psat(T,p):
    h,s=liqst(p,T); return math.exp(((GV*CV*math.log(T)+QPV)-(GV*CV*T+QV-(h-T*s))/T)/((GV-1)*CV))
def film(Tl,Tg,Y,p,kap,Ul,Ug,eps):
    pv=xof(Y)*p; h,s=liqst(p,Tl); ds=svap(Tg,pv)-s; Lg=GV*CV*Tg+QV-h; FC=Tg*ds-Lg
    K=2*eps/(2-eps)/math.sqrt(2*math.pi*RV*Tg); U=Ul+Ug
    TI=lambda m:Tg+(Ul*(Tl-Tg)-Tl*ds*m)/U
    FI=lambda m:FC+ds*(TI(m)-Tg)
    pe=lambda m:pv*math.exp(FI(m)/(RV*TI(m)))
    YI=lambda m:1-(1-Y)*math.exp(-m/kap)
    def g(m):
        y=YI(m); return m-K*(pe(m)-(p*xof(y) if y>0 else 0.))
    D0=FI(0.); mm=D0*U/(Tl*ds*ds); m=brentq(g,min(0,mm),max(0,mm),xtol=1e-18,rtol=1e-13)
    F=FI(m); UC=m/F
    # plane model without linearization: p_sat(T_I), kinetics at T_I, latent heat h_v(T_I)-h_l
    def TIx(m): return brentq(lambda T:Ul*(Tl-T)+Ug*(Tg-T)-m*(GV*CV*T+QV-h),50,5000)
    def gx(m):
        T=TIx(m); y=YI(m); return m-2*eps/(2-eps)/math.sqrt(2*math.pi*RV*T)*(psat(T,p)-(p*xof(y) if y>0 else 0.))
    a,b_=-1e-9,1e-9; s0=gx(0.)
    if s0<0:
        b_=1e-9
        while gx(b_)<0: b_*=2
        mx=brentq(gx,b_/2 if b_>1e-9 else 0,b_,rtol=1e-12)
    else:
        a=-1e-9
        while gx(a)>0: a*=2
        mx=brentq(gx,a,a/2 if a<-1e-9 else 0,rtol=1e-12)
    # present rule: secants with p_v^e at T_g
    pe0=pv*math.exp(FC/(RV*Tg)); xe=pe0/p; Uk=K*(pe0-pv)/FC; old=None
    if xe<1: Udf=kap*(Yof(xe)-Y)/FC; Uo=1/(1/Uk+1/Udf)
    else: Uo=None
    rate=lambda Uc:D0/(1/Uc+Tl*ds*ds/U)
    Yc=Yof(xe) if xe<1 else 1.; cl_=rate(1/(1/Uk+FC/(kap*(Yc-Y)))) if Yc>Y or FC<0 else None
    return dict(m=m,UC=UC,TI=TI(m),xeI=pe(m)/p,YI=YI(m),mx=mx,xe=xe,mold=rate(Uo) if Uo else None,mkin=rate(Uk),mclamp=cl_,ratecheck=rate(UC)/m-1,Ukin=Uk)
if __name__=='__main__':
    print('psat(300,350,373)=',[round(psat(T,1e5)) for T in (300,350,373.15)])
    d=1e-4; kap=3e-5/d; Ul=.65/d; Ug=.03/d
    f=lambda v:'   --   ' if v is None else f'{v:8.4f}'
    print('m [kg/m2s]:  Tl Tg Y eps | x_e(Tg) x_e(TI) | new  nonlinear plane | present  clamp Ye=1  kinetic alone | TI Y_I')
    for Tl,Tg,Y,eps in [(300,340,.01,1),(300,360,.01,1),(300,375,.01,1),(330,400,.01,1),(350,600,.01,1),(350,900,.01,1),(300,400,.3,1),(300,300,.6,1),(372,374,.5,1),(374,374,.5,1),(380,375,.5,1),(380,375,.99,1),(380,375,.99,.04),(380,375,1-1e-9,1),(380,375,1.,1),(350,380,1.,1)]:
        r=film(Tl,Tg,Y,1e5,kap,Ul,Ug,eps); print(f"{Tl} {Tg} {Y:.4g} {eps} | {r['xe']:9.3g} {r['xeI']:7.4f} | {f(r['m'])} {f(r['mx'])} | {f(r['mold'])} {f(r['mclamp'])} {f(r['mkin'])} | {r['TI']:.2f} {r['YI']:.4f}  {r['ratecheck']:.0e}")
    print('continuity across x_e(T_I)=1 and in Y->1: m for T_l steps, Y=.5, T_g=375, Ul,Ug x1e3')
    for T in (372,373,373.5,374,375,377): r=film(T,375,.5,1e5,kap,Ul*1e3,Ug*1e3,1); print(T,f"xe(TI)={r['xeI']:.4f} m={r['m']:.4f} UC={r['UC']:.4e} nonlinear {r['mx']:.4f} | xe(Tg)={r['xe']:.3f} present {f(r['mold'])} clamp {f(r['mclamp'])} kin {f(r['mkin'])}")
