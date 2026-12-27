"""Vectorised: hot.py plane, then the 2x2 block P (J=P X, J=(Q_l,m), X=(1/Tg-1/Tl, F_C/Tg)) from the BFGS update of the block built with positive conductances."""
import numpy as np
from hot import RV,GV,CV,QV,cp,f
from evap import QPV,RA,B,CL,QL,Pi,Gl_
bern=lambda z: np.where(abs(z)>1e-8,z/np.where(abs(z)>1e-8,np.expm1(np.clip(z,-600,600)),1),1-z/2)
xof=lambda Y:Y*RV/(Y*RV+(1-Y)*RA)
def liq(p,T): v=(Gl_-1)*CL*T/(p+Pi)+B; e=(p+Gl_*Pi)/(Gl_-1)*(v-B)+QL; return e+p*v,CL*np.log(T**Gl_/(p+Pi)**(Gl_-1))
svap=lambda T,pv: CV*(GV*np.log(T)-(GV-1)*np.log(pv))+QPV
def plane(Tl,Tg,Y,p,kap,Ul,Ug,eps=1.):
    pv=xof(Y)*p; hl,sl=liq(p,Tl); ds=svap(Tg,pv)-sl; Lg=cp*Tg+QV-hl; FC=Tg*ds-Lg; K=2*eps/(2-eps)/np.sqrt(2*np.pi*RV)
    b=lambda m:Ug*bern(m*cp/Ug); TI=lambda m:(Ul*Tl+b(m)*Tg-m*(QV-hl))/(Ul+b(m)+m*cp); A=lambda T:T*(svap(T,pv)-sl)-(cp*T+QV-hl)
    def g(m):
        T=TI(m); ok=(T>100)&(T<5000)&(Ul+b(m)+m*cp>0); T=np.where(ok,T,300.); y=-(1-Y)*np.expm1(-np.clip(m/kap,-500,500))+Y
        return np.where(ok,m-K/np.sqrt(T)*(pv*np.exp(np.clip(A(T)/(RV*T),-600,300))-p*xof(np.clip(y,0,1))),np.where(m>0,1e30,-1e30))
    s=np.where(g(0*Tl)<0,1.,-1.); a=0*Tl; d=np.full_like(Tl,1e-12)
    for _ in range(80): go=g(s*d)*s<0; a=np.where(go,d,a); d=np.where(go,2*d,d)
    for _ in range(70): h=.5*(a+d); lo=g(s*h)*s<0; a=np.where(lo,h,a); d=np.where(lo,d,h)
    m=s*.5*(a+d); T=TI(m); Ql=Ul*(Tl-T); Qg=b(m)*(Tg-T); X=np.stack([1/Tg-1/Tl,FC/Tg]); J=np.stack([Ql,m]); sig=(J*X).sum(0)
    chk=Ql*(1/T-1/Tl)+Qg*(1/T-1/Tg)+m*(A(T)/T+cp*(T/Tg-1-np.log(T/Tg))); scale=abs(Ql*(1/T-1/Tl))+abs(Qg*(1/T-1/Tg))+abs(m*A(T)/T)
    AI=A(T); UC=np.where(abs(AI)>1e-9,m/AI,0); b0=b(m); S=Tl*UC*ds*ds; den=Ul+b0+S
    P0=np.array([[Ul*(b0+S)/den*Tl*Tg,Tl*Ul*UC*ds/den*Tg],[Tl*Ul*UC*ds/den*Tg,UC*(Ul+b0)/den*Tg]])   # rates over the diagonal C
    PX=np.einsum('ijk,jk->ik',P0,X); q=(X*PX).sum(0); P=P0+np.einsum('ik,jk->ijk',J,J)/sig-np.einsum('ik,jk->ijk',PX,PX)/q
    r=np.array([[P[0,0]/(Tl*Tg),P[0,1]/Tg],[P[1,0]/(Tl*Tg),P[1,1]/Tg]]); return dict(m=m,T=T,Ql=Ql,sig=sig,err=abs(sig-chk)/scale,UC=UC,P=P,P0=P0,X=X,J=J,ds=ds,r=r,res=abs(g(m))/abs(m))
if __name__=="__main__":
    d=1e-4
    for a,b in ((300,340),(330,400),(350,600),(350,900),(350,1800)): r=plane(*[np.array([float(v)]) for v in (a,b,.01,1e5,3e-5/d,.65/d,.03/d)]); print(a,b,"m %.4f T_I %.2f"%(r["m"][0],r["T"][0]))
    N=200000; g=np.random.default_rng(1); u=g.uniform; Tl=u(280,450,N); Tg=np.exp(u(np.log(280),np.log(2000),N)); Y=np.minimum(10**u(-6,0,N),.9999); p=10**u(4.7,6.7,N); L=10**u(-7,-3,N)
    r=plane(Tl,Tg,Y,p,3e-5/L*10**u(-.5,.5,N),.65/L*10**u(-1.5,1.5,N),.03/L*10**u(-.5,.5,N)*(Tg/300)**.7)
    P,X,J=r["P"],r["X"],r["J"]; print("states",N,"evaporating",(r["m"]>0).sum(),"residual/m 99.9 %% %.0e"%np.quantile(r["res"],.999),"| entropy identity max %.0e"%r["err"].max(),"| production min",r["sig"].min(),"| UC<0:",(r["UC"]<0).sum())
    n=np.sqrt(P[0,0]*P[1,1]); det=P[0,0]*P[1,1]-P[0,1]**2; print("P X = J: %.0e"%np.max(abs(np.einsum('ijk,jk->ik',P,X)-J)/(abs(J)+1e-300)*(abs(J)>1e-12*abs(J).max(0))),"| P11,P22 min",P[0,0].min(),P[1,1].min(),"| scaled det min %.1e"%(det/n**2).min())
    a=(P[0,1]/P[1,1])/(Tl*r["ds"]); print("as conductances: P12<0:",(P[0,1]<0).sum(),"a=Ul/(Ul+Ug) outside 0..1:",((a<0)|(a>1)).sum())
    q=(abs(Tg-Tl)<20); R=np.abs(P-r["P0"])/np.abs(r["P0"]); print("change against the linear block for |Tg-Tl|<20 K, median/99 %%: %.3f %.3f"%(np.median(R[:,:,q]),np.quantile(R[:,:,q],.99)))
