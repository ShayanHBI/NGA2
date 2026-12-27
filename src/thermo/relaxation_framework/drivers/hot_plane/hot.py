"""Plane with hot gas: nonlinear plane (latent heat, saturation, kinetics at T_I; Stefan flow in heat and vapor film), then secant conductances for the block cr_block.
Q_l=Ul(Tl-TI); Qg=m cpv (Tg-TI)/(exp(m cpv/Ug)-1); Q_l+Qg=m L_I, L_I=h_v(TI)-h_l(Tl); m=K(TI)(pv exp(A_I/(Rv TI))-x(Y_I)p); A_I=TI(s_v(TI,pv)-s_l)-L_I."""
import sys,math,numpy as np; sys.path.insert(0,"/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/vapor_faces/vfc_gas"); sys.dont_write_bytecode=True
import os; _w=os.getcwd(); os.chdir(sys.path[0]); import film as f; os.chdir(_w)
from film import RV,GV,CV,QV
from scipy.optimize import brentq
from multiprocessing import Pool
cp=GV*CV
def bern(z): return z/math.expm1(z) if abs(z)>1e-10 else 1-z/2
def plane(Tl,Tg,Y,p,kap,Ul,Ug,eps=1.):
    pv=f.xof(Y)*p; hl,sl=f.liqst(p,Tl); svg=f.svap(Tg,pv); ds=svg-sl; Lg=cp*Tg+QV-hl; FC=Tg*ds-Lg
    LI=lambda T:cp*T+QV-hl; AI=lambda T:T*(f.svap(T,pv)-sl)-LI(T); Qg=lambda T,m:Ug*bern(max(min(m*cp/Ug,600),-600))*(Tg-T)
    def TI(m):                      # heat balance of the plane at given m, linear in T
        b=Ug*bern(max(min(m*cp/Ug,600),-600)); return (Ul*Tl+b*Tg-m*(QV-hl))/(Ul+b+m*cp)
    def g(m):
        T=TI(m); y=1-(1-Y)*math.exp(-m/kap)
        if not 150<T<4000: return math.copysign(1e30,-m)
        a=min(AI(T)/(RV*T),300); return m-2*eps/(2-eps)/math.sqrt(2*math.pi*RV*T)*(pv*math.exp(a)-(p*f.xof(y) if y>0 else 0.))
    s=g(0.); d=1e-7*(1 if s<0 else -1); a=0.
    while g(d)*s>0: a=d; d*=1.6
    m=brentq(g,min(a,d),max(a,d),xtol=1e-16,rtol=1e-12); T=TI(m); Ql=Ul*(Tl-T); qg=Qg(T,m)
    sig=Ql*(1/Tg-1/Tl)+m*FC/Tg; chk=Ql*(1/T-1/Tl)+qg*(1/T-1/Tg)+m*(AI(T)/T+cp*(T/Tg-1-math.log(T/Tg)))
    Fl=FC+ds*(T-Tg); Ugs=(Tl*ds*m-Ql)/(Tg-T) if abs(Tg-T)>1e-9 else Ug; UCs=m/Fl if Fl!=0 else 0.
    # block with the secants, start rates
    S=Tl*UCs*ds*ds; den=Ul+Ugs+S; ql=Ul*(Ugs+S)/den*(Tl-Tg)+Tl*Ul*UCs*ds/den*FC; mb=Ul*UCs*ds/den*(Tl-Tg)+UCs*(Ul+Ugs)/den*FC
    return dict(m=m,T=T,Ql=Ql,qg=qg,sig=sig,err=abs(sig-chk)/(abs(Ql*(1/T-1/Tl))+abs(qg*(1/T-1/Tg))+abs(m*AI(T)/T)+1e-300),Ugs=Ugs,UCs=UCs,e1=abs(ql-Ql)/max(abs(Ql),abs(qg)),e2=abs(mb-m)/abs(m),FC=FC)
def one(x):
    try: return x,plane(*x)
    except Exception as e: return x,repr(e)
if __name__=="__main__":
    d=1e-4; print("Tl Tg | m: linear block (now)  film.py nonlinear  this | T_I  Ug*/Ug  UC*")
    for Tl,Tg in ((300,340),(330,400),(350,600),(350,900),(350,1800)):
        r=plane(Tl,Tg,.01,1e5,3e-5/d,.65/d,.03/d); q=f.film(Tl,Tg,.01,1e5,3e-5/d,.65/d,.03/d,1.); print(Tl,Tg,"| %.4f %.4f %.4f | %.2f %.3f %.3e"%(q["m"],q["mx"],r["m"],r["T"],r["Ugs"]/(.03/d),r["UCs"]))
    g=np.random.default_rng(1); N=20000; X=[]
    for _ in range(N):
        Tl=g.uniform(280,450); Tg=math.exp(g.uniform(math.log(280),math.log(2000))); Y=min(10**g.uniform(-6,0),.9999); p=10**g.uniform(4.7,6.7); L=10**g.uniform(-7,-3); X.append((Tl,Tg,Y,p,3e-5/L*10**g.uniform(-.5,.5),.65/L*10**g.uniform(-1.5,1.5),.03/L*10**g.uniform(-.5,.5)*(Tg/300)**.7))
    with Pool(4) as pool: R=pool.map(one,X,chunksize=200)
    bad=[r for r in R if isinstance(r[1],str)]; R=[r for r in R if not isinstance(r[1],str)]; G=lambda k:np.array([r[1][k] for r in R])
    print("states",len(R),"no solution",len(bad),bad[:2]); print("identity of the entropy production, max rel %.1e; production<0: %d"%(G("err").max(),(G("sig")<0).sum())); print("block with secants gives Q_l, m to %.1e %.1e"%(np.nanmax(G("e1")),np.nanmax(G("e2"))))
    u,c=G("Ugs"),G("UCs"); m=G("m"); Tg=np.array([r[0][1] for r in R]); Tl=np.array([r[0][0] for r in R]); T=G("T")
    print("Ug*<0:",(u<0).sum()," UC*<0:",(c<0).sum()," of evaporating",(m>0).sum(),"condensing",(m<0).sum())
    for n,b in (("Ug*<0",u<0),("UC*<0",c<0)):
        if b.any(): print(n,": evaporating",(b&(m>0)).sum(),"Tg-Tl range",(Tg-Tl)[b].min().round(1),(Tg-Tl)[b].max().round(1),"T_I between the cells:",(b&((T-Tl)*(T-Tg)<0)).sum())
