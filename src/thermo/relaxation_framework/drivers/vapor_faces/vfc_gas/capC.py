# Receiver cap with C on: h = sum of received conductances. Worst owners (Y_o'=0 or 1), sub-steps, complete evaporation, hold of m_g'.
import math
from evap import P,S0,mk,upd,stop,dtp,entry,GV,CV,QV,QPV,RV,RA,CA,QA
from dbl import cell_step
from scipy.optimize import brentq
def D0(X,C):                      # right side of vfc_root at the start state
    v,e,pl,Tl,sl,Tg,pg=S0(X); mv,ma=X[5],X[6]; xv=mv*RV/(mv*RV+ma*RA); sv=CV*math.log(Tg**GV/(xv*pg)**(GV-1))+QPV
    return (pl*v+e-(GV*CV*Tg+QV))+Tg*(sv-sl)+C['Ul']*(sv-sl)/(C['Ul']+C['Ug'])*(Tl-Tg),Tg
def cap(X,C,dt,HF,new=True):
    mg=X[5]+X[6]; b=math.exp(-dt*C['Bv']/mg); d,Tg=D0(X,C); chi=min(1.,math.exp(d/(RV*Tg))) if new else 1.
    return min(HF,chi*b*mg),chi,b
def substep(X,C,d,left,h,Y0,hold=True):
    mg=X[5]+X[6]; end=cell_step(X,C,d,P,endl=True,scan=True); held=False
    if h>0 and hold and end(mg,0.)[0]>0:            # condensing: bound on m_g'
        def c(z):
            r=end(z,z-mg)
            x=d*C['Bv']; om=(x*(1-C['YB'])+X[6])/(z+x); f=h*math.exp(C['Bv']*left/z)
            return min((1-om)*z-Y0*f,om*z-(1-Y0)*f)
        if c(mg)<-1e-15*mg: raise RuntimeError('start violates')
        lo=mg
        while lo>1e-12*mg and c(lo)>0: lo*=.9
        zb=brentq(c,lo,mg,rtol=1e-14) if c(lo)<0 and c(mg)>0 else (mg if c(mg)<=0 else lo)
        if end(zb,zb-mg)[0]>=0: held=True; q=end(zb,zb-mg)[1]; r=dict(vanish=False,z=q[0],Y=q[1],Tl=q[2],Tg=q[3],pg=q[4],dV=q[5],dm=q[7],dB=q[8])
    if not held: r=cell_step(X,C,d,P,endl=True)
    if r['vanish']: return None,r,held
    return upd(X,C,d,r),r,held
def step(X,C,dt,h,n=1,hold=True):
    Y0=X[5]/(X[5]+X[6]); nh=0
    for i in range(n):
        X,r,held=substep(X,C,dt/n,dt*(n-1-i)/n,h,Y0,hold); nh+=held
        if X is None: return None,nh
    return X,nh
def line(nm,k,HFr,ns=(1,8),**ch):
    X,C=mk(**k); 
    for a,v in ch.items(): C[a]=C[a]*v if a!='TBl' else v
    mg=X[5]+X[6]; Y0=X[5]/mg; HF=HFr*mg; cond=D0(X,C)[0]<0
    for n in ns:
        ho,_,b=cap(X,C,1.,HF,False); hn,chi,_=cap(X,C,1.,HF); out=[]
        for h,hold in ((ho,False),(hn,False),(hn,True)):
            Xe,nh=step(X,C,1.,h,n,hold)
            if Xe is None: out.append(' gas vanishes '); continue
            out.append(f"{(Xe[5]-Y0*h)/mg:+.4f} {(Xe[6]-(1-Y0)*h)/mg:+.4f} dm={ (X[2]-Xe[2])/mg:+.4f} held {nh}")
        print(f"{nm:26s} n={n} chi={chi:.4f} beta={b:.4f} h/mg {ho/mg:.3f}->{hn/mg:.3f} | "+' | '.join(out))
if __name__=='__main__':
    print('(m_v+ , m_a+)/m_g0 for worst owners Y_o=0, Y_o=1:   old cap | new cap, no hold | new cap + hold')
    b=dict(ag=.5,Yv=.6,Tl=300,Tg=340,pg=1e5,pj=0,TBl=300,TBg=340,YB=.6,sC=1000,sBv=.2)
    line('strong condensation',b,5); line('no own vapor faces',{**b,'sBv':0},5); line('own faces, dry YB=0',{**b,'YB':0,'sBv':1},5)
    e=dict(ag=.5,Yv=.0425*0.62/(.0425*.62+.9575),Tl=300,Tg=300,pg=1e5,pj=0,TBl=300,TBg=300,YB=.02,sC=1000,sBv=.2)
    line('near equilibrium',e,5); line('same, liquid faces cool',e,5,Bl=1e3,TBl=280)
    line('evaporating',dict(ag=.5,Yv=.01,Tl=330,Tg=360,pg=1e5,pj=0,TBl=330,TBg=360,YB=0,sC=100,sBv=1),5)
    line('pj>0, 2 bar',dict(ag=.3,Yv=.8,Tl=320,Tg=370,pg=2e5,pj=2e3,TBl=320,TBg=370,YB=.5,sC=1000,sBv=.5),5)
    line('small demand h=.1',b,.1)
    # complete evaporation: split weights
    X,C=mk(ag=.9999,Yv=.01,Tl=350,Tg=900,pg=1e5,pj=0,TBl=350,TBg=900,YB=1,sC=1e6,sl=1e4,sg=1e3,sBv=1.); X[2]*=1
    mg=X[5]+X[6]; q=dtp(X,C,1.); o=stop(X,C,q); ma=X[6]-o['dB']; m1=mg+X[2]; y=(1-ma/m1); y2=(m1*y+(1-q)*C['Bv'])/(m1+(1-q)*C['Bv'])
    print(f"complete evaporation: dt'/dt={q:.3f} m_l0/mg0={X[2]/mg:.3f}; m_a end/m_a0={(1-y2)*m1/X[6]:.5f}  1/(1+x3)={1/(1+C['Bv']/mg):.5f}  exp(-x3)={math.exp(-C['Bv']/mg):.5f}")
    x=1.; print('limit m_l0<<m_g0, split a=b=1/2: weight',1/(1+x/2)**2,' 1/(1+x3)',1/(1+x),' e^-x3',math.exp(-x))
    # T_g of a receiver that gives vapor to a hotter neighbour
    for ca_,nm in ((None,'EOS pair'),):
        r=CV/(GV*CV-(CA+RA)); print(f"T_g+ > 0 for full exchange needs (T_r+T_o)/2 < {r:.2f} T_g'; cp_v={GV*CV:.0f} cp_a={CA+RA:.0f}")
        for To in (400,1000,1500): 
            Tb=(300+To)/2; print(To,'T_g+ after full exchange of pure vapor at 300 K:',round((CV*300-(GV*CV-CA-RA)*Tb)/CA,1))
    # vfc_condlim: does a held receiver keep its gas
    kk=dict(ag=3e-5,Yv=.6,Tl=300,Tg=340,pg=1e5,pj=0,TBl=300,TBg=340,YB=.7); line('gas would vanish',kk,5)
