# Step stopped at m_l'=0: limit of the residual, stopped step dt', end state, seed, rest of the step.
import math, signal; signal.alarm(110)
from pg import *
from dbl import cell_step
from scipy.optimize import brentq
P=[float(v) for v in (gl,pinf,b,cl,ql,gv,cv,qv,qpv,ca,qa,Rv,Ra)]; mp.dps=20
Gl_,Pi,B,CL,QL,GV,CV,QV,QPV,CA,QA,RV,RA=P
def S0(X):
    Vl,Ul,ml,Vg,Ug,mv,ma=X; v=Vl/ml; e=Ul/ml; pl=(Gl_-1)*(e-QL)/(v-B)-Gl_*Pi; Tl=(pl+Pi)*(v-B)/((Gl_-1)*CL); sl=CL*math.log(Tl**Gl_/(pl+Pi)**(Gl_-1))
    Tg=(Ug-mv*QV-ma*QA)/(mv*CV+ma*CA); return v,e,pl,Tl,sl,Tg,(mv*RV+ma*RA)*Tg/Vg
def muv(T,p,Y): xv=Y*RV/(Y*RV+(1-Y)*RA); return GV*CV*T+QV-T*(CV*math.log(T**GV/(xv*p)**(GV-1))+QPV)
def gliq(p,T): v=(Gl_-1)*CL*T/(p+Pi)+B; e=(p+Gl_*Pi)/(Gl_-1)*(v-B)+QL; return e+p*v-T*CL*math.log(T**Gl_/(p+Pi)**(Gl_-1))
def stop(X,C,d):
    Vl,Ul,ml,Vg,Ug,mv,ma=X; v,e,pl,Tl,sl,Tg,pg=S0(X); mg=mv+ma; Y0=mv/mg; pj=C['pj']; xv=mv*RV/(mv*RV+ma*RA)
    sg=CV*math.log(Tg**GV/(xv*pg)**(GV-1))+QPV-sl; a,g,bl,bg=C['Ul'],C['Ug'],C['Bl'],C['Bg']; Ah=a*g/(a+g); f=a*sg/(a+g); lam=Tl*f
    z=mg+ml; x=d*C['Bv']; om=(ma+x*(1-C['YB']))/(z+x); Y=1-om; dB=ma-om*z; Cg=Y*z*CV+om*z*CA
    ev=CV*Tg+QV; ea=CA*Tg+QA; k=bl*Ah/(bl+Ah)
    DT=(d*bg*(C['TBg']-Tg)+d*k*(C['TBl']-Tg)+bl*lam*ml/(bl+Ah)+(e+pj*v-ev)*ml+(C['hB']-ev+ea)*dB)/(Cg+d*(bg+k)); T=Tg+DT
    dTlg=(bl*(C['TBl']-T)-lam*ml/d)/(bl+Ah); p=(Y*RV+om*RA)*z*T/(Vl+Vg)
    if T<=0: return dict(F=1e300,Tg=T)
    s=a*bl/(a+bl); R1=1/C['UC']+Tl*sg**2/(g+s); w=s/(g+s)
    FC=Tg*(((p+pj)*v+e-muv(T,p,Y))/T-sl); F=ml/d*R1-FC-sg*w*(C['TBl']-T)
    Fd=ml/d*(1/C['UC']+Tl*sg**2/(a+g))-FC-f*dTlg      # direct form of vfc_root
    seed=gliq(p+pj,T)-muv(T,p,Y)
    return dict(F=F,Fd=Fd,Tg=T,Tl=T+dTlg,p=p,Y=Y,FC=FC,dB=dB,seed=seed/(RV*T),z=z,TI=T-FC/sg,R1=R1,Cg=Cg)
def upd(X,C,d,r):
    Vl,Ul,ml,Vg,Ug,mv,ma=X; v,e,pl,Tl0,*_=S0(X); G=(Gl_-1)/(1-B/v); dm,dV,dB,Tl,Tg=r['dm'],r['dV'],r['dB'],r['Tl'],r['Tg']
    dh=(ml-dm)*CL*(Tl-Tl0)+G*Tl0*CL/v*dV; Ul1=Ul-pl*dV+dh-e*dm; Vl1=Vl+dV-v*dm; pj=C['pj']
    E=Ul+Ug+pj*Vl+d*C['Bl']*(C['TBl']-Tl)+d*C['Bg']*(C['TBg']-Tg)+C['hB']*dB
    return [Vl1,Ul1,ml-dm,Vg+Vl-Vl1,E-Ul1-pj*Vl1,mv+dm+dB,ma-dB]
def entry(X,C,d): return cell_step(X,C,d,P,endl=True,scan=True)(X[5]+X[6],0.)[0]<0 and stop(X,C,d)['F']<=0
def dtp(X,C,d):
    lo=d
    while stop(X,C,lo)['F']<=0: lo*=.5
    return brentq(lambda q:stop(X,C,q)['F'],lo,d,xtol=1e-300,rtol=1e-14)
def mk(**k): x0,c=setup(**k); return [float(v) for v in x0],{a:float(v) for a,v in c.items()}
base=dict(sC=1e6,sl=1e4,sg=1e3,sBv=.2)
cases={'T9':dict(ag=.9999,Yv=.01,Tl=350,Tg=900,pg=1e5,pj=0,TBl=350,TBg=900,YB=.01,**base),
 'warm':dict(ag=.99995,Yv=.05,Tl=300,Tg=500,pg=1e5,pj=0,TBl=300,TBg=500,YB=.05,**base),
 'pj':dict(ag=.9999,Yv=.3,Tl=360,Tg=600,pg=2e5,pj=2e3,TBl=360,TBg=700,YB=.2,sC=1e4,sl=1e3,sg=1e2,sBv=2),
 'pure vapor':dict(ag=.9999,Yv=1,Tl=380,Tg=600,pg=1e5,pj=0,TBl=380,TBg=600,YB=1,**base),
 'dry':dict(ag=.99999,Yv=1e-4,Tl=300,Tg=320,pg=1e5,pj=0,TBl=300,TBg=320,YB=1e-4,sC=1e3,sl=1e3,sg=1e2,sBv=5),
 'hot liq faces':dict(ag=.99999,Yv=.03,Tl=345,Tg=300,pg=1e5,pj=0,TBl=370,TBg=300,YB=.02,sC=1e3,sl=1e3,sg=10,sBv=.1),
 'trace':dict(ag=1-1e-9,Yv=.01,Tl=350,Tg=400,pg=1e5,pj=0,TBl=350,TBg=400,YB=.01,**base)}
if __name__=='__main__':
  for nm,k in cases.items():
    X,C=mk(**k)
    if nm=='hot liq faces': C['Bl']*=2e4*1.0
    d=1.; mg=X[5]+X[6]; f=cell_step(X,C,d,P,endl=True,scan=True); s=stop(X,C,d); RT=RV*S0(X)[5]
    print(f"\n{nm}: start F={f(mg,0.)[0]/RT:.4g}  limit F/RvT={s['F']/RT:.8g} (direct {s.get('Fd',0)/RT:.8g}); step at m_l'/m_l0=1e-6,1e-9:",[f"{f(mg+X[2]*(1-q),X[2]*(1-q))[0]/RT:.8g}" for q in (1e-6,1e-9)])
    if not entry(X,C,d): print('  not entered'); continue
    q=dtp(X,C,d); o=stop(X,C,q); v,e,pl,Tl0,sl,Tg0,pg0=S0(X)
    mvE,maE=X[5]+X[2]+o['dB'],X[6]-o['dB']; UE=X[1]+X[4]+C['pj']*X[0]+q*C['Bl']*(C['TBl']-o['Tl'])+q*C['Bg']*(C['TBg']-o['Tg'])+C['hB']*o['dB']
    TE=(UE-mvE*QV-maE*QA)/(mvE*CV+maE*CA)
    print(f"  dt'/dt={q:.5g} Tl'={o['Tl']:.3f} Tg'={o['Tg']:.3f} TI'(1/UC=0)={o['TI']:.2f} FC/RvT={o['FC']/RT:.4g} p={o['p']:.6g} Y'={o['Y']:.5f}; EOS state from conserved: dT/T={TE/o['Tg']-1:.1e}; seed (g_l-mu_v)/RvT={o['seed']:.4f}")
    for t in (1-1e-3,1-1e-6):
        r=cell_step(X,C,q*t,P,endl=True); print(f"  dt'(1-{1-t:.0e}): m_l'/m_l0={1-r['dm']/X[2]:.3e} Tl'={r['Tl']:.3f} Tg'={r['Tg']:.3f}",end='')
    n=0; pr=None
    for i in range(4001):
        F=stop(X,C,10**(-12+12*i/4000)*d)['F']>0
        if pr is not None and F!=pr: n+=1
        pr=F
    print(f"\n  sign changes of the residual in dt' over 12 decades: {n}")
