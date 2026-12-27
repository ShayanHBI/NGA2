# complete condensation near the switch: state vfc_condU against the acceptance conditions; and the residual at m_l'=0
import signal; signal.alarm(100)
import math
from pg import *
from dbl import cell_step
from scipy.optimize import brentq
P=[float(v) for v in (gl,pinf,b,cl,ql,gv,cv,qv,qpv,ca,qa,Rv,Ra)]; mp.dps=20
def one(ag,pj=0.,pg=1e5,Yv=.6,Tl=300,Tg=340,YB=.7):
    x0,c=setup(ag=ag,Yv=Yv,Tl=Tl,Tg=Tg,pg=pg,pj=pj,TBl=Tl,TBg=Tg,YB=YB); X=[float(v) for v in x0]; C={a:float(v) for a,v in c.items()}
    r=cell_step(X,C,1.,P,endl=True)
    if not r['vanish']: return f"survives, m_g/m_g0={r['r']:.4g} p_g={r['pg']:.5g}"
    ma,mg=X[6],X[5]+X[6]; tl=ma/(C['Bv']*C['YB'])*(1+1e-12)
    dt=brentq(lambda d:cell_step(X,C,d,P,endl=True,only0=True),tl,1.); o=cell_step(X,C,dt,P,endl=True,scan=True)(0.,-mg)[1]
    U=X[1]+X[4]-pj*X[3]+dt*C['Bl']*(C['TBl']-o[2])+dt*C['Bg']*(C['TBg']-o[3])+C['hB']*ma
    pe,Te,ve,ee,se=liq([mpf(1),mpf(U),mpf(X[2]+mg)]); pv=pe-pj
    if pv<=0: return f"dt'/dt={dt:.4f} p_l-p_j={float(pv):.5g} REJECTED"
    muv=gv*cv*Te+qv-Te*(cv*log(Te**gv/pv**(gv-1))+qpv); d=(muv-(ee+pe*ve-Te*se))/(Rv*Te)
    return f"dt'/dt={dt:.4f} p_l-p_j={float(pv):.5g} step p_g'={o[4]:.5g} (mu_v-mu_l)/RvT={float(d):.4f}", 'accepted' if d>=0 else 'SEED GROWS'
for ag in (1e-5,3e-5,4e-5,4.2e-5,4.25e-5,4.3e-5,4.35e-5): print(ag,one(ag))
for ag in (1e-5,6e-5,8e-5,8.6e-5,9e-5): print('pj=2e3 2 bar',ag,one(ag,2e3,2e5,.9,320,360,.95))
x0,c=setup(ag=.9999,Yv=.01,Tl=350,Tg=900,pg=1e5,pj=0,TBl=350,TBg=900,YB=.01,sC=1e6,sl=1e4,sg=1e3,sBv=.2); X=[float(v) for v in x0]; C={a:float(v) for a,v in c.items()}
f=cell_step(X,C,1.,P,endl=True,scan=True); mg=X[5]+X[6]; print("m_l'->0: residual/RvT", [round(f(mg+X[2]*(1-e),X[2]*(1-e))[0]/float(Rv*900),6) for e in (.1,1e-3,1e-6,1e-9)])
