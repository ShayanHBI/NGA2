import signal; signal.alarm(100)
from pg import *
mp.dps=30
for nm,kw in (('cond .01',dict(ag=.01,Yv=.6,Tl=300,Tg=340,pg=1e5,pj=0,TBl=300,TBg=340,YB=.7)),('bubble',dict(ag=1e-3,Yv=.5,Tl=380,Tg=370,pg=1.5e5,pj=2e3,TBl=385,TBg=365,YB=.4,sC=100,sBv=1))):
    x0,c=setup(**kw)
    for dt in ('1e-5','1e-6','1e-7'):
        s=start(x0,c,mpf(dt)); s['endl']=True; A=solve(s,'A'); F=solve(s,'F'); print(nm,'dt',dt,'dm/m_g0',N(F['r']-1,5),'rel. diff V6 vs new',N((A['r']-F['r'])/(F['r']-1),4),flush=True)
