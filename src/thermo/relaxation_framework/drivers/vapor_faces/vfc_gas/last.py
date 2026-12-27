import signal; signal.alarm(110)
import sys, math
from pg import *
from dbl import cell_step
from scipy.optimize import brentq
P=[float(v) for v in (gl,pinf,b,cl,ql,gv,cv,qv,qpv,ca,qa,Rv,Ra)]
def fl(kw): x0,c=setup(**kw); return x0,c,[float(v) for v in x0],{a:float(v) for a,v in c.items()}
w=sys.argv[1]
ev=dict(ag=.999,Yv=1e-2,Tl=330,Tg=600,pg=1e5,pj=0,TBl=330,TBg=600,YB=1e-2,sBv=.2)
E6={**ev,'sC':1e3,'sl':1e2,'sg':10}; E7={**ev,'sC':1e12,'sl':1e12,'sg':1e10}
if w=='steady':
    kw=dict(ag=.5,Yv=.05,Tl=300,Tg=340,pg=1e5,pj=0,TBl=302,TBg=345,YB=.02); mp.dps=40
    x0,c,X,C=fl(kw); r=solve(start(x0,c,mpf(1e10)),'F'); d=cell_step(X,C,1e10,P); print('steady dt x1e10: rel diff r',N(abs(d['r']/r['r']-1),2),'dm',N(abs(d['dm']/(r['z']-start(x0,c,mpf(1))['mg'])-1),2))
if w in('E6','E7'):
    mp.dps=25; x0,c,X,C=fl(globals()[w]); s=start(x0,c,mpf(1)); mg=float(s['mg'])
    a=cell_step(X,C,1.,P); e=cell_step(X,C,1.,P,endl=True); print(w,'m_l0/m_g0',X[2]/mg)
    for n,r in(('liquid frozen   ',a),('liquid end mass ',e)): print('  ',n,{k:round(r[k],6) for k in('r','Y','Tl','Tg','pg')})
    # EOS root near: bisect G_D in a narrow bracket around the end-mass root
    lo,hi=mpf(e['z'])*mpf('.98'),mpf(e['z'])*mpf('1.02')
    try:
        gl_,gh=G(s,lo,'D'),G(s,hi,'D')
        if gl_*gh<0:
            for _ in range(22):
                m=(lo+hi)/2
                if G(s,m,'D')*gl_>0: lo=m
                else: hi=m
            o=G(s,lo,'D',True); print('   EOS             ',N(lo/s['mg'],7),N(o[1],6),N(o[2],8),N(o[3],8),N(o[4],8))
        else: print('   EOS: no sign change in +-2 %',N(gl_,3),N(gh,3))
    except Exception as x: print('   EOS inner failed',repr(x)[:80])
    end=cell_step(X,C,1.,P,scan=True); v=[]
    for i in range(400):
        z=mg*math.exp(-20+26*i/399); g=end(z,z-mg)[0]
        if abs(g)<1e299: v.append((z/mg,g))
    print('   finite range z/mg',v[0][0],v[-1][0],'non-monotone steps',sum(v[i+1][1]<=v[i][1] for i in range(len(v)-1)),'sign changes',sum((v[i][1]>0)!=(v[i+1][1]>0) for i in range(len(v)-1)))
if w=='vap':
    mp.dps=20; kw=dict(ag=.01,Yv=.99,Tl=300,Tg=340,pg=1e5,pj=0,TBl=300,TBg=340,YB=.99,sC=1e6,sl=1e6,sg=1e5)
    x0,c,X,C=fl(kw); n=int(sys.argv[3])
    try: o=sub(x0,c,sys.argv[2],n)
    except TypeError: o='no state after a sub-step (T<=0)'
    print('Y_v=.99, planes x1e3',sys.argv[2],'N',n,o)
if w=='cond':
    mp.dps=20
    for ag in (1e-5,2e-5,3e-5,3.5e-5,4e-5,4.5e-5,5e-5,6e-5,1e-4):
        x0,c,X,C=fl(dict(ag=ag,Yv=.6,Tl=300,Tg=340,pg=1e5,pj=0,TBl=300,TBg=340,YB=.7)); r=cell_step(X,C,1.,P)
        if not r['vanish']: print(ag,'survives m_g/m_g0',r['r'],'p_g',r['pg']); continue
        ma=X[6]; tl=ma/(C['Bv']*C['YB'])*(1+1e-12); f=lambda dt:cell_step(X,C,dt,P,only0=True); lo=tl
        lo=tl; ch=[f(tl+(1-tl)*i/60) for i in range(61)]; dtp=brentq(f,tl,1.) ; Yp=C['YB']-ma/(dtp*C['Bv'])
        print(ag,"complete condensation dt'/dt",round(dtp,5),"Y'",round(Yp,5),'sign changes on (0,dt]',sum((ch[i]>0)!=(ch[i+1]>0) for i in range(60)),'| p_l of filled cell (linear) ',round(1e5-float(start(x0,c,mpf(1))['Kl'])*ag/(1-ag),0))
