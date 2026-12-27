import signal; signal.alarm(100)
import sys
import pg
from pg import *
from dbl import cell_step
P=[float(v) for v in (gl,pinf,b,cl,ql,gv,cv,qv,qpv,ca,qa,Rv,Ra)]
base=dict(ag=.01,Yv=.6,Tl=300,Tg=340,pg=1e5,pj=0,TBl=300,TBg=340,YB=.7)
S={'cond 1e-2':(base,1),'cond 1e-4':({**base,'ag':1e-4},1),
 'cond 1e-2, planes x1e6':({**base,'sl':1e9,'sg':1e8,'sC':1e9},1),'cond 1e-2, planes x1e12':({**base,'sl':1e15,'sg':1e14,'sC':1e15},1),
 'cond 1e-2, only heat planes x1e12':({**base,'sl':1e15,'sg':1e14},1),
 'evap, dry gas Y=1e-4, ag=.5':(dict(ag=.5,Yv=1e-4,Tl=330,Tg=360,pg=1e5,pj=0,TBl=330,TBg=360,YB=1e-3,sC=10,sBv=1),1),
 'evap ag=.999':(dict(ag=.999,Yv=1e-2,Tl=330,Tg=600,pg=1e5,pj=0,TBl=330,TBg=600,YB=1e-2,sC=1e3,sl=1e2,sg=10,sBv=.2),1),
 'evap ag=.999 stiff':(dict(ag=.999,Yv=1e-2,Tl=330,Tg=600,pg=1e5,pj=0,TBl=330,TBg=600,YB=1e-2,sC=1e12,sl=1e12,sg=1e10,sBv=.2),1),
 'hot liquid, bubble ag=1e-3':(dict(ag=1e-3,Yv=.5,Tl=380,Tg=370,pg=1.5e5,pj=2e3,TBl=380,TBg=370,YB=.5,sC=100,sBv=1),1),
 'steady: dt x1e10, ag=.5':(dict(ag=.5,Yv=.05,Tl=300,Tg=340,pg=1e5,pj=0,TBl=302,TBg=345,YB=.02),1e10)}
names=list(S); i=int(sys.argv[1]); k=names[i]; kw,dt=S[k]; mp.dps=40
x0,c=setup(**kw); s=start(x0,c,mpf(dt)); s['endl']=True
rF=solve(s,'F',scan=True); 
rD=None
if not rF['vanish']:                    # root of the full EOS near the root of F
    try:
        lo,hi=rF['z']*mpf('.97'),rF['z']*mpf('1.03'); g0=G(s,lo,'D')
        if g0*G(s,hi,'D')<0:
            for _ in range(26):
                m=(lo+hi)/2
                if G(s,m,'D')*g0>0: lo=m
                else: hi=m
            o=G(s,lo,'D',True); rD=dict(r=lo/s['mg'],Y=o[1],Tl=o[2],Tg=o[3],pg=o[4])
    except Exception as e: print('EOS',repr(e)[:80])
rd=cell_step([float(v) for v in x0],{a:float(v) for a,v in c.items()},float(dt),P,endl=True)
print('##',k,'roots',rF.get('nr'),'mono',rF.get('mono'),'evals',rd['n'])
if rF['vanish']: print('  vanish',N(rF['G0'],6),rd)
else:
    f=lambda r:' '.join(f'{q}={N(mpf(r[q]),7)}' for q in('r','Y','Tl','Tg','pg'))
    print('  F  ',f(rF)); print('  EOS',f(rD) if rD else 'inner Newton failed')
    print('  double-F rel. diff:',' '.join(f'{q}={N(abs(mpf(rd[q])/rF[q]-1),2)}' for q in('r','Y','Tl','Tg','pg')), 'dm',N(abs(mpf(rd['dm'])/(rF['z']-s['mg'])-1),2),
      'q',N(abs(mpf(rd['q'])/(s['a']*(rF['Tl']-rF['Tg']))-1),2))
    if dt>1e5:
        a,bl,bg=s['a'],s['bl'],s['bg']; T=lu_solve(matrix([[bl+a,-a],[-a,bg+a]]),matrix([bl*c['TBl'],bg*c['TBg']])); print('  vfc_inf: T_l',N(T[0],12),'T_g',N(T[1],12),'Y^B',N(c['YB'],6),' double:',repr(rd['Tl']),repr(rd['Tg']),repr(rd['Y']))
