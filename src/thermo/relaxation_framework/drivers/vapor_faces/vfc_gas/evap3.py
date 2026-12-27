from evap2 import *
print('=====D. stiff planes (x1e6), sub-steps: seed')
for nm in ('T9','hot liq faces'):
    X,C=mk(**cases[nm])
    if nm!='T9': C['Bl']*=2e4
    for s in ('Ul','Ug','UC'): C[s]*=1e6
    q=dtp(X,C,1.)
    for N in (1,4,16,64,256):
        t,o,i=sub(X,C,2*q,N); print(nm,N,t if isinstance(t,str) else f"t/dt'={t/q:.4f} Tg'={o['Tg']:.3f} seed={o['seed']:.5f}")
print('E. rest of the step: gas only, against the equation of state')
for nm in ('T9','pj','hot liq faces'):
    X,C=mk(**cases[nm]); q=dtp(X,C,1.) if entry(X,C,1.) else None
    if q is None: print(nm,'not entered'); continue
    o=stop(X,C,q); V=X[0]+X[3]; z=o['z']; mv,ma=o['Y']*z,(1-o['Y'])*z; T=o['Tg']; U=mv*(CV*T+QV)+ma*(CA*T+QA)
    d=1-q; xb=d*C['Bv']; Y=(mv+xb*C['YB'])/(z+xb); dm=z*(Y-o['Y']); mv1,ma1=mv+dm,ma-dm; Cg=mv1*CV+ma1*CA; eps=C['hB']-(CV*T+QV)+(CA*T+QA)
    T1=T+(d*C['Bg']*(C['TBg']-T)+eps*dm)/(Cg+d*C['Bg']); U1=U+d*C['Bg']*(C['TBg']-T1)+C['hB']*dm
    p1=(mv1*RV+ma1*RA)*T1/V
    print(nm,f"Tg {T:.2f}->{T1:.2f} (T^B={C['TBg']:.0f}) Y {o['Y']:.4f}->{Y:.4f}; EOS check {((U1-mv1*QV-ma1*QA)/Cg)/T1-1:.1e}, face flux check {dm/(xb*(C['YB']-Y))-1:.1e}; seed at end of dt={(gliq(p1+C['pj'],T1)-muv(T1,p1,Y))/(RV*T1):.3f}")
