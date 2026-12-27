from evap import *
def sub(X,C,d,N):
    X=list(X); t=0; h=d/N
    for i in range(N):
        if entry(X,C,h):
            q=dtp(X,C,h); o=stop(X,C,q); return t+q,o,i
        r=cell_step(X,C,h,P,endl=True)
        if r['vanish']: return 'vanish',None,i
        X=upd(X,C,h,r); t+=h
    return 'liquid left',X[2],N
print('A. interior roots at dt where the rule is entered (sign changes over m_l), and sub-steps')
for nm,k in cases.items():
    X,C=mk(**k)
    if nm=='hot liq faces': C['Bl']*=2e4
    f=cell_step(X,C,1.,P,endl=True,scan=True); mg=X[5]+X[6]
    qs=[1-10**(-8*j/300) for j in range(301)]; sg=[f(mg+X[2]*q,X[2]*q)[0]>0 for q in qs]
    print(nm,'sign changes in m_l:',sum(a!=b_ for a,b_ in zip(sg,sg[1:])))
    q=dtp(X,C,1.)
    for N in (1,4,16,64,256):
        t,o,i=sub(X,C,2*q,N)
        print(f"   N={N}: t_end/dt'={t/q if not isinstance(t,str) else t}",'' if isinstance(t,str) else f"Tl'={o['Tl']:.2f} Tg'={o['Tg']:.2f} FC/RvTg0={o['FC']/(RV*S0(X)[5]):.4f} seed={o['seed']:.4f} Y'={o['Y']:.5f}")
print('B. no faces')
for nm,k in list(cases.items()):
    X,C=mk(**k); C['Bl']=C['Bg']=C['Bv']=0.; v,e,pl,Tl0,sl,Tg0,pg0=S0(X); a,b_=stop(X,C,1.),stop(X,C,1e-4)
    if a['Tg']<=0: print(nm,'Tg<=0'); continue
    mv,ma=X[5]+X[2],X[6]; U=X[1]+X[4]+C['pj']*X[0]; Te=(U-mv*QV-ma*QA)/(mv*CV+ma*CA); pe=(mv*RV+ma*RA)*Te/(X[0]+X[3])
    FCe=gliq(pe+C['pj'],Te)-muv(Te,pe,mv/(mv+ma)); dt=X[2]*a['R1']/a['FC'] if a['FC']>0 else None
    gap=a['FC']*Te/Tg0-FCe
    print(f"{nm}: Tg^e={Te:.3f} (step {a['Tg']:.3f}) p err {a['p']/pe-1:.1e}; explicit dt'={dt}, solved={dtp(X,C,1e3) if dt else None}; F_C^e/RvT={FCe/RV/Te:.4f}, step force x Tg'/Tg0={a['FC']*Te/Tg0/RV/Te:.4f}, difference={gap/RV/Te:.4f}, cp(Te-Tl0)^2/2Te={Gl_*CL*(Te-Tl0)**2/(2*Te)/RV/Te:.4f}")
print('C. stiff planes and long step (T9, hot liq faces)')
for nm in ('T9','hot liq faces'):
    X,C=mk(**cases[nm]); 
    if nm!='T9': C['Bl']*=2e4
    for m in (1,1e3,1e6,1e12):
        D=dict(C); 
        for s in ('Ul','Ug','UC'): D[s]*=m
        for d in (1.,1e10):
            if entry(X,D,d): q=dtp(X,D,d); o=stop(X,D,q); print(nm,f"planes x{m:.0e} dt={d:.0e}: dt'={q:.6g} Tl'={o['Tl']:.4f} Tg'={o['Tg']:.4f} FC/RvT={o['FC']/RV/300:.4g} seed={o['seed']:.4f}")
            else: print(nm,m,d,'not entered',stop(X,D,d)['F'],stop(X,D,d)['Tg'])
