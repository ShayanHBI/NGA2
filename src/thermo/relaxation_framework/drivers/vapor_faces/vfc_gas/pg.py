# Same cells and rates as chk_cond.py. End state of the implicit step with different treatments of the gas.
# Scalar unknown z=m_g(dt): Y'=(z-ma0+x YB)/(z+x), x=dt r_Bv; dm=z-mg0; dB=x(YB-Y'); G(z)=dm-dt J3(end state).
import sys
from mpmath import mp,mpf,log,exp,sqrt,matrix,lu_solve,findroot,nstr
exec(open('chk_rowC.py').read().split("def check(")[0]); mp.dps=30
N=nstr
def setup(ag,Yv,Tl,Tg,pg,pj,TBl,TBg,YB,sC=1000,sBv=5,sl=1000,sg=100):
    ag,Yv,Tl,Tg,pg,pj,TBl,TBg,YB=[mpf(str(v)) for v in (ag,Yv,Tl,Tg,pg,pj,TBl,TBg,YB)]
    al=1-ag; pl=pg+pj; vl=(gl-1)*cl*Tl/(pl+pinf)+b; el=(pl+gl*pinf)/(gl-1)*(vl-b)+ql; ml=al/vl
    mg=pg*ag/((Yv*Rv+(1-Yv)*Ra)*Tg); mv=Yv*mg; ma=mg-mv; Cvg=mv*cv+ma*ca
    x0=[al,ml*el,ml,ag,mv*(cv*Tg+qv)+ma*(ca*Tg+qa),mv,ma]
    sig=gas(x0)[4]-liq(x0)[4]
    c=dict(Ul=sl*Cvg,Ug=sg*Cvg,UC=sC*mg/(Rv*Tg),Bl=ml*cl/10,Bg=10*Cvg,Bv=sBv*mg,TBl=TBl,TBg=TBg,YB=YB,pj=pj,hB=(gv*cv-ga*ca)*TBg+qv-qa)
    return x0,c
def start(x0,c,dt):
    s={}; pj=c['pj']; p1,T1,v1,e1,s1=liq(x0); p2,T2,xv,hv,sv,muv=gas(x0); s.update(x0=x0,c=c,dt=dt,pl=p1,Tl=T1,vl=v1,el=e1,sl=s1,pg=p2,Tg=T2,xv=xv,hv=hv,sv=sv)
    s['mg']=x0[5]+x0[6]; s['ma']=x0[6]; s['Cvg']=x0[5]*cv+x0[6]*ca; s['Cvl']=x0[2]*cl
    s['Gl']=(gl-1)/(1-b/v1); s['Kl']=gl*(p1+pinf)/(1-b/v1)
    sig=sv-s1; Ul,Ug,UC=c['Ul'],c['Ug'],c['UC']
    s['a']=dt*Ul*Ug/(Ul+Ug); s['lam']=T1*sig*Ul/(Ul+Ug); s['RC']=(1/UC+T1*sig**2/(Ul+Ug))/dt; s['f']=Ul*sig/(Ul+Ug)
    s['x']=dt*c['Bv']; s['bl']=dt*c['Bl']; s['bg']=dt*c['Bg']; s['hl']=e1+p1*v1; s['pI']=p1
    s['EC']=e1+pj*v1-(cv*T2+qv); s['eps']=c['hB']-(cv*T2+qv)+(ca*T2+qa)
    return s
def masses(s,z):
    x=s['x']; Y=(z-s['ma']+x*s['c']['YB'])/(z+x) if z+x>0 else 0
    return Y,z-s['mg'],x*(s['c']['YB']-Y),Y*z,(1-Y)*z     # Y', dm_l, dm_Bv, m_v', m_a'
def temps(s,z,Cg):                      # T_l'=t0+t1 dV, T_g'=...
    Y,dm,dB,mv,ma=masses(s,z); c=s['c']; Vl=s['x0'][0]
    q=1-dm/s['x0'][2] if s.get('endl') else mpf(1); Cl=s['Cvl']*q; Vl=Vl*q
    A=matrix([[Cl+s['bl']+s['a'],-s['a']],[-s['a'],Cg+s['bg']+s['a']]])
    r0=matrix([Cl*s['Tl']+s['bl']*c['TBl']-s['lam']*dm, Cg*s['Tg']+s['bg']*c['TBg']+s['lam']*dm+s['EC']*dm+s['eps']*dB])
    r1=matrix([-s['Gl']*s['Tl']/Vl*Cl, s['pI']-c['pj']])
    return lu_solve(A,r0),lu_solve(A,r1)
def heatl(s,Tl,Tg,dm): return s['bl']*(s['c']['TBl']-Tl)-s['a']*(Tl-Tg)-s['lam']*dm
def FCend(s,Tl,Tg,pg,mv,ma):            # T_g0*Ftilde_C, liquid part = s_l^0 (stationary)
    xv=mv*Rv/(mv*Rv+ma*Ra); pj=s['c']['pj']; hv=gv*cv*Tg+qv; mu=hv-Tg*(cv*log(Tg**gv/(xv*pg)**(gv-1))+qpv)
    return s['Tg']*(((pg+pj)*s['vl']+s['el']-mu)/Tg-s['sl'])
def G(s,z,mode,full=False):
    Y,dm,dB,mv,ma=masses(s,z); Vl,Vg=s['x0'][0],s['x0'][3]; pj=s['c']['pj']; Rm=mv*Rv+ma*Ra; vl=s['vl']
    if s.get('endl') and mode in('F','D'):
        if dm>=s['x0'][2]: return mpf('1e30')
        Vl=Vl*(1-dm/s['x0'][2])
    al,bl_=s['Kl']/Vl,s['Gl']/Vl
    if mode in('F','D'):
        Cg=mv*cv+ma*ca; t0,t1=temps(s,z,Cg)
        h0,h1=heatl(s,t0[0],t0[1],dm),-s['bl']*t1[0]-s['a']*(t1[0]-t1[1])
        P0,P1=s['pl']-pj+bl_*h0,-al+bl_*h1; W=Vg+vl*dm       # (P0+P1 dV)(W-dV)=Rm(t0+t1 dV)
        qa_,qb,qc=-P1,P1*W-P0-Rm*t1[1],P0*W-Rm*t0[1]; disc=sqrt(qb*qb-4*qa_*qc)
        dV=[r for r in((-qb-disc)/(2*qa_),(-qb+disc)/(2*qa_)) if mp.im(r)==0 and W-r>0 and P0+P1*r>0 and t0[1]+t1[1]*r>0]
        if not dV: return mpf('1e30')
        dV=dV[0]; Tl,Tg,pg=t0[0]+t1[0]*dV,t0[1]+t1[1]*dV,P0+P1*dV
        if mode=='D':
            x0=s['x0']; c=s['c']
            def st(dV,Tl,Tg):
                Hl=heatl(s,Tl,Tg,dm); Hg=s['bg']*(c['TBg']-Tg)+s['a']*(Tl-Tg)+s['lam']*dm
                return [x0[0]+dV-vl*dm,x0[1]-s['pI']*dV+Hl-s['el']*dm,x0[2]-dm,x0[3]-dV+vl*dm,x0[4]+(s['pI']-pj)*dV+Hg+(s['el']+pj*vl)*dm+c['hB']*dB,mv,ma]
            def res(u,Tl,Tg):
                x=st(u*Vg,Tl,Tg); L=liq(x); g=gas(x); return [(L[0]-g[0]-pj)/s['pg'],(L[1]-Tl)/300,(g[1]-Tg)/300]
            sol=findroot(res,(dV/Vg,Tl,Tg),tol=1e-20,maxsteps=60); x=st(sol[0]*Vg,sol[1],sol[2]); L=liq(x); g=gas(x)
            Tl,Tg,pg=L[1],g[1],g[0]; xv=g[2]
            FC=s['Tg']*(((pg+pj)*vl+s['el']-g[5])/Tg-(L[0]*vl+s['el']-(L[3]+L[0]*L[2]-Tl*L[4]))/Tl)
    else:                               # frozen capacities (stiffness of the start)
        t0,t1=temps(s,z,s['Cvg']); Kmm=al+gv*0+ (1+(s['x0'][5]*Rv+s['x0'][6]*Ra)/s['Cvg'])*s['pg']/Vg
        Gg=(s['x0'][5]*Rv+s['x0'][6]*Ra)/s['Cvg']; Kg=(1+Gg)*s['pg']
        # linear gas with V-direction row: T_g slope p_g/Cvg includes v_l dm volume change through EC (e_l+p_j v_l) and -Gg Tg vl/Vg
        # frozen M: dp_g=dp_l
        def lin(dV):
            Tl,Tg=t0[0]+t1[0]*dV,t0[1]+t1[1]*dV; Hl=heatl(s,Tl,Tg,dm)
            pl=s['pl']-al*dV+bl_*Hl
            pg=s['pg']*(1+(Rm/(s['x0'][5]*Rv+s['x0'][6]*Ra)-1)+(Tg/s['Tg']-1)-(vl*dm-dV)/Vg)
            return pl-pg-pj,Tl,Tg,pg
        f0,f1=lin(mpf(0))[0],lin(Vg)[0]; dV=Vg*f0/(f0-f1); _,Tl,Tg,pg=lin(dV)
        if mode=='C':                   # exact volume balance, frozen temperatures
            P0=s['pl']-pj+bl_*heatl(s,Tl,Tg,dm); W=Vg+vl*dm; q=P0+al*W; pg=None
            d=sqrt((P0+al*W)**2-4*al*(P0*W-Rm*Tg)); dV=((P0+al*W)-d)/(2*al); pg=P0-al*dV
        if mode in('B','C') and pg<=0: FC=mpf('1e30')
        if mode=='A' or pg>0:
            xv=mv*Rv/Rm; lp=(pg/s['pg']-1) if mode=='A' else log(pg/s['pg'])
            F0=s['hl']-s['Tg']*s['sl']-(s['hv']-s['Tg']*s['sv'])
            FC=F0-(Rv*s['Tg']*(lp+log(xv/s['xv']))-vl*(pg-s['pg'])-(s['hv']-s['hl'])/s['Tg']*(Tg-s['Tg']))
    if mode=='F': FC=FCend(s,Tl,Tg,pg,mv,ma)
    g=dm*s['RC']-FC-s['f']*(Tl-Tg)      # resistance form of dm=dt J3
    return (g,Y,Tl,Tg,pg,dV) if full else g
def solve(s,mode,scan=False):
    mg=s['mg']; zc=s['ma']-s['x']*s['c']['YB']; lo=max(mpf(0),zc)
    f=lambda w: G(s,lo+mg*exp(w),mode)
    a,bb=mpf(-30),mpf(6); fa=f(a)
    if scan:
        ws=[a+(bb-a)*i/72 for i in range(73)]; v=[f(w) for w in ws]; nr=sum((v[i]>0)!=(v[i+1]>0) for i in range(72)); mono=all(v[i+1]>v[i] for i in range(72))
    if fa>0: return dict(vanish=True,G0=fa/(Rv*s['Tg']),**(dict(nr=nr,mono=mono) if scan else {}))
    for _ in range(130):
        m=(a+bb)/2
        if f(m)>0: bb=m
        else: a=m
    z=lo+mg*exp(a); o=G(s,z,mode,True); r=dict(vanish=False,z=z,r=z/mg,Y=o[1],Tl=o[2],Tg=o[3],pg=o[4],dV=o[5])
    if scan: r.update(nr=nr,mono=mono)
    return r
def show(t,r):
    if r['vanish']: print(f"   {t}: no root with m_g>0, G(0)/(RvTg)={N(r['G0'],4)}",{k:r[k] for k in('nr','mono') if k in r}); return
    print(f"   {t}: m_g/m_g0={N(r['r'],6)} Y'={N(r['Y'],5)} p_g={N(r['pg'],5)} T_g={N(r['Tg'],6)} T_l={N(r['Tl'],6)}",{k:r[k] for k in('nr','mono') if k in r})
def update(s,r,mode):
    # new state with the transfers of the step, then restore M with p_I=p*
    c=s['c']; pj=c['pj']; _,dm,dB,mv,ma=masses(s,r['z']); x=s['x0']; dV=r['dV']; Hl=heatl(s,r['Tl'],r['Tg'],dm); Hg=s['bg']*(c['TBg']-r['Tg'])+s['a']*(r['Tl']-r['Tg'])+s['lam']*dm
    x=[x[0]+dV-s['vl']*dm,x[1]-s['pI']*dV+Hl-s['el']*dm,x[2]-dm,x[3]-dV+s['vl']*dm,x[4]+(s['pI']-pj)*dV+Hg+(s['el']+pj*s['vl'])*dm+c['hB']*dB,mv,ma]
    f=lambda u,q:(lambda d,p:[(liq([x[0]+d,x[1]-p*d,x[2]])[0]-p)/s['pg'],(gas([0,0,0,x[3]-d,x[4]+(p-pj)*d,mv,ma])[0]-p+pj)/s['pg']])(u*x[3],q*s['pg'])
    u,q=findroot(f,(mpf(0),r['pg']/s['pg']),tol=1e-18,maxsteps=80); d,p=u*x[3],q*s['pg']
    return [x[0]+d,x[1]-p*d,x[2],x[3]-d,x[4]+(p-pj)*d,mv,ma]
def sub(x0,c,mode,n):
    x=x0
    for i in range(n):
        s=start(x,c,mpf(1)/n); r=solve(s,mode)
        if r['vanish']: return f'gas vanishes in sub-step {i+1} of {n}'
        x=update(s,r,mode)
    g=gas(x); return f"m_g/m_g0={N((x[5]+x[6])/(x0[5]+x0[6]),6)} Y={N(x[5]/(x[5]+x[6]),5)} p_g={N(g[0],5)} T_g={N(g[1],6)}"
if __name__=='__main__':
    for ag in sys.argv[1:]:
        x0,c=setup(ag,.6,300,340,1e5,0,300,340,.7); s=start(x0,c,mpf(1)); print('ag=',ag)
        for m in 'ABCFD':
            try: show(m,solve(s,m,scan=(m in 'F')))
            except Exception as e: print('  ',m,'ERR',repr(e)[:150])
