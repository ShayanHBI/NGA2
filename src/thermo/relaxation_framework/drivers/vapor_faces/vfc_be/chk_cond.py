# Complete condensation in the implicit step of sec_vf_C: shortened step dt' at which m_g=0, on a few cells.
from mpmath import mp,mpf,log,diff,matrix,lu_solve,findroot,eye,nstr
exec(open('chk_rowC.py').read().split("def check(")[0]); mp.dps=30
def cell(ag,Yv,Tl,Tg,pg,pj,TBl,TBg,YB,sC=1000,sBv=5):
    ag,Yv,Tl,Tg,pg,pj,TBl,TBg,YB=[mpf(str(v)) for v in (ag,Yv,Tl,Tg,pg,pj,TBl,TBg,YB)]
    al=1-ag; pl=pg+pj; vl=(gl-1)*cl*Tl/(pl+pinf)+b; el=(pl+gl*pinf)/(gl-1)*(vl-b)+ql; ml=al/vl
    mg=pg*ag/((Yv*Rv+(1-Yv)*Ra)*Tg); mv=Yv*mg; ma=mg-mv; Cvg=mv*cv+ma*ca
    x0=[al,ml*el,ml,ag,mv*(cv*Tg+qv)+ma*(ca*Tg+qa),mv,ma]; hB=(gv*cv-ga*ca)*TBg+qv-qa
    d=[[1,-pl,0,-1,pl-pj,0,0],[0,-1,0,0,1,0,0],[-vl,-el,-1,vl,el+pj*vl,1,0],[0,1,0,0,0,0,0],[0,0,0,0,1,0,0],[0,0,0,0,hB,1,-1]]
    def F(x):
        p1,T1,v1,e1,s1=liq(x); p2,T2,xv,hv,sv,muv=gas(x); mul=e1+p1*v1-T1*s1
        fC=Tg*(((p2+pj)*vl+el-muv)/T2-(p1*vl+el-mul)/T1)
        return [p1-p2-pj,T1-T2,fC,TBl-T1,TBg-T2,YB-x[5]/(x[5]+x[6])]
    K=matrix(6,6); h=mpf(10)**-12
    for j in range(6):
        sc=min(abs(x0[i]/d[j][i]) for i in range(7) if d[j][i]!=0 and x0[i]!=0)*h
        fp=F([x0[i]+sc*d[j][i] for i in range(7)]); fm=F([x0[i]-sc*d[j][i] for i in range(7)])
        for i in range(6): K[i,j]=-(fp[i]-fm[i])/(2*sc)
    ix=[3,4,2,5]; S=matrix(4,4)
    for a in range(4):
        for c in range(4): S[a,c]=K[ix[a],ix[c]]-K[ix[a],0]*K[0,ix[c]]/K[0,0]
    p2,T2,xv,hv,sv,muv=gas(x0); sl=liq(x0)[4]; sig=sv-sl
    Ul,Ug,UC=1000*Cvg,100*Cvg,sC*mg/(Rv*Tg); D=Ul+Ug+Tl*UC*sig**2      # conductances times the full step (dt=1)
    rT=Ul*(Ug+Tl*UC*sig**2)/D; rC=UC*(Ul+Ug)/D; rCT=Ul*UC*sig/D; rTC=Tl*rCT; rBl,rBg,rBv=ml*cl/10,10*Cvg,sBv*mg
    L=matrix([[rBl+rT,-rT,-rTC,0],[-rT,rBg+rT,rTC,0],[-rCT,rCT,rC,0],[0,0,0,rBv]]); JB=matrix([rBl*TBl,rBg*TBg,0,rBv*YB])
    X0=matrix([Tl,Tg,-F(x0)[2],Yv]); a0=JB-L*X0; xf=lambda Y:Y*Rv/(Y*Rv+(1-Y)*Ra); dmu=Rv*Tg*(1-xf(Yv))/(Yv*(1-Yv))
    def step(Y,dt):
        A=S.copy(); s=Rv*Tg*log(xf(Y)/xf(Yv))/(Y-Yv) if Y!=Yv else dmu; t=[0,0,(1-Y)/mg,1/mg]
        for j in range(4): A[2,j]=S[2,j]-dmu*S[3,j]+s*t[j]; A[3,j]=t[j]
        v=lu_solve(eye(4)+dt*L*A,dt*a0); return v,X0+A*v
    def root(dt):
        g=lambda z:(lambda Y:Yv+((1-Y)*step(Y,dt)[0][2]+step(Y,dt)[0][3])/mg-Y)(1/(1+mp.exp(-z)))
        lo,hi=mpf(-60),mpf(60)
        for _ in range(110):
            m=(lo+hi)/2
            if g(m)>0: lo=m
            else: hi=m
        Y=1/(1+mp.exp(-lo)); return Y,step(Y,dt)[0]
    Y,v=root(mpf(1)); r1=1+v[2]/mg
    if r1>0: return f'm_g(dt)/m_g0={nstr(r1,5)}: gas survives'
    lo,hi=mpf(0),mpf(1)
    for _ in range(80):
        m=(lo+hi)/2
        if 1+root(m)[1][2]/mg>0: lo=m
        else: hi=m
    Yc,vc=root(hi); X=step(Yc,hi)[1]; eY=abs(Yc-(YB-ma/(hi*rBv)))
    dUl,dUg=hi*rBl*(TBl-X[0]),hi*rBg*(TBg-X[1])
    U=x0[1]+x0[4]-pj*ag+dUl+dUg+hB*ma; pe,Te,ve,ee,se=liq([mpf(1),U,ml+mg]); pv=pe-pj; ok='p_l<=p_j'
    if pe>pj:
        g_v=gv*cv*Te+qv-Te*(cv*log(Te**gv/pv**(gv-1))+qpv); ok='accepted' if g_v>=ee+pe*ve-Te*se else 'vapor seed grows'
    return f"m_g(dt)/m_g0={nstr(r1,4)} dt'/dt={nstr(hi,5)} Y'={nstr(Yc,5)} | dm_l/m_g0={nstr(vc[2]/mg,12)} dm_Bv/m_a0={nstr(vc[3]/ma,12)} err Y'={nstr(eY,2)} | p_l={nstr(pe,5)} T_l={nstr(Te,6)} {ok}"
for ag in (1e-6,1e-5,3e-5,1e-4,1e-3,1e-2):
    print(f'ag={ag:7.0e}',cell(ag,.6,300,340,1e5,0,300,340,.7))
print('no air exchange (r_Bv=0), ag=1e-5:',cell(1e-5,.6,300,340,1e5,0,300,340,.7,sBv=0))
print('pj=2e3, ag=1e-5:',cell(1e-5,.9,320,360,2e5,2e3,320,360,.95))
