# Row C of the frozen matrix (V6) and the exact end composition of sec_vf_C, against the equations of state.
# x=[V_l,U_l,m_l,V_g,U_g,m_v,m_a]; force f=-T_g^0*Ftilde_C, Ftilde_C=dS/d(mtilde_l) along d_C fixed at the start.
from mpmath import mp,mpf,log,diff,matrix,findroot
mp.dps=50
# Water pair of vfc_t4s_lm (Le Metayer & Saurel 2016), air with cv=717.5
gl,pinf,b,cl,ql,qpl=[mpf(s) for s in ('1.19','6.217e8','6.7212e-4','3610','-1177788','0')]
gv,cv,qv,qpv=[mpf(s) for s in ('1.47','955','2077616','14317')]
ga,ca,qa,qpa=[mpf(s) for s in ('1.4','717.5','0','0')]
Rv=(gv-1)*cv; Ra=(ga-1)*ca
def liq(x):
    v=x[0]/x[2]; e=x[1]/x[2]; p=(gl-1)*(e-ql)/(v-b)-gl*pinf; T=(p+pinf)*(v-b)/((gl-1)*cl)
    s=cl*log(T**gl/(p+pinf)**(gl-1))+qpl; return p,T,v,e,s
def gas(x):
    mv,ma=x[5],x[6]; T=(x[4]-mv*qv-ma*qa)/(mv*cv+ma*ca); p=(mv*Rv+ma*Ra)*T/x[3]; xv=mv*Rv/(mv*Rv+ma*Ra)
    hv=gv*cv*T+qv; sv=cv*log(T**gv/(xv*p)**(gv-1))+qpv; return p,T,xv,hv,sv,hv-T*sv
def check(al,Yv,Tl,Tg,pg,pj,TB):
    V=mpf(1); pl=pg+pj; vl=(gl-1)*cl*Tl/(pl+pinf)+b; el=(pl+gl*pinf)/(gl-1)*(vl-b)+ql
    mlq=al*V/vl; Vg=(1-al)*V; mg=pg*Vg/((Yv*Rv+(1-Yv)*Ra)*Tg); mv=Yv*mg; ma=mg-mv
    x0=[al*V,mlq*el,mlq,Vg,mv*(cv*Tg+qv)+ma*(ca*Tg+qa),mv,ma]
    pI=pl; hB=(gv*cv-ga*ca)*TB+qv-qa
    d={'M':[1,-pI,0,-1,pI-pj,0,0],'T':[0,-1,0,0,1,0,0],'C':[-vl,-el,-1,vl,el+pj*vl,1,0],'Bl':[0,1,0,0,0,0,0],'Bg':[0,0,0,0,1,0,0],'Bv':[0,0,0,0,hB,1,-1]}
    def force(x):
        p1,T1,_,_,s1=liq(x); e1=x[1]/x[2]; v1=x[0]/x[2]; mul=e1+p1*v1-T1*s1
        p2,T2,_,_,_,muv=gas(x)
        return -Tg*(((p2+pj)*vl+el-muv)/T2-(p1*vl+el-mul)/T1)
    pg0,Tg0,xv,hv,sv,muv=gas(x0); _,_,_,_,sl=liq(x0); FC=el+(pg+pj)*vl-Tg*sl-muv
    Cvg=mv*cv+ma*ca; Gg=(mv*Rv+ma*Ra)/Cvg; hl=el+pl*vl; vbar=Rv*Tg/pg; dmu=Rv*Tg*(1-xv)/(Yv*(1-Yv))
    out=[abs(force(x0)+FC)/abs(FC), abs((sv-sl-FC/Tg)-(hv-hl)/Tg)/abs((hv-hl)/Tg)]
    worst=0
    for k,dd in d.items():
        num=diff(lambda t:force([x0[i]+t*dd[i] for i in range(7)]),0)
        g=lambda j:diff(lambda t:gas([x0[i]+t*dd[i] for i in range(7)])[j],0)
        dY={'C':(1-Yv)/mg,'Bv':1/mg}.get(k,mpf(0))
        frm=(vbar-vl)*g(0)-(hv-hl)/Tg*g(1)+dmu*dY
        if k=='Bl': out.append(abs(num)); continue
        worst=max(worst,abs(num/frm-1))
    # finite step: composition part exact when p_g and T_g are held (their parts removed)
    dl,dB=mpf('0.3')*mg,-mpf('0.25')*mv
    mv1=mv+dl+dB; ma1=ma-dB; Y1=mv1/(mv1+ma1); e_row=abs((Y1-Yv)-((1-Y1)*dl+dB)/mg)
    xf=lambda Y:Y*Rv/(Y*Rv+(1-Y)*Ra)
    f=lambda T,p,Y:-Tg*((((p+pj)*vl+el-(gv*cv*T+qv-T*(cv*log(T**gv/(xf(Y)*p)**(gv-1))+qpv)))/T))
    T1,p1=Tg*mpf('1.1'),pg*mpf('1.3')
    e_sec=abs((f(T1,p1,Y1)-f(T1,p1,Yv))/(Rv*Tg*log(xf(Y1)/xf(Yv)))-1)
    return [mp.nstr(v,3) for v in out+[worst,e_row,e_sec]]
print('start force, h-s identity, dF(Bl), worst rel. error of row C, Y row, secant term at other p_g,T_g')
for s in [(.5,.3,330,350,1e5,0,340),(1e-3,1e-3,300,360,1e5,2e3,320),(.999,.6,370,340,2e5,0,365),(.9,.05,290,290,5e4,1e3,300)]:
    print(s,check(*[mpf(str(v)) for v in s]))
