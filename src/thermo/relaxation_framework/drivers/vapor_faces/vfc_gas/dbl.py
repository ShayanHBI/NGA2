# Double-precision solve of the step with the exact gas (variant F); conductances a,b_l,b_g never added before a determinant is expanded.
import math
from scipy.optimize import brentq
CO=None
def fl(v): return float(v)
def cell_step(x0,c,dt,P,endl=False,scan=False,only0=False):          # P: EOS constants as floats
    gl,pinf,b,cl,ql,gv,cv,qv,qpv,ca,qa,Rv,Ra=P; Vl,Ul,ml,Vg,Ug,mv0,ma0=x0; mg0=mv0+ma0
    v=Vl/ml; e=Ul/ml; pl=(gl-1)*(e-ql)/(v-b)-gl*pinf; Tl0=(pl+pinf)*(v-b)/((gl-1)*cl); sl=cl*math.log(Tl0**gl/(pl+pinf)**(gl-1))
    Tg0=(Ug-mv0*qv-ma0*qa)/(mv0*cv+ma0*ca); pg0=(mv0*Rv+ma0*Ra)*Tg0/Vg; xv0=mv0*Rv/(mv0*Rv+ma0*Ra)
    sv=cv*math.log(Tg0**gv/(xv0*pg0)**(gv-1))+qpv; sig=sv-sl; Cl=ml*cl; Gl=(gl-1)/(1-b/v); Kl=gl*(pl+pinf)/(1-b/v)
    U_l,U_g,UC=c['Ul'],c['Ug'],c['UC']; wl=U_l/(U_l+U_g); a=dt*wl*U_g; lam=Tl0*sig*wl; RC=(1/UC+Tl0*sig*sig/(U_l+U_g))/dt; f=wl*sig
    x,bl,bg,pj=dt*c['Bv'],dt*c['Bl'],dt*c['Bg'],c['pj']; YB=c['YB']; Y0=mv0/mg0; zc=ma0-x*YB
    dBl,dBg,dl=c['TBl']-Tg0,c['TBg']-Tg0,Tl0-Tg0; Ev=cv*Tg0+qv; Ea=ca*Tg0+qa; EC=e+pj*v-Ev; eps=c['hB']-Ev+Ea
    n=[0]
    def end(z,dm):
        n[0]+=1
        s_=z+x; om=(x*(1-YB)+ma0)/s_; Y=(z-zc)/s_ if x+ma0>0 else 1.0     # 1-Y' from positive terms
        ma=om*z; mv=Y*z; dB=ma0-ma                       # air balance: no factor x
        Cg=mv*cv+ma*ca; R=mv*Rv+ma*Ra; W=Vg+v*dm
        q_=(1-dm/ml) if endl else 1.0; Cle=Cl*q_; Vle=Vl*q_
        if q_<=0: return 1e300,None
        A1,A2=Cle+bl,Cg+bg; det=A1*A2+a*(A1+A2)         # positive terms only
        def sol(r1,r2): return ((A2+a)*r1+a*r2)/det,(a*r1+(A1+a)*r2)/det,(A2*r1-A1*r2)/det     # dT_l, dT_g, T_l-T_g
        r1,r2=Cle*dl+bl*dBl-lam*dm, bg*dBg+(lam+EC)*dm+eps*dB
        s1,s2=-Gl*Tl0*Cle/Vle,pl-pj                       # per dV
        # reference: the volume transfer dVm at which p_g or V_g first reaches zero (Vm*Pm=0)
        t0,t1=sol(r1,r2),sol(s1,s2)
        H0=Cle*(t0[0]-dl); H1=Cle*t1[0]-s1             # heat of the liquid from its energy balance
        aP=Kl/Vle-Gl/Vle*H1; P0=pl-pj+Gl/Vle*H0
        if P0>=aP*W: dVm=W; Vm=0.; Pm=P0-aP*W
        else: dVm=P0/aP; Vm=W-dVm; Pm=0.
        Tm=Tg0+t0[1]+t1[1]*dVm
        if Tm<=0: return 1e300,None
        B=aP*Vm+Pm+R*t1[1]; d=math.sqrt(B*B+4*aP*R*Tm); y=2*R*Tm/(B+d) if B>0 else (d-B)/(2*aP)
        dV=dVm-y; Vge=Vm+y; pg=Pm+aP*y; t=[p+q*dV for p,q in zip(t0,t1)]; Tg=Tg0+t[1]
        if Tg<=0: return 1e300,None
        if pg<=0 or Y<=0: return -1e300,None
        xv=Y*Rv/(Y*Rv+(1-Y)*Ra)
        mu=gv*cv*Tg+qv-Tg*(cv*math.log(Tg**gv/(xv*pg)**(gv-1))+qpv)
        FC=Tg0*(((pg+pj)*v+e-mu)/Tg-sl)
        return dm*RC-FC-f*t[2],(z,Y,Tg0+t[0],Tg,pg,dV,Vge,dm,dB,a*t[2])
    if only0: return end(0.,-mg0)[0]
    if scan: return end
    if end(mg0,0.)[0]>0:                               # condensation: unknown ln(z-z_lo)
        lo=max(0.,zc)
        if zc<=0:
            g0=end(0.,-mg0)[0]
            if g0>=0: return dict(vanish=True,G0=g0/(Rv*Tg0),n=n[0])
        F=lambda w:(lambda z: end(z,z-mg0)[0])(lo+(mg0-lo)*math.exp(w)); w0=-1.
        while F(w0)>0 and w0>-700: w0*=2
        w=brentq(F,w0,0.,xtol=1e-15,rtol=1e-15); z=lo+(mg0-lo)*math.exp(w); r=end(z,z-mg0)[1]
    else:
        F=lambda d:end(mg0+d,d)[0]; h=mg0*1e-3
        while F(h)<0 and h<1e6: h*=4
        d=brentq(F,0.,h,xtol=1e-300,rtol=1e-15); r=end(mg0+d,d)[1]
    return dict(vanish=False,z=r[0],r=r[0]/mg0,Y=r[1],Tl=r[2],Tg=r[3],pg=r[4],dV=r[5],dm=r[7],dB=r[8],q=r[9],n=n[0])
