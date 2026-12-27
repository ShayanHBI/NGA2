"""1D radial drop model in SI units with the case's EOS constants. dens='const': reference assumption (rho_g of the far gas everywhere).
dens='eos': low-Mach gas, rho=p/(R_mix T), velocity from continuity. Constant k, rhoD; liquid at constant density."""
import numpy as np,sys,time
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def inp(f):
    d={}
    for l in open(f):
        l=l.split('#')[0]
        if ':' in l: k,v=l.split(':',1); d[k.strip()]=v.strip()
    return d
d=inp('input_c'); g=lambda k: float(d[k])
p=g('Pressure'); S=g('Temperature shift'); R0=g('Drop radius'); re=3*R0; Te=g('Gas temperature')+S; Td=g('Drop temperature')+S
cvl=g('Liquid cv'); cpl=g('Liquid gamma')*cvl; cvv=g('Vapor cv'); cpv=g('Vapor gamma')*cvv; cva=g('Air cv'); cpa=g('Air gamma')*cva
Rv=cpv-cvv; Ra=cpa-cva; kl=g('Liquid thermal conductivity'); kg=g('Gas thermal conductivity'); rD=g('Gas rhoD')
AS=(cpl-cpv+g('Vapor qp')-g('Liquid qp'))/Rv; BS=(g('Liquid q')-g('Vapor q'))/Rv; CS=(cpv-cpl)/Rv; DS=(cpl-cvl)/Rv
def Ysat(T):
    x=min(np.exp(AS+BS/T+CS*np.log(T)+DS*np.log(p+g('Liquid pinf')))/p,.999); return x/Rv/(x/Rv+(1-x)/Ra)
hlg=lambda T: g('Vapor q')-g('Liquid q')+(cpv-cpl)*T
rhol=(p+g('Liquid pinf'))/((g('Liquid gamma')-1)*cvl*Td); rhoe=rhol/g('Density ratio')   # solver liquid, reference gas density
if __name__=='__main__': print('rho_g far %.4f rho_l %.4f cp l,v,a %.2f %.2f %.2f hlg %.1f'%(rhoe,rhol,cpl,cpv,cpa,hlg(Td)))
class M:
    def __init__(s,Nl=40,Ng=160,b=4.0,dens='const'):
        s.Nl,s.Ng,s.dens=Nl,Ng,dens
        s.xf=np.linspace(0,1,Nl+1)**.6 ; s.xl=.5*(s.xf[1:]+s.xf[:-1])          # liquid x=r/R, clustered at 1
        z=np.linspace(0,1,Ng+1); s.zf=(np.exp(b*z)-1)/(np.exp(b)-1); s.zc=.5*(s.zf[1:]+s.zf[:-1])
    def iface(s,Tl,T,Y,R):
        dl=(1-s.xl[-1])*R; dg=s.zc[0]*(re-R)
        def res(TG):
            YG=Ysat(TG); m=rD/dg*np.log((1-Y[0])/(1-YG))
            # sublayer with blowing: gas side heat by the same exponential form
            a=m*cpv*dg/kg; q=kg/dg*(T[0]-TG)*(a/np.expm1(a) if abs(a)>1e-12 else 1)
            return q-kl*(TG-Tl[-1])/dl-m*hlg(TG)
        TG=brentq(res,900,1090,xtol=1e-11); YG=Ysat(TG); m=rD/dg*np.log((1-Y[0])/(1-YG))
        return TG,YG,m
    def rhs(s,t,u):
        Nl,Ng=s.Nl,s.Ng; Tl=u[:Nl]; T=u[Nl:Nl+Ng]; Y=u[Nl+Ng:Nl+2*Ng]; R=u[-1]
        TG,YG,m=s.iface(Tl,T,Y,R); Rd=-m/rhol; L=re-R
        # liquid at rest, grid moves with x*Rd
        rf=s.xf*R; rc=s.xl*R; q=np.zeros(Nl+1); q[1:-1]=kl*np.diff(Tl)/np.diff(rc); q[-1]=kl*(TG-Tl[-1])/(R-rc[-1])
        V=np.diff(rf**3)/3; dTl=np.diff(rf**2*q)/V/(rhol*cpl)
        Tf=np.concatenate(([Tl[0]],.5*(Tl[1:]+Tl[:-1]),[TG])); dTl+=s.xl*Rd*np.diff(Tf)/np.diff(rf)
        # gas: nonconservative transport + diffusion
        rf=R+s.zf*L; rc=R+s.zc*L; V=np.diff(rf**3)/3
        def face(F,a,b): return np.concatenate(([a],F[:-1]+(F[1:]-F[:-1])*(rf[1:-1]-rc[:-1])/np.diff(rc),[b]))
        def grad(F,a,b): return np.concatenate(([(F[0]-a)/(rc[0]-R)],np.diff(F)/np.diff(rc),[(b-F[-1])/(re-rc[-1])]))
        TF=face(T,TG,Te); YF=face(Y,YG,0.); TR=grad(T,TG,Te); YR=grad(Y,YG,0.)
        dT=np.diff(rf**2*kg*TR)/V; dY=np.diff(rf**2*rD*YR)/V; Tr=np.diff(TF)/np.diff(rf); Yr=np.diff(YF)/np.diff(rf)
        cp=Y*cpv+(1-Y)*cpa; dT=dT+rD*(cpv-cpa)*Yr*Tr
        if s.dens=='const':
            rho=rhoe; uf=(1-rhol/rhoe)*Rd*(R/rf)**2
        else:
            Rm=Y*Rv+(1-Y)*Ra; rho=p/(Rm*T); rG=p/((YG*Rv+(1-YG)*Ra)*TG)
            div=dT/(rho*cp*T)+(Rv-Ra)/Rm*dY/rho
            uf=(R**2*Rd*(1-rhol/rG)+np.concatenate(([0],np.cumsum(div*V))))/rf**2
        uc=.5*(uf[1:]+uf[:-1]); w=(1-s.zc)*Rd-uc
        return np.concatenate((dTl,dT/(rho*cp)+w*Tr,dY/rho+w*Yr,[Rd]))
    def run(s,u0,t0,t1,te):
        r=solve_ivp(s.rhs,(t0,t1),u0,method='LSODA',t_eval=te,rtol=1e-6,atol=1e-8); assert r.success,r.message
        return r
    def u0(s): return np.concatenate((np.full(s.Nl,Td),np.full(s.Ng,Te),np.zeros(s.Ng),[R0]))
    def mdot(s,u):
        return s.iface(u[:s.Nl],u[s.Nl:s.Nl+s.Ng],u[s.Nl+s.Ng:-1],u[-1])+(u[-1],)
def table():
    f=open('drp_fast.ref'); f.readline(); nt,nr=[int(x) for x in f.readline().split()[:2]]; r=np.array(f.readline().split(),float); rows=[]
    for l in f:
        v=np.array(l.split(),float); rows.append(v)
        if v[0]>22e-6: break
    return r,np.array(rows)
if __name__=='__main__':
    te=np.array([2.0,2.14,2.35,2.7,3.05,3.4,4.5,6.2,9,14,20])*1e-6; tm=np.sort(np.concatenate((te-2e-8,te+2e-8)))
    r_,tb=table(); RT=lambda x: np.interp(x,tb[:,0],tb[:,1])
    m=M(Ng=200,Nl=60); a=m.run(m.u0(),0,21e-6,np.concatenate((te,)))
    k=0
    for d2 in ('eos',):
        e=M(Ng=200,Nl=60,dens=d2); b=e.run(a.y[:,0],2e-6,21e-6,te)
        for i,x in enumerate(te):
            A=m.mdot(a.y[:,i]); B=e.mdot(b.y[:,i]); md=lambda q:4*np.pi*q[3]**2*q[2]
            print('t %5.2f const: TG %.3f Y %.4f mdot %.4e R/R0 %.5f table %.5f | eos from the reference at 2 us: TG %.3f Y %.4f R/R0 %.5f mdot/const %.4f'%(x*1e6,A[0]-S,A[1],md(A),A[3]/R0,RT(x)/R0,B[0]-S,B[1],B[3]/R0,md(B)/md(A)))
