"""Two-phase Stefan problem: independent solution (scipy) of the conventional and the EOS-density similarity problem.
Mass coordinate m = rho*(eta-U)/rho0, eta=(x-xw)/(2*sqrt(a0*t)); both phases have rho*T constant at constant p (ideal gas, stiffened gas with b=0)."""
import numpy as np
from math import erf,erfc,exp,sqrt,pi
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
def conv(TI,dTw,dTl,L,cpv,cpl,kv,kl,r0,rl):
    av=kv/(r0*cpv); al=kl/(rl*cpl); r=r0/rl
    def F(l):
        ll=r*l*sqrt(av/al)
        return r0*l*sqrt(av)*L-kv*dTw*exp(-l*l)/(sqrt(pi*av)*erf(l))-kl*dTl*exp(-ll*ll)/(sqrt(pi*al)*erfc(ll))
    l=brentq(F,1e-4,4,xtol=1e-15); return l,r*l*sqrt(av/al)
def eos(TI,dTw,dTl,L,cpv,cpl,kv,kl,r0,rl,full=False):
    Tw=TI+dTw; A=cpl*kv/(cpv*kl); q=rl/r0
    o=dict(rtol=1e-12,atol=1e-13,method='DOP853')
    # z=[eta,T,T'] against m;  deta/dm=rho0/rho
    def vap(mI):
        f=lambda m,z:[z[1]/TI,z[2]*z[1]/TI,-2*m*z[2]*z[1]/TI]
        g=lambda th:solve_ivp(f,(0,mI),[0,Tw,th],**o).y[1,-1]-TI
        g0=-dTw/mI; th=brentq(g,8*g0,0.05*g0,xtol=1e-13,rtol=1e-14)
        return solve_ivp(f,(0,mI),[0,Tw,th],**o).y[:,-1]
    def liq(mI):
        lam,_,thv=vap(mI)
        thl=(2*kv*L/cpv*mI+kv*thv)/kl
        f=lambda m,z:[z[1]/TI/q,z[2]*z[1]/TI/q,-2*A*m*z[2]*z[1]/TI/q]
        s=solve_ivp(f,(mI,mI+12*sqrt(q/A)),[lam,TI,thl],**o).y[:,-1]
        return lam,thv,thl,s
    l0=conv(TI,dTw,dTl,L,cpv,cpl,kv,kl,r0,rl)[0]
    mI=brentq(lambda m:liq(m)[3][1]-(TI+dTl),0.6*l0,1.3*l0,xtol=1e-14)
    lam,thv,thl,s=liq(mI); return lam,mI,thv,thl
if __name__=='__main__':
    TI,L,cp,kv,r0=500.,1e5,2000.,1.,5.
    for rl,ar,dTw in ((50,.25,40),(50,.25,60),(50,.5,40),(200,.25,40)):
        a0=kv/(r0*cp); kl=ar*a0*rl*cp; E=rl/r0*sqrt(ar)
        for s in (1,0,-1):
            dTl=s*0.4*L/cp/E
            l,ll=conv(TI,dTw,dTl,L,cp,cp,kv,kl,r0,rl); e=eos(TI,dTw,dTl,L,cp,cp,kv,kl,r0,rl)
            qv=-kv*e[2]/(2*kv*L/cp*e[1]); ql=kl*e[3]/(2*kv*L/cp*e[1])
            print(f"rl={rl:4d} al/av={ar} kl={kl:5.2f} dTw={dTw} dTl={dTl:6.2f} lamc={l:.6f} laml={ll:.4f} | lam={e[0]:.10f} mI={e[1]:.10f} heat share v {qv:.3f} l {ql:.3f} disp conv/EOS {l/e[0]-1:+.3f} mass {l/e[1]-1:+.3f}")
