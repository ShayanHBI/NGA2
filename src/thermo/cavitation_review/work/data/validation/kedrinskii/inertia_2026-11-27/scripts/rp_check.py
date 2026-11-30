# Growth law check: full Rayleigh-Plesset (gas, vapour, surface tension, viscosity) vs the model
# (Blake activation, start at R_c, Rayleigh velocity v=sqrt(2s/3rho) while s>0) along the B8 pressure histories, no feedback
import numpy as np, sys
from scipy.integrate import solve_ivp
rho,c,mu,S,pv,p0,T1=998.2,1483.,1.0e-3,0.0728,2339.,101325.,2.85e-6
def PA_of(Pm,T): return Pm/(np.sin(np.arctan(np.pi*T1/T))*np.exp(-T/(np.pi*T1)*np.arctan(np.pi*T1/T)))
def sig(xi,PA,T): return np.where((xi>0)&(xi<T),PA*np.sin(np.pi*xi/T)*np.exp(-xi/T1),0.0)
def pinf(t,x,PA,T): return p0+sig(t+x/c,PA,T)-sig(t-x/c,PA,T)   # t=0: front at the surface; x depth
def blake(R0):
    pG0=p0-pv+2*S/R0; Rc=np.sqrt(3*pG0*R0**3/(2*S)); return Rc,4*S/(3*Rc),pG0
def rp(R0,x,PA,T,kap=1.0,tend=None):
    _,_,pG0=blake(R0); t0=-x/c-1e-8; tend=tend or T+3e-6
    def f(t,y):
        R,U=y; pb=pG0*(R0/R)**(3*kap)+pv
        return [U,((pb-2*S/R-4*mu*U/R-pinf(t,x,PA,T))/rho-1.5*U*U)/R]
    sol=solve_ivp(f,(t0,tend),[R0,0.0],method='LSODA',rtol=1e-9,atol=[1e-13,1e-9],max_step=2e-9,dense_output=True)
    return sol
def model(R0,x,PA,T,tend=None):
    Rc,sB,_=blake(R0); tend=tend or T+3e-6
    t=np.linspace(-x/c,tend,200001); s=pv-pinf(t,x,PA,T); R=np.zeros_like(t); act=False; Rcur=0
    for n in range(1,len(t)):
        if not act and s[n]>sB: act=True; Rcur=Rc
        if act and s[n]>0: Rcur+=np.sqrt(2*s[n]/(3*rho))*(t[n]-t[n-1])
        R[n]=Rcur
    return t,R
cases=[(2.9e-6,6.5e6),(4e-6,3.4e6),(6e-6,1.8e6)]
print("T[us] Pm[MPa] x[mm] R0[um] | Rmax_RP Rmodel(t_RPmax) [um] | V_model/V_RP at RP max | t_RPmax[us]")
for T,Pm in cases:
    PA=PA_of(Pm,T)
    for x in (0.5e-3,1e-3,2e-3,3e-3):
        for R0 in (1.3e-6,1.5e-6,1.7e-6):
            sol=rp(R0,x,PA,T); tt=np.linspace(sol.t[0],sol.t[-1],40001); R=sol.sol(tt)[0]
            k=np.argmax(R); tm,Rm=tt[k],R[k]
            t,Rmod=model(R0,x,PA,T); Rmt=np.interp(tm,t,Rmod)
            print(f"{T*1e6:.1f} {Pm/1e6:.1f} {x*1e3:.1f} {R0*1e6:.1f} | {Rm*1e6:8.2f} {Rmt*1e6:8.2f} | {(Rmt/Rm)**3:6.3f} | {tm*1e6:.2f}")
