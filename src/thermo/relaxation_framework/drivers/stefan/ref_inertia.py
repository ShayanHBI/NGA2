"""Stefan offset against the rho_v*T reference: effect of the liquid inertia. The decelerating liquid lowers the interface pressure, hence Tsat (0.0097 K/Pa), hence raises the heat flux.
Usage: python -I ref_inertia.py [nx, default 16]. Reads examples/stefan/monitor; prints the offset of the run and the one predicted from (a) p_I = p0 + rho_l*L*dU/dt, (b) p_I of the run."""
import sys
from math import sqrt, pi
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import erf
LX, D0 = 1.2e-3, 4.0e-4
TSAT, DTW, RHOV, CPV, KV, HLG = 500.0, 5.0, 5.0, 200.0, 1.0, 1.0e4
ALPHA = KV/(RHOV*CPV)
LAM = brentq(lambda x: x*np.exp(x*x)*erf(x)-CPV*DTW/(HLG*sqrt(pi)), 1e-6, 2.0)
T0 = (D0/(2.0*LAM))**2/ALPHA
# Exact solution at constant vapor density, distance measured from the center of the first cell
def delta_exact(t): return 2.0*LAM*np.sqrt(ALPHA*t)
def u_exact(t): return LAM*np.sqrt(ALPHA/t)
def T_exact(x, t): return TSAT+DTW*(1.0-erf(x/(2.0*np.sqrt(ALPHA*t)))/erf(LAM))
def Q_exact(t): return 2.0*KV*DTW*(np.sqrt(t)-sqrt(T0))/(erf(LAM)*sqrt(pi*ALPHA))


class VariableDensity:
    """Vapor at constant pressure, rho*T=RHOV*TSAT: cp dT/dt|_m = d/dm(k rho dT/dm), h dM/dt = -k dT/dx at the plane, zeta=m/M(t)."""
    def __init__(self, tend, N=200):
        self.N = N; dz = 1.0/N; zf = np.arange(N+1)*dz; z = zf[:-1]+0.5*dz
        x = np.linspace(0.0, D0, 20001); T = T_exact(x, T0); r = RHOV*TSAT/T
        m = np.concatenate([[0.0], np.cumsum(0.5*(r[1:]+r[:-1])*np.diff(x))]); self.M0 = m[-1]

        def rhs(t, y):
            T, M = y[:N], y[N]
            Tf = np.concatenate([[TSAT+DTW], 0.5*(T[1:]+T[:-1]), [TSAT]])
            g = np.concatenate([[(-8.0*Tf[0]+9.0*T[0]-T[1])/(3.0*dz)], np.diff(T)/dz, [(8.0*TSAT-9.0*T[-1]+T[-2])/(3.0*dz)]])
            F = KV*RHOV*TSAT/Tf*g/M
            dM = -F[-1]/HLG
            return np.concatenate([(dM/M)*(np.diff(zf*Tf)/dz-T)+np.diff(F)/(dz*CPV*M), [dM, -F[0]]])
        s = solve_ivp(rhs, (T0, tend), np.concatenate([np.interp(z*m[-1], m, T), [m[-1], 0.0]]), method="BDF", rtol=1e-9, atol=1e-11, dense_output=True)
        if not s.success:
            raise SystemExit("variable-density reference failed: "+s.message)
        self.sol = s.sol; self.t = s.t

    def state(self, t): return self.sol(np.clip(t, T0, self.t[-1]))
    def delta(self, t): y = self.state(t); return y[self.N]*np.mean(y[:self.N], axis=0)/(RHOV*TSAT)
    def u(self, t, h=1.0e-6): a, b = np.maximum(t-h, T0), np.minimum(t+h, self.t[-1]); return (self.delta(b)-self.delta(a))/(b-a)
    def mass(self, t): return self.state(t)[self.N]-self.M0
    def Q(self, t): return self.state(t)[self.N+1]

import itertools
M='/Users/shayanhbi/Repositories/NGA2/examples/stefan/monitor/'
P0,RHOL=1.0135e5,200.0; vfg=1/RHOV-1/RHOL
class Ref2(VariableDensity):
    """Same 1D model, plane at Tsat(p_I): dTsat=Tsat*vfg/hlg*(p_I-P0); p_I(t) given; vapor leaves the plane with h_v(T_I)-h_l(Tsat)."""
    def __init__(self,tend,Ts,N=200):
        self.N=N; dz=1/N; zf=np.arange(N+1)*dz; z=zf[:-1]+.5*dz
        x=np.linspace(0,D0,20001); T=T_exact(x,T0); r=RHOV*TSAT/T
        m=np.concatenate([[0],np.cumsum(.5*(r[1:]+r[:-1])*np.diff(x))]); self.M0=m[-1]
        def rhs(t,y):
            T,Mm=y[:N],y[N]; Ti=Ts(t)
            Tf=np.concatenate([[TSAT+DTW],.5*(T[1:]+T[:-1]),[Ti]])
            g=np.concatenate([[(-8*Tf[0]+9*T[0]-T[1])/(3*dz)],np.diff(T)/dz,[(8*Ti-9*T[-1]+T[-2])/(3*dz)]])
            F=KV*RHOV*TSAT/Tf*g/Mm; dM=-F[-1]/(HLG+CPV*(Ti-TSAT))
            return np.concatenate([(dM/Mm)*(np.diff(zf*Tf)/dz-T)+np.diff(F)/(dz*CPV*Mm),[dM,-F[0]]])
        s=solve_ivp(rhs,(T0,tend),np.concatenate([np.interp(z*m[-1],m,T),[m[-1],0]]),method='BDF',rtol=1e-8,atol=1e-10,dense_output=True,max_step=2e-5); self.sol=s.sol; self.t=s.t
ts=np.array([0.9,1.0,1.2,1.5,2,3,4,5])*1e-3; ref=VariableDensity(5e-3)
def rd(n,sk):
    with open(M+f'stefan_nx{n}_interface') as f: return np.loadtxt(itertools.islice(f,2,None,sk),usecols=(1,2,7))
slope=TSAT*vfg/HLG; print('dTsat/dp = %.4f K/Pa'%slope)
def inertia(n):
    dx=LX/n; u=lambda t:(1-RHOV/RHOL)*ref.u(np.array([t]))[0]
    tt=np.linspace(T0,5e-3,2000); U=(1-RHOV/RHOL)*np.gradient(ref.delta(tt),tt); a=np.gradient(U,tt); a[:3]=a[3]; Lq=LX-.5*dx-ref.delta(tt)
    return tt,P0+RHOL*Lq*a
print('t ms          ',*('%7.2f'%(x*1e3) for x in ts))
for n,sk in [(int(x),{16:5,32:3}.get(int(x),20)) for x in sys.argv[1:] or [16]]:
    a=rd(n,sk); te=a[-1,0]; tt,pi=inertia(n); k=ts<=te+3e-6
    # running mean of the monitored interface pressure over 20 us
    c=np.convolve(a[:,2],np.ones(int(2e-5/(a[1,0]-a[0,0]))|1)/(int(2e-5/(a[1,0]-a[0,0]))|1),'same')
    Ra=Ref2(5e-3,lambda t:TSAT+slope*(np.interp(t,tt,pi)-P0)); 
    h=len(c); w=int(2e-5/(a[1,0]-a[0,0])); Rb=Ref2(te,lambda t:TSAT+slope*(np.interp(t,a[w:h-w,0],c[w:h-w])-P0))
    q=ts[k]; f=lambda v:' '.join('%7.2f'%x for x in v)
    print('nx',n); print('  p-P0 run  Pa ',f(np.interp(q,a[w:h-w,0],c[w:h-w])-P0)); print('  p-P0 inertia ',f(np.interp(q,tt,pi)-P0))
    d=np.interp(q,a[:,0],a[:,1])-.5*LX/n
    print('  offset run um',f((d-ref.delta(q))*1e6)); print('  pred, inertia',f((Ra.delta(q)-ref.delta(q))*1e6)); print('  pred, run p  ',f((Rb.delta(q)-ref.delta(q))*1e6))
