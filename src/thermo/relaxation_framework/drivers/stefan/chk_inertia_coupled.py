"""Stefan problem, plane at Tsat(p_I) with the liquid momentum solved together with the heat equation (class VariableDensity of examples/stefan/plot_stefan.py, inertia=True):
predicted p_I(t) and offset of x_I from the rho_v*T reference, against the runs. The runs write p_I with a resolution of 1 Pa; means over 40 us are used. Usage: python -I chk_inertia_coupled.py"""
import numpy as np
from math import sqrt,pi
from scipy.integrate import solve_ivp
from scipy.optimize import brentq,newton
from scipy.special import erf
LX, D0 = 1.2e-3, 4.0e-4
TSAT, DTW, RHOV, CPV, KV, HLG = 500.0, 5.0, 5.0, 200.0, 1.0, 1.0e4
P0, RHOL = 1.0135e5, 200.0
ALPHA = KV/(RHOV*CPV); SLOPE = TSAT*(1.0/RHOV-1.0/RHOL)/HLG   # dTsat/dp
LAM = brentq(lambda x: x*np.exp(x*x)*erf(x)-CPV*DTW/(HLG*sqrt(pi)), 1e-6, 2.0)
T0 = (D0/(2.0*LAM))**2/ALPHA

# Exact solution at constant vapor density, distance measured from the center of the first cell
def delta_exact(t): return 2.0*LAM*np.sqrt(ALPHA*t)
def u_exact(t): return LAM*np.sqrt(ALPHA/t)
def T_exact(x, t): return TSAT+DTW*(1.0-erf(x/(2.0*np.sqrt(ALPHA*t)))/erf(LAM))
def Q_exact(t): return 2.0*KV*DTW*(np.sqrt(t)-sqrt(T0))/(erf(LAM)*sqrt(pi*ALPHA))


class VariableDensity:
    """Vapor at constant pressure, rho*T=RHOV*TSAT: cp dT/dt|_m = d/dm(k rho dT/dm), h dM/dt = -k dT/dx at the plane, zeta=m/M(t).
    inertia: plane at Ti=Tsat(p_I), Ti-TSAT=SLOPE*(p_I-P0), with the liquid velocity u as one more unknown: RHOL*(LX-x_I)*du/dt = p_I-P0,
    u = dx_I/dt-(dM/dt)/RHOL. The balance (dM*Ti+(F_I-F_w)/cp)/(RHOV*TSAT)-dM/RHOL = u gives Ti; the vapor leaves the plane with h_v(Ti)-h_l(TSAT)."""
    def __init__(self, tend, N=200, inertia=False):
        self.N = N; self.inertia = inertia; dz = 1.0/N; zf = np.arange(N+1)*dz; z = zf[:-1]+0.5*dz
        x = np.linspace(0.0, D0, 20001); T = T_exact(x, T0); r = RHOV*TSAT/T
        m = np.concatenate([[0.0], np.cumsum(0.5*(r[1:]+r[:-1])*np.diff(x))]); self.M0 = m[-1]

        def fluxes(T, M, Ti):
            Tf = np.concatenate([[TSAT+DTW], 0.5*(T[1:]+T[:-1]), [Ti]])
            g = np.concatenate([[(-8.0*Tf[0]+9.0*T[0]-T[1])/(3.0*dz)], np.diff(T)/dz, [(8.0*Ti-9.0*T[-1]+T[-2])/(3.0*dz)]])
            F = KV*RHOV*TSAT/Tf*g/M
            return Tf, F, -F[-1]/(HLG+CPV*(Ti-TSAT))

        def plane(T, M, u):
            def res(Ti): _, F, dM = fluxes(T, M, Ti); return (dM*Ti+(F[-1]-F[0])/CPV)/(RHOV*TSAT)-dM/RHOL-u
            return newton(res, TSAT, x1=TSAT+1.0e-3, tol=1.0e-12)

        def rhs(t, y):
            T, M = y[:N], y[N]; Ti = plane(T, M, y[N+2]) if inertia else TSAT
            Tf, F, dM = fluxes(T, M, Ti)
            du = [(Ti-TSAT)/(SLOPE*RHOL*(LX-M*np.mean(T)/(RHOV*TSAT)))] if inertia else []
            return np.concatenate([(dM/M)*(np.diff(zf*Tf)/dz-T)+np.diff(F)/(dz*CPV*M), [dM, -F[0]], du])
        # Start of the runs: exact profile, liquid at the exact velocity
        y0 = np.concatenate([np.interp(z*m[-1], m, T), [m[-1], 0.0], [(1.0-RHOV/RHOL)*u_exact(T0)] if inertia else []])
        s = solve_ivp(rhs, (T0, tend), y0, method="BDF", rtol=1e-9, atol=1e-11, dense_output=True)
        if not s.success:
            raise SystemExit("variable-density reference failed: "+s.message)
        self.sol = s.sol; self.t = s.t

    def state(self, t): return self.sol(np.clip(t, T0, self.t[-1]))
    def delta(self, t): y = self.state(t); return y[self.N]*np.mean(y[:self.N], axis=0)/(RHOV*TSAT)
    def u(self, t, h=1.0e-6): a, b = np.maximum(t-h, T0), np.minimum(t+h, self.t[-1]); return (self.delta(b)-self.delta(a))/(b-a)
    def mass(self, t): return self.state(t)[self.N]-self.M0
    def Q(self, t): return self.state(t)[self.N+1]

    def Ti(self, t):
        if not self.inertia: return TSAT
        h = 1.0e-7; a, b = max(t-h, T0), min(t+h, self.t[-1])
        return TSAT+SLOPE*RHOL*(LX-self.delta(t))*(self.state(b)[self.N+2]-self.state(a)[self.N+2])/(b-a)

    def T(self, x, t):
        y = self.state(t); T = y[:self.N]; xf = np.concatenate([[0.0], np.cumsum(T)])*y[self.N]/(self.N*RHOV*TSAT)
        return np.interp(x, np.concatenate([[0.0], 0.5*(xf[1:]+xf[:-1]), [xf[-1]]]), np.concatenate([[TSAT+DTW], T, [self.Ti(t)]]))



M='/Users/shayanhbi/Repositories/NGA2/examples/stefan/monitor/'
ref=VariableDensity(5e-3); A=VariableDensity(5e-3,inertia=True)
ts=np.array([.85,.9,.95,1,1.1,1.2,1.5,2,3,4,5])*1e-3; f=lambda v:' '.join('%7.2f'%x for x in v)
print('t ms            ',f(ts*1e3)); print('p_I-p0 pred  Pa ',f([(A.Ti(t)-TSAT)/SLOPE for t in ts])); print('pred offset  um ',f((A.delta(ts)-ref.delta(ts))*1e6))
tt=np.linspace(T0+1e-6,2e-3,1200); p=np.array([(A.Ti(t)-TSAT)/SLOPE for t in tt]); i=p.argmin(); print('pred min p_I-p0 %.2f Pa at %.3f ms (t0 %.3f ms)'%(p[i],tt[i]*1e3,T0*1e3))
for n in (16,32,128):
    a=np.loadtxt(M+f'stefan_nx{n}_interface',skiprows=2,usecols=(1,2,7)); w=2e-5; k=ts<=a[-1,0]+3e-6; av=lambda t:a[abs(a[:,0]-t)<=w,2].mean()-P0
    print('nx',n); print('  p_I-p0 run    ',f([av(t) for t in ts[k]])); print('  offset run    ',f((np.interp(ts[k],a[:,0],a[:,1])-.5*LX/n-ref.delta(ts[k]))*1e6)); print('  left over     ',f((np.interp(ts[k],a[:,0],a[:,1])-.5*LX/n-A.delta(ts[k]))*1e6))
    q=np.linspace(T0,a[-1,0],2000); r=np.interp(q,a[:,0],a[:,1])-.5*LX/n-A.delta(q); j=abs(r).argmax(); jr=abs(r/A.delta(q)).argmax(); g=np.linspace(T0+w,1.5e-3,200); pg=np.array([av(t) for t in g]); pp=np.array([(A.Ti(t)-TSAT)/SLOPE for t in g])
    print('  max left over %.2f um at %.2f ms; max relative %.3f %% at %.2f ms; min p run %.1f Pa at %.3f ms; max p_run-p_pred %.1f Pa'%(r[j]*1e6,q[j]*1e3,100*r[jr]/A.delta(q[jr]),q[jr]*1e3,pg.min(),g[pg.argmin()]*1e3,(pg-pp).max()))
