# Verification of the closed threshold: constant-rate integration, planar pulse with resolved nucleation and growth, held-step form
import spall1d as m, numpy as np
from scipy.integrate import solve_ivp
def ramp(E):
    def f(t,y):
        s=max(y[0],1.); U=np.sqrt(2*s/3/m.rho); J=m.J0*np.exp(-min(m.L*(m.s0/s)**2,600))
        return [m.K*(E-4*np.pi*y[3]*U),J,U*y[1],2*U*y[2]]
    r=solve_ivp(f,(0,3e8/(m.K*E)),[0,0,0,0],rtol=1e-9,atol=[1,1e-3,1e-9,1e-15],max_step=5e7/(m.K*E)/400); return r.y[0].max()/1e6
print('constant rate: E | integration | law | err %')
for E in (1e4,1e5,1.8e5,2.8e5,1e6,1e7,2e7): p=ramp(E); q=m.law(E)/1e6; print('%.1e %.1f %.1f %+.1f'%(E,p,q,100*(q/p-1)))
print('planar pulse: test e | resolved Ps | threshold s(E=2e) with instantaneous relief Ps | s')
s00=m.s0
for t,e in ((2,9e4),(3,5e4),(5,5e4),(6,1.4e5),(7,1e5)):
    r=m.run(e,'ref')[0]; s=m.law(2*e); L,J=m.L,m.J0; m.s0=s; q=m.run(e,'T')[0]; m.s0=s00
    print(t,'%.1e %.1f %.1f %.1f %+.1f%%'%(e,r,q,s/1e6,100*(q/r-1)))
